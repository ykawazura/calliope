#!/usr/bin/env python3
"""Metadata tests use no NumPy, native code or scientific computation.

--science-only is an optional single guarded invocation of the actual probe,
not a second, synthetic scientific suite. The job wrapper uses run directly.
"""
import argparse
import contextlib
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
from unittest import mock

HERE = Path(__file__).resolve().parent
loader = importlib.util.spec_from_file_location('density_diffusion_probe', HERE/'density_diffusion_probe.py')
Q = importlib.util.module_from_spec(loader)
loader.loader.exec_module(Q)
SPEC = HERE/'density_diffusion_probe_spec.json'


class MetadataTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name).resolve()
        self.addCleanup(self.tmp.cleanup)

    def fixture(self):
        for name in Q.SOURCE_NAMES:
            p = self.root/name; p.parent.mkdir(parents=True, exist_ok=True)
            if name.endswith('_spec.json'):
                shutil.copyfile(SPEC, p)
            else:
                p.write_text('# metadata-only fixture\n')
        for name in Q.load_spec(SPEC)['baseline_sources']:
            p = self.root/name; p.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(Q.ROOT/name, p)
        data = {name:Q.digest(self.root/name) for name in Q.SOURCE_NAMES}
        manifest = self.root/'manifest.json'; Q.write_json(manifest, data)
        return manifest, Q.digest(manifest), self.root/Q.SOURCE_NAMES[2]

    def test_fixed_spec_static_contract(self):
        spec = Q.load_spec(SPEC)
        self.assertEqual(spec['schema'], 'srmhd-density-diffusion-probe-spec-v1')
        self.assertEqual(spec['grid']['N'], 32)
        self.assertFalse(spec['grid']['density_filter'])
        self.assertEqual(spec['steps'], [32,64,128])
        self.assertEqual(spec['methods'], ['legacy_log_ifrk','conservative_log_rk','conservative_log_ifrk','conservative_D_rk','conservative_D_ifrk'])
        self.assertEqual(spec['rk']['stages'], [0.0,'2/3','2/3'])
        self.assertEqual(spec['rk']['budget_weights'], ['1/4','3/16','9/16'])
        self.assertFalse(spec['gates']['production_adoption_allowed'])
        self.assertEqual(spec['native_solver_runs'], 0)
        self.assertFalse(spec['runtime']['retry'])
        self.assertFalse(spec['runtime']['resume'])
        self.assertEqual(spec['counterexample']['opposite_generator_coefficient'], '-127/512')

    def test_spec_byte_change_rejected(self):
        p = self.root/'spec.json'; p.write_bytes(SPEC.read_bytes()+b'\n')
        with self.assertRaises(ValueError): Q.load_spec(p)

    def test_guard_requires_every_allocation_and_interpreter_control(self):
        good = dict(environ={'NSLOTS':'4','NHOSTS':'1','JOB_ID':'123'}, isolated=1,
                    no_bytecode=True, system='Linux', root_name=Q.DEDICATED_ROOT)
        Q.science_guard(**good)
        for key,value in [('isolated',0),('no_bytecode',False),('system','Darwin'),('root_name','calliope_dev')]:
            with self.subTest(key=key), self.assertRaises(ValueError): Q.science_guard(**dict(good, **{key:value}))
        for field in ('NSLOTS','NHOSTS','JOB_ID'):
            for value in ('','0','-1','1x','04'):
                env = dict(good['environ']); env[field] = value
                with self.subTest(field=field,value=value), self.assertRaises(ValueError): Q.science_guard(**dict(good,environ=env))

    def test_failed_guard_precedes_numpy_and_output(self):
        import builtins
        original = builtins.__import__
        def guarded_import(name,*args,**kwargs):
            self.assertNotEqual(name, 'numpy', 'NumPy import occurred before rejecting the guard')
            return original(name,*args,**kwargs)
        out = self.root/'not_created'
        with mock.patch.dict(Q.os.environ, {'NSLOTS':'0'}, clear=True), mock.patch('builtins.__import__',side_effect=guarded_import):
            with self.assertRaises(ValueError): Q.run(SPEC,self.root/'missing','0'*64,out)
            with self.assertRaises(ValueError): Q.run_probe(Q.load_spec(SPEC))
        self.assertFalse(out.exists())

    def test_manifest_exact_map_and_external_pin(self):
        p,pin,spec = self.fixture()
        data,parsed = Q.validate_manifest(p,pin,spec,root=self.root)
        self.assertEqual(set(data),set(Q.SOURCE_NAMES))
        self.assertEqual(parsed,Q.load_spec(SPEC))
        for wrong in ('', 'A'*64, '0'*64):
            with self.assertRaises(ValueError): Q.validate_manifest(p,wrong,spec,root=self.root)
        extra = dict(data, unknown='0'*64); bad=self.root/'extra.json';Q.write_json(bad,extra)
        with self.assertRaises(ValueError): Q.validate_manifest(bad,Q.digest(bad),spec,root=self.root)

    def test_source_and_baseline_tampering_rejected(self):
        p,pin,spec = self.fixture()
        source=self.root/Q.SOURCE_NAMES[0];source.write_text('changed')
        with self.assertRaises(ValueError): Q.validate_manifest(p,pin,spec,root=self.root)
        source.write_text('# metadata-only fixture\n')
        baseline=self.root/next(iter(Q.load_spec(SPEC)['baseline_sources']));baseline.write_text('changed')
        with self.assertRaises(ValueError): Q.validate_manifest(p,pin,spec,root=self.root)

    def test_input_alias_and_noncanonical_spec_rejected(self):
        p,pin,spec = self.fixture()
        alias=self.root/'alias.json';alias.symlink_to(p)
        with self.assertRaises(ValueError): Q.validate_manifest(alias,pin,spec,root=self.root)
        duplicate=self.root/'duplicate.json';shutil.copyfile(spec,duplicate)
        with self.assertRaises(ValueError): Q.validate_manifest(p,pin,duplicate,root=self.root)

    def test_output_new_plain_disjoint_and_finite_json(self):
        input_path=self.root/'input';input_path.write_text('input')
        out=self.root/'new';self.assertEqual(Q.new_output(out,[input_path],root=self.root),out)
        out.mkdir()
        with self.assertRaises(ValueError): Q.new_output(out,[input_path],root=self.root)
        alias=self.root/'alias';alias.symlink_to(out)
        with self.assertRaises(ValueError): Q.new_output(alias/'new',[],root=self.root)
        with self.assertRaises(ValueError): Q.new_output(self.root.parent/'outside',[],root=self.root)
        target=self.root/'data.json';Q.write_json(target,{'pass_':False});before=target.read_bytes()
        with self.assertRaises(FileExistsError): Q.write_json(target,{'pass_':True})
        self.assertEqual(target.read_bytes(),before)
        with self.assertRaises(ValueError): Q.write_json(self.root/'nonfinite.json',{'x':float('inf')})
        self.assertFalse((self.root/'nonfinite.json').exists())

    def test_false_eligibility_cannot_exit_success(self):
        for pass_value in (False,True):
            result=dict(pass_=pass_value,probe_integrity_pass=True,benign_eligibility=False,candidate_adoption=False,native_solver_runs=0)
            with mock.patch.object(Q,'run',return_value=result), contextlib.redirect_stdout(io.StringIO()):
                code=Q.main(['run','--spec',str(SPEC),'--manifest','unused','--manifest-sha256','0'*64,'--out-dir','unused'])
            self.assertEqual(code,1)

    def test_roundoff_is_not_false_third_order_claim(self):
        gates=Q.load_spec(SPEC)['gates'];eps=2**-52
        row=Q.ratio_report(1e-20,1e-21,eps,gates)
        self.assertTrue(row['pass_']);self.assertEqual(row['classification'],'roundoff_limited')
        bad=Q.ratio_report(1.0,1.0,eps,gates)
        self.assertFalse(bad['pass_']);self.assertEqual(bad['classification'],'not_demonstrated')
        self.assertIsNone(Q.ratio_report(0.0,0.0,eps,gates)['ratio'])


def main(argv=None):
    global SPEC
    parser=argparse.ArgumentParser(description=__doc__)
    phases=parser.add_mutually_exclusive_group(required=True)
    phases.add_argument('--stdlib-only',action='store_true');phases.add_argument('--science-only',action='store_true')
    parser.add_argument('--spec',type=Path,required=True);parser.add_argument('--report',type=Path,required=True)
    parser.add_argument('--manifest',type=Path);parser.add_argument('--manifest-sha256');parser.add_argument('--out-dir',type=Path)
    args=parser.parse_args(argv);SPEC=Q.plain(args.spec);Q.load_spec(SPEC)
    report=Q.plain(args.report);Q.need(not report.exists() and report.parent.is_dir(),'new report required')
    if args.stdlib_only:
        suite=unittest.defaultTestLoader.loadTestsFromTestCase(MetadataTests)
        result=unittest.TextTestRunner(verbosity=2).run(suite)
        data=dict(schema='srmhd-density-diffusion-probe-tests-v1',tests=result.testsRun,skips=len(result.skipped),errors=len(result.errors),failures=len(result.failures),
            pass_=bool(result.wasSuccessful() and result.testsRun==10 and not result.skipped),
            scope='stdlib metadata/guards only; no NumPy import, science, native or Fortran',scientific_runs=0)
    else:
        Q.need(args.manifest is not None and args.manifest_sha256 is not None and args.out_dir is not None,'science run manifest and output required')
        Q.science_guard()
        try:
            run=Q.run(SPEC,args.manifest,args.manifest_sha256,args.out_dir)
            data=dict(schema='srmhd-density-diffusion-probe-tests-v1',tests=1,skips=0,errors=0,failures=0 if run['pass_'] else 1,
                pass_=run['pass_'],scope='One actual guarded core probe run; not an additional synthetic scientific suite',scientific_runs=1)
        except Exception:
            data=dict(schema='srmhd-density-diffusion-probe-tests-v1',tests=1,skips=0,errors=1,failures=0,pass_=False,scope='guarded core probe failed; output partials retained',scientific_runs=1)
    Q.write_json(report,data)
    return 0 if data['pass_'] else 1


if __name__=='__main__':
    raise SystemExit(main())
