#!/usr/bin/env python3
"""Standard-library metadata tests only; no science or native execution."""
import argparse
import ast
import copy
import hashlib
import importlib.util
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest import mock

HERE=Path(__file__).resolve().parent
loader=importlib.util.spec_from_file_location('density_split_review',HERE/'density_split_review.py')
Q=importlib.util.module_from_spec(loader);loader.loader.exec_module(Q)


class MetadataTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name).resolve()

    def test_fixed_spec_scope_and_source_counts(self):
        s=Q.read_spec();self.assertEqual(s['runtime_source_count'],336)
        self.assertEqual(len(set(s['runtime_source_paths'])),336)
        self.assertEqual(s['origin_source_count'],332);self.assertEqual(s['origin_payload_files'],1041)
        self.assertEqual(len(s['mutable_prior_paths']),3);self.assertEqual(len(s['new_source_paths']),4)
        self.assertEqual(s['runtime']['normal_native_runs'],0);self.assertEqual(s['runtime']['native_solver_runs_max'],3)
        self.assertEqual(s['runtime']['build_attempts_max'],0);self.assertEqual(s['runtime']['h_rt_s'],600)
        self.assertEqual(s['runtime']['core_h_upper'],'2/3');self.assertEqual(s['runtime']['points_upper'],'.002')
        self.assertFalse(s['original_workflow_pass']);self.assertFalse(s['production_adoption'])

    def test_exact_rejection_order(self):
        self.assertEqual(Q.case_names(),['reject_unknown','reject_filter','reject_pruned'])
        self.assertEqual(len(Q.INPUTS),12);self.assertIn('ic/time.dat',Q.INPUTS)

    def test_compute_guard_all_controls(self):
        remote=Q.read_spec()['remote_root']
        good=dict(environ={'NSLOTS':'4','NHOSTS':'1','JOB_ID':'123'},system='Linux',isolated=1,
                  no_bytecode=True,root=remote,cwd=remote)
        Q.compute_guard(**good)
        for key,value in [('system','Darwin'),('isolated',0),('no_bytecode',False),('root',str(self.root)),('cwd',str(self.root))]:
            with self.subTest(key=key),self.assertRaises(ValueError):Q.compute_guard(**dict(good,**{key:value}))
        for key in ('NSLOTS','NHOSTS','JOB_ID'):
            for value in ('','0','-1','04','1x'):
                e=dict(good['environ']);e[key]=value
                with self.subTest(key=key,value=value),self.assertRaises(ValueError):Q.compute_guard(**dict(good,environ=e))

    def test_guard_precedes_frozen_module_or_scientific_import(self):
        with mock.patch.dict(Q.os.environ,{},clear=True),mock.patch.object(Q,'shared',side_effect=AssertionError('module import')):
            with self.assertRaises(ValueError):Q.prepare('none','0'*64,'none','0'*64,'none')
        with mock.patch.dict(Q.os.environ,{},clear=True),mock.patch.object(Q.importlib.util,'spec_from_file_location',side_effect=AssertionError('frozen import')):
            with self.assertRaises(ValueError):Q.frozen_original(self.root,{})

    def test_payload_descriptor_valid_and_tamper(self):
        p=self.root/'leaf';p.write_bytes(b'original')
        files={'leaf':Q.descriptor(p)};Q.verify_payload(self.root,files)
        p.write_bytes(b'altered')
        with self.assertRaises(ValueError):Q.verify_payload(self.root,files)

    def test_payload_no_recursion_and_no_alias(self):
        p=self.root/'leaf';p.write_text('fixed');files={'leaf':Q.descriptor(p)}
        extra=self.root/'later_audit';extra.write_text('later artifact is not in origin manifest')
        Q.verify_payload(self.root,files)
        alias=self.root/'alias';alias.symlink_to(p)
        with self.assertRaises(ValueError):Q.verify_payload(self.root,{'alias':files['leaf']})
        with self.assertRaises(ValueError):Q.verify_payload(self.root,{'../leaf':files['leaf']})
        self.assertEqual(extra.read_text(),'later artifact is not in origin manifest')

    def test_json_duplicate_nonfinite_and_pin(self):
        p=self.root/'x.json';Q.write_json(p,{'n':1});pin=Q.descriptor(p)['sha256'];self.assertEqual(Q.pinned(p,pin),{'n':1})
        for value in ('','A'*64,'0'*64):
            with self.assertRaises(ValueError):Q.pinned(p,value)
        for i,text in enumerate(('{"x":1,"x":2}','{"n":NaN}','{"n":Infinity}')):
            f=self.root/f'bad{i}.json';f.write_text(text)
            with self.assertRaises(ValueError):Q.strict_json(f)

    def test_runtime_wrong_source_set_rejected_before_module_import(self):
        p=self.root/'source.json';Q.write_json(p,{})
        with mock.patch.object(Q,'shared',side_effect=AssertionError('module import')):
            with self.assertRaises(ValueError):Q.runtime_authority(p,Q.descriptor(p)['sha256'],{})
        altered=self.root/'altered_spec.json';altered.write_bytes(Q.SPEC.read_bytes()+b'\n')
        with self.assertRaises(ValueError):Q.pinned(altered,Q.SPEC_SHA256)

    def test_dt_reg_only_and_finite_correction(self):
        old={'dt_reg':1.,'dt':.01,'physics':{'theta':.01}}
        new=copy.deepcopy(old);new['dt_reg']=.5;Q.only_dt_reg(old,new)
        for value in (0.,float('inf'),float('nan')):
            bad=dict(new,dt_reg=value)
            with self.assertRaises(ValueError):Q.only_dt_reg(old,bad)
        bad=copy.deepcopy(new);bad['dt']=.02
        with self.assertRaises(ValueError):Q.only_dt_reg(old,bad)
        with self.assertRaises(ValueError):Q.only_dt_reg(old,old)
        with self.assertRaises(ValueError):Q.only_dt_reg(old,dict(new,unexpected=True))

    def test_effective_case_is_separate_deepcopy(self):
        old={'dt_reg':1.,'provenance':{'pin':'frozen'},'case':'reject_unknown'};saved=copy.deepcopy(old)
        effective=Q.effective_case(old,{'dt_reg':.5})
        self.assertEqual(old,saved);self.assertEqual(effective['dt_reg'],.5)
        effective['provenance']['pin']='new';self.assertEqual(old['provenance']['pin'],'frozen')

    def test_unsafe_locations_reject_before_output_or_science(self):
        old=self.root/'old';old.mkdir();ctx=self.root/'old_context.json'
        with mock.patch.object(Q,'ROOT',self.root),mock.patch.object(Q,'compute_guard'),mock.patch.object(Q,'shared',side_effect=AssertionError('science import')):
            wanted=self.root/Q.read_spec()['output'];Q.locations(runs=wanted,run=wanted/'reject_unknown',context=wanted/Q.CONTEXT)
            for args in (['check',str(old),'--context',str(ctx),'--sha256','0'*64],
                         ['analyze','--runs',str(old),'--context',str(ctx),'--sha256','0'*64],
                         ['verify','--runs',str(old),'--context',str(ctx),'--sha256','0'*64]):
                with self.assertRaises(ValueError):Q.main(args)
        self.assertEqual(list(old.iterdir()),[]);self.assertFalse(ctx.exists())

    def test_exclusive_writers_and_no_nonfinite_partial(self):
        p=self.root/'report.json';Q.write_json(p,{'pass_':False});saved=p.read_bytes()
        with self.assertRaises(FileExistsError):Q.write_json(p,{'pass_':True})
        self.assertEqual(p.read_bytes(),saved)
        bad=self.root/'bad.json'
        with self.assertRaises(ValueError):Q.write_json(bad,{'n':float('inf')})
        self.assertFalse(bad.exists())

    def test_copy_original_bytes_separate_effective_case(self):
        source=self.root/'case.json';source.write_text('{"dt_reg":1.0,"source":"old"}\n')
        target=self.root/'new.json';Q.copy_new(source,target)
        self.assertEqual(source.read_bytes(),target.read_bytes())
        with self.assertRaises(FileExistsError):Q.copy_new(source,target)

    def test_failed_rejection_prevents_self_convergence(self):
        helper=SimpleNamespace(self_convergence=mock.Mock(side_effect=AssertionError('must not analyze')))
        with mock.patch.object(Q,'compute_guard'),mock.patch.object(Q,'locations'),mock.patch.object(Q,'read_context',return_value=({},helper,self.root,{})),mock.patch.object(Q,'check',return_value={'pass_':False}):
            result=Q.analyze(self.root,self.root/'context','0'*64)
        self.assertFalse(result['pass_']);self.assertFalse(result['self_convergence_created'])
        self.assertFalse(result['original_workflow_pass']);self.assertFalse(result['production_adoption'])
        self.assertEqual(helper.self_convergence.call_count,0)

    def test_original_manifest_location_and_pin_are_fixed(self):
        with self.assertRaises(ValueError):Q.authenticate_origin(self.root/'manifest.json','0'*64)
        with self.assertRaises(ValueError):Q.locations(origin_manifest=self.root/'manifest.json')
        self.assertFalse((self.root/'manifest.json').exists())

    def test_no_global_monkeypatch_or_top_level_scientific_import(self):
        tree=ast.parse((HERE/'density_split_review.py').read_text(),feature_version=(3,9))
        self.assertFalse(any(isinstance(n,(ast.Import,ast.ImportFrom)) and 'numpy' in ast.dump(n) for n in tree.body))
        self.assertFalse(any(isinstance(n,ast.Call) and isinstance(n.func,ast.Attribute) and n.func.attr=='rglob' for n in ast.walk(tree)))
        for n in ast.walk(tree):
            if isinstance(n,ast.Assign):
                self.assertFalse(any(isinstance(t,ast.Attribute) and isinstance(t.value,ast.Name) and t.value.id in ('F','Q') for t in n.targets))

    def test_attempt_timeout_status_and_original_binary_binding(self):
        run=self.root/'reject_unknown';run.mkdir();s=Q.read_spec();cj={'exe':s['origin_binary'],'exe_sha256':s['origin_binary_sha256']}
        Q.write_new(run/'exe',cj['exe']+'\n');Q.write_new(run/'nproc','4\n');Q.write_new(run/'calliope.in','immutable input\n')
        attempt=dict(ordinal=1,native_runs=1,retry=False,expected_rejection=True,declared_exe=cj['exe'],
            resolved_origin_exe=str(Path(s['origin_root'])/s['origin_binary']),exe_sha256=cj['exe_sha256'],input_sha256=Q.descriptor(run/'calliope.in')['sha256'])
        process=dict(status=1,timed_out=False,elapsed_s=.1)
        Q.write_json(run/'attempt.json',attempt);Q.write_json(run/'process_exit.json',process);Q.write_new(run/'exit_status','exit 1\n')
        self.assertTrue(Q.execution_evidence(run,cj)['pass_'])
        # Fixture-only replacement preserves production exclusive-write behavior.
        original_reader=Q.strict_json
        for key,value in [('timed_out',True),('status',0),('elapsed_s',float('inf'))]:
            changed=dict(process,**{key:value})
            with mock.patch.object(Q,'strict_json',side_effect=lambda p,a=attempt,b=changed: a if Path(p).name=='attempt.json' else b if Path(p).name=='process_exit.json' else original_reader(p)):
                with self.assertRaises(ValueError):Q.execution_evidence(run,cj)
        for key,value in [('native_runs',2),('retry',True),('resolved_origin_exe','/wrong'),('exe_sha256','0'*64)]:
            changed=dict(attempt,**{key:value})
            with mock.patch.object(Q,'strict_json',side_effect=lambda p,a=changed,b=process:a if Path(p).name=='attempt.json' else b if Path(p).name=='process_exit.json' else original_reader(p)):
                with self.assertRaises(ValueError):Q.execution_evidence(run,cj)


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--stdlib-only',action='store_true',required=True)
    parser.add_argument('--report',type=Path,required=True);a=parser.parse_args(argv)
    out=Q.plain(a.report);Q.need(not out.exists() and out.parent.is_dir(),'new metadata test report required')
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(MetadataTests);result=unittest.TextTestRunner(verbosity=2).run(suite)
    data=dict(schema='srmhd-density-split-review-tests-v1',tests=result.testsRun,skips=len(result.skipped),errors=len(result.errors),failures=len(result.failures),
        pass_=bool(result.wasSuccessful() and result.testsRun==17 and not result.skipped),spec_sha256=Q.SPEC_SHA256,
        scope='stdlib metadata only; no NumPy, scientific imports, fields, solver, compiler, remote or scheduler',
        scientific_executions=0,native_executions=0,build_executions=0)
    Q.write_json(out,data);return 0 if data['pass_'] else 1


if __name__=='__main__':
    raise SystemExit(main())
