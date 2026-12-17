#!/usr/bin/env python3
"""Pure metadata tests locally; mirror mathematics only in a guarded allocation.

The science suite never compiles or launches a native solver. The 24 separately
prepared native inputs are checked by density_split_native.py check/analyze.
"""
import argparse
import ast
import contextlib
import hashlib
import importlib.util
import io
import json
import math
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest import mock

HERE=Path(__file__).resolve().parent
loader=importlib.util.spec_from_file_location('density_split_native',HERE/'density_split_native.py')
Q=importlib.util.module_from_spec(loader);loader.loader.exec_module(Q)


class MetadataTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name).resolve()

    def test_spec_and_matrix_are_fixed(self):
        spec=Q.read_spec();names=Q.case_names();cases=[Q.expected_case(n) for n in names]
        self.assertEqual(len(names),24);self.assertEqual(len(set(names)),24)
        self.assertEqual(sum(c['expected_rejection'] is None for c in cases),21)
        self.assertEqual(sum(c['expected_rejection'] is not None for c in cases),3)
        self.assertEqual(names[-3:],['reject_unknown','reject_filter','reject_pruned'])
        self.assertFalse(spec['production_adoption']);self.assertFalse(spec['budget']['finite_dt_exact_mass_claim'])
        self.assertTrue(all(c['nproc']==4 and c['dims']==[2,2] for c in cases))
        self.assertTrue(spec['phase']['forcing_runtime_excluded'])

    def test_self_convergence_clock_and_scope(self):
        for method in ('log','split'):
            for n in (64,128,256):
                c=Q.expected_case(f'smooth_N32_{method}_n{n}')
                self.assertEqual(c['N'],32);self.assertEqual(c['dt'],.25/n)
                self.assertEqual(c['t_end'],.25);self.assertFalse(c['reg_on'])
        spec=Q.read_spec();self.assertFalse(spec['phase']['N32_scalar_oracle'])
        self.assertIn('reported_only',spec['phase']['self_convergence'])

    def test_zero_uniform_and_budget_schema_contract(self):
        for n in (1,8):
            c=Q.expected_case(f'small_zero_split_n{n}')
            self.assertEqual((c['dissip']['lmd'],c['dissip']['lmd_h']),(0.,0.))
            self.assertEqual(c['budget_columns'],22)
        self.assertEqual(Q.expected_case('active_RJD_split_n8')['budget_columns'],24)
        spec=Q.read_spec();self.assertEqual(spec['budget']['split_columns'],dict(regoff=22,regon=24,force_only=27,reg_and_force=29))
        self.assertFalse(spec['phase']['forcing_runtime_excluded'] is False)

    def test_rjd_limit_uses_full_nyquist_zero_derivative_modes(self):
        # The native RJD symbol keeps k=7 at N16 and k=15 at N32; the
        # 2/3 state filter cutoffs k=5 and k=10 do not define its CFL bound.
        for name,N,k2max in [('active_RJD_split_n8',16,147),
                             ('smooth_N32_split_n64',32,675)]:
            c=Q.expected_case(name)
            self.assertEqual(c['N'],N)
            self.assertEqual(c['dt_reg'],2/(.5*(2*math.pi/N)*k2max))

    def test_unknown_case_rejected(self):
        for name in ('','../small_hyper_log_n1','smooth_N64_split_n64','small_hyper_log_n2'):
            with self.assertRaises(ValueError):Q.expected_case(name)

    def test_guard_requires_all_controls(self):
        good=dict(environ={'NSLOTS':'4','NHOSTS':'1','JOB_ID':'123'},isolated=1,no_bytecode=True,system='Linux',root_name=Q.ROOT_NAME)
        Q.compute_guard(**good)
        Q.compute_guard(**dict(good,root_name=Q.REVIEW_ROOT_NAME))
        for key,value in [('isolated',0),('no_bytecode',False),('system','Darwin'),('root_name','calliope_dev')]:
            with self.subTest(key=key),self.assertRaises(ValueError):Q.compute_guard(**dict(good,**{key:value}))
        for key in ('NSLOTS','NHOSTS','JOB_ID'):
            for value in ('','0','-1','04','1x'):
                e=dict(good['environ']);e[key]=value
                with self.subTest(key=key,value=value),self.assertRaises(ValueError):Q.compute_guard(**dict(good,environ=e))

    def test_numpy_import_is_after_guard(self):
        with mock.patch.dict(Q.os.environ,{},clear=True),mock.patch.object(Q.importlib,'import_module',side_effect=AssertionError('scientific import')):
            with self.assertRaises(ValueError):Q.packages()
        tree=ast.parse((HERE/'density_split_native.py').read_text(),feature_version=(3,9))
        top=[n for n in tree.body if isinstance(n,(ast.Import,ast.ImportFrom))]
        self.assertFalse(any('numpy' in ast.dump(n) for n in top))

    def test_read_only_output_helpers_require_guard_before_import(self):
        with mock.patch.dict(Q.os.environ,{},clear=True),mock.patch.object(Q,'packages',side_effect=AssertionError('scientific import')):
            with self.assertRaises(ValueError):Q.check_outputs(self.root,{},None,None)
            with self.assertRaises(ValueError):Q.self_convergence(self.root)

    def test_strict_json_duplicate_and_nonfinite(self):
        for i,text in enumerate(('{"x":1,"x":2}','{"x":NaN}','{"x":Infinity}')):
            p=self.root/f'bad{i}.json';p.write_text(text)
            with self.assertRaises(ValueError):Q.strict_json(p)

    def test_external_pin_and_source_map_rejected(self):
        p=self.root/'empty.json';Q.write_json(p,{})
        for pin in ('','G'*64,'0'*64):
            with self.assertRaises(ValueError):Q.pinned(p,pin)
        with self.assertRaises(ValueError):Q.source_authority(p,Q.descriptor(p)['sha256'])
        p2=self.root/'source.json';Q.write_json(p2,{'../escape':'0'*64})
        with self.assertRaises(ValueError):Q.source_authority(p2,Q.descriptor(p2)['sha256'])

    def test_plain_relative_and_output_protection(self):
        for name in ('','../x','/abs','x/../y','./x','x\\y'):
            with self.subTest(name=name),self.assertRaises(ValueError):Q.relative(name)
        folder=self.root/'existing';folder.mkdir();alias=self.root/'alias';alias.symlink_to(folder)
        with self.assertRaises(ValueError):Q.plain(alias/'new')
        with mock.patch.object(Q,'ROOT',self.root):
            self.assertEqual(Q.new_tree(self.root/'fresh'),self.root/'fresh')
            with self.assertRaises(ValueError):Q.new_tree(folder)
            with self.assertRaises(ValueError):Q.new_tree(self.root.parent/'outside')
            with self.assertRaises(ValueError):Q.new_tree(self.root/'new',[self.root/'new'/'input'])

    def test_writers_preserve_existing_and_reject_nonfinite(self):
        p=self.root/'result.json';Q.write_json(p,{'pass_':False});before=p.read_bytes()
        with self.assertRaises(FileExistsError):Q.write_json(p,{'pass_':True})
        self.assertEqual(before,p.read_bytes())
        out=self.root/'bad.json'
        with self.assertRaises(ValueError):Q.write_json(out,{'n':float('inf')})
        self.assertFalse(out.exists())

    def test_stats_parser_invalid_missing_duplicate(self):
        cj=Q.expected_case('active_RJD_split_n8')
        line=' SRMHD_COMP_ISOTH reg_stage_stats: reg_on=T calls=24 active_calls=3 invalid_calls=0 max_nu_ratio=1.0'
        self.assertEqual(Q.parse_stats(line,cj)['calls'],24)
        for text in ('',line+'\n'+line,line.replace('calls=24','calls=25'),line.replace('invalid_calls=0','invalid_calls=1'),line.replace('1.0','NaN'),line.replace('active_calls=3','active_calls=0')):
            with self.subTest(text=text),self.assertRaises(ValueError):Q.parse_stats(text,cj)
        off=Q.expected_case('small_hyper_log_n1')
        self.assertEqual(Q.parse_stats(line.replace('reg_on=T calls=24 active_calls=3','reg_on=F calls=0 active_calls=0').replace('1.0','0.0'),off)['calls'],0)

    def test_form_render_and_pruned_seed_contract(self):
        loader=importlib.util.spec_from_file_location('immutable_case',HERE/'srmhd_case.py')
        C=importlib.util.module_from_spec(loader);loader.loader.exec_module(C)
        with mock.patch.object(Q,'packages',return_value=SimpleNamespace(C=C)):
            default=Q.namelist(Q.expected_case('small_hyper_default_n1'))
            explicit=Q.namelist(Q.expected_case('small_hyper_log_n1'))
            self.assertNotIn('density_diffusion_form',default['numerics_parameters'])
            self.assertEqual(explicit['numerics_parameters']['density_diffusion_form'],"'log'")
            reject=Q.expected_case('reject_pruned');nml=Q.namelist(reject)
            self.assertFalse(reject['ic_used_by_native']);self.assertEqual(nml['initial_condition']['init_type'],"'zero'")
            self.assertTrue(nml['box_parameters']['pruned']);self.assertFalse(nml['numerics_parameters']['filter_lnD'])

    def test_unknownform_and_filter_rejection_are_distinct(self):
        unknown=Q.expected_case('reject_unknown');filt=Q.expected_case('reject_filter')
        self.assertNotEqual(unknown['rejection_marker'],filt['rejection_marker'])
        self.assertTrue(unknown['ic_used_by_native'] and filt['ic_used_by_native'])

    def test_failed_case_prevents_all_aggregate_comparisons(self):
        with mock.patch.object(Q,'compute_guard'),mock.patch.object(Q,'canonical_locations'),mock.patch.object(Q,'verify_inputs'),mock.patch.object(Q,'check_run',return_value={'pass_':False}),mock.patch.object(Q,'packages',side_effect=AssertionError('science after failure')):
            result=Q.analyze(self.root,self.root/'unused','0'*64)
        self.assertFalse(result['pass_']);self.assertFalse(result['comparisons_created'])
        self.assertEqual(len(result['cases']),1)

    def test_old_or_external_output_rejected_before_science_or_write(self):
        old=self.root/'old';old.mkdir();ref=self.root/'old_reference.json'
        with mock.patch.object(Q,'ROOT',self.root),mock.patch.object(Q,'packages',side_effect=AssertionError('scientific import')):
            wanted=self.root/'tests/SRMHD_COMP_ISOTH/runs/density_split_native_20261213'
            manifest=Path(str(wanted)+'_reference')/'manifest.json'
            Q.canonical_locations(runs=wanted,run=wanted/Q.case_names()[0],manifest=manifest)
            for args in (['check',str(old),'--manifest',str(ref),'--sha256','0'*64],
                         ['analyze','--runs',str(old),'--manifest',str(ref),'--sha256','0'*64],
                         ['verify','--runs',str(old),'--manifest',str(ref),'--sha256','0'*64]):
                with self.assertRaises(ValueError):Q.main(args)
        self.assertEqual(list(old.iterdir()),[]);self.assertFalse(ref.exists())


class ScienceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.q=Q.packages()

    def test_uniform_has_exact_zero_correction(self):
        cj=Q.expected_case('uniform_split_n1');g,m,u,initial=Q.initial_state(cj)
        p=m.prim(m.filter_state(u));r=m.rhs(p)
        self.assertTrue((r['corr_k']==0).all())
        self.assertEqual(initial['nu_max'],0.)

    def test_zero_coefficients_keep_exact_same_rhs(self):
        cj=Q.expected_case('small_zero_split_n1');g,m,u,_=Q.initial_state(cj)
        log=Q.make_map(Q.expected_case('small_zero_log_n1'),g);p=m.prim(u)
        self.assertEqual(m.rhs(p)['exp'].tobytes(),log.rhs(p)['exp'].tobytes())

    def test_correction_does_not_change_heat_bath_or_other_rhs(self):
        np=self.q.np;cj=Q.expected_case('small_hyper_split_n1');g,m,u,_=Q.initial_state(cj)
        p=m.prim(u);r=m.rhs(p);base=Q.make_map(Q.expected_case('small_hyper_log_n1'),g).rhs(p)
        self.assertEqual(r['q'].tobytes(),base['q'].tobytes());self.assertEqual(r['qW'],base['qW'])
        self.assertEqual(r['qWv'].tobytes(),base['qWv'].tobytes());self.assertEqual(r['exp'][1:].tobytes(),base['exp'][1:].tobytes())
        self.assertTrue(np.allclose(r['exp'][0]-base['exp'][0],r['corr_k'],rtol=1e-12,atol=1e-14))

    def test_roundtrip_correction_budget_and_semidiscrete_mass(self):
        np=self.q.np;cj=Q.expected_case('small_hyper_split_n1');g,m,u,initial=Q.initial_state(cj)
        p=m.prim(u);r=m.rhs(p);b=m.stage_budget(p,r);applied=g.ifft(r['corr_k'])
        self.assertEqual(float(np.sum(p['D']*applied))*g.dV,b[-2])
        Ls=g.ifft(-m.rate[0]*u[0]);expected=float(np.sum(p['D']*(Ls+applied)))*g.dV
        self.assertLessEqual(abs(expected),256*np.finfo(float).eps*max(initial['M0']/cj['dt_adv'],1))

    def test_active_RJD_and_all_budget_shapes(self):
        for name,cols in [('uniform_log_n1',20),('uniform_split_n1',22),('active_RJD_split_n8',24)]:
            cj=Q.expected_case(name);g,m,u,initial=Q.initial_state(cj)
            result=m.run(u,cj['dt'],1)
            self.assertEqual(result['budget'].shape,(1,cols))
            if cj['reg_on']:self.assertGreater(initial['nu_max'],0.)

    def test_nonfinite_stage_is_rejected(self):
        cj=Q.expected_case('small_hyper_split_n1');g,m,u,_=Q.initial_state(cj)
        u=u.copy();u[0,0,0,0]=float('nan')
        with self.assertRaises(ValueError):m.prim(u)


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__);phase=parser.add_mutually_exclusive_group(required=True)
    phase.add_argument('--stdlib-only',action='store_true');phase.add_argument('--science-only',action='store_true')
    parser.add_argument('--report',type=Path,required=True);parser.add_argument('--source-manifest',type=Path);parser.add_argument('--source-sha256')
    a=parser.parse_args(argv);report=Q.plain(a.report);Q.need(not report.exists() and report.parent.is_dir(),'new test report required')
    source_pin=None
    if a.science_only:
        Q.compute_guard();Q.need(a.source_manifest is not None and a.source_sha256 is not None,'science source authority required')
        Q.source_authority(a.source_manifest,a.source_sha256);source_pin=a.source_sha256
    cls=ScienceTests if a.science_only else MetadataTests
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(cls);result=unittest.TextTestRunner(verbosity=2).run(suite)
    expected=6 if a.science_only else 17
    data=dict(schema='srmhd-density-split-native-tests-v1',tests=result.testsRun,skips=len(result.skipped),errors=len(result.errors),failures=len(result.failures),
        pass_=bool(result.wasSuccessful() and result.testsRun==expected and not result.skipped),
        scope='guarded mirror mathematics only; no native or compiler' if a.science_only else 'stdlib metadata only; no NumPy/science/native/compiler',
        source_manifest_sha256=source_pin,spec_sha256=Q.SPEC_SHA256,native_executions=0)
    Q.write_json(report,data);return 0 if data['pass_'] else 1


if __name__=='__main__':
    raise SystemExit(main())
