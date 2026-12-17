#!/usr/bin/env python3
"""Twenty-four stdlib metadata/byte tests. Fourier fixtures are compute-only."""
import argparse
import ast
import copy
import hashlib
import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

HERE=Path(__file__).resolve().parent
sp=importlib.util.spec_from_file_location('_modal_under_test',HERE/'modal_order.py')
O=importlib.util.module_from_spec(sp);sp.loader.exec_module(O)


class MetadataTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.root=Path(self.tmp.name).resolve()
    def reject(self,f,*a,**k):
        with self.assertRaises((ValueError,OSError,KeyError)):f(*a,**k)
    def fixture_case(self):
        c=O.case_rules()[0];cj=copy.deepcopy(O.read_spec()['physics']);cj.update(case=c['case'],nstep=c['nstep'],dt=c['dt'],t_end=c['terminal_time'],grid=[64]*3,nproc=4,dims=[2,2],reg_on=False,forcing=False,density_diffusion_form='split_D',budget_columns=22,exe_sha256=O.read_spec()['binary']['sha256'])
        return c,cj
    def test_01_source_partition(self):
        s=O.read_spec();self.assertEqual(len(s['previous_runtime_sources']),356);self.assertEqual(len(s['runtime_source_paths']),360)
        self.assertEqual(len(s['new_exact_paths']),4);self.assertFalse(set(s['previous_runtime_sources'])&set(s['new_exact_paths']))
    def test_02_matrix_times_separate(self):
        rules=O.case_rules();self.assertEqual(len(rules),10);self.assertEqual(sum(map(len,O.pair_plan().values())),8)
        self.assertEqual(len(O.read_spec()['selected']['triples']),6)
        self.assertEqual(len({r['terminal_time'] for r in rules if r['family']=='long'}),1)
        self.assertNotEqual(rules[0]['terminal_time'],rules[-1]['terminal_time'])
        for family,pairs in O.pair_plan().items():self.assertTrue(all(a.startswith(family+'_') and b.startswith(family+'_') for a,b in pairs))
    def test_03_physical_case_positive_and_mutants(self):
        rule,cj=self.fixture_case();self.assertTrue(O.validate_case(cj,rule))
        for k,v in [('B0',1.),('dt',.1),('nstep',999),('rec_tol',1e-10),('reg_on',True),('forcing',True),('exe_sha256','0'*64)]:self.reject(O.validate_case,dict(cj,**{k:v}),rule)
    def test_04_alloc_guard(self):
        r=Path(O.REMOTE_ROOT);kw=dict(environ={'JOB_ID':'123','NSLOTS':'4','NHOSTS':'1'},system='Linux',isolated=1,no_bytecode=True,root=r,cwd=r);O.compute_guard(**kw)
        for k,v in [('system','Darwin'),('isolated',0),('no_bytecode',False),('root',self.root),('cwd',self.root)]:self.reject(O.compute_guard,**dict(kw,**{k:v}))
        for k,v in [('JOB_ID','0'),('NSLOTS','1'),('NHOSTS','2')]:
            bad=copy.deepcopy(kw);bad['environ'][k]=v;self.reject(O.compute_guard,**bad)
    def test_05_guard_before_scientific_import(self):
        before={n for n in sys.modules if n=='numpy' or n.startswith('numpy.')}
        with patch.dict(O.os.environ,{},clear=True),patch.object(O,'verify',side_effect=AssertionError('science path reached')):self.reject(O.packages,self.root,self.root/O.CONTEXT,'a'*64)
        self.assertEqual(before,{n for n in sys.modules if n=='numpy' or n.startswith('numpy.')})
    def test_06_canonical_paths(self):
        self.reject(O.locations,runs=self.root);self.reject(O.locations,context=self.root/O.CONTEXT)
        self.assertEqual(O.locations(),O.ROOT/O.read_spec()['output'])
    def test_07_strict_JSON(self):
        p=self.root/'input.json'
        for raw in ('{"a":1,"a":2}','{"a":NaN}'):
            p.write_text(raw);self.reject(O.strict_json,p)
    def test_08_exclusive_and_alias(self):
        p=self.root/'report';O.write_json(p,dict(pass_=False));self.reject(O.write_json,p,dict(pass_=True));self.assertFalse(O.strict_json(p)['pass_'])
        (self.root/'alias').symlink_to(p);self.reject(O.descriptor,self.root/'alias')
    def test_09_runtime_source_positive_and_repin_previous_mutant(self):
        s=copy.deepcopy(O.read_spec());sources={}
        for n in s['runtime_source_paths']:
            p=self.root/n;p.parent.mkdir(parents=True,exist_ok=True);p.write_text('immutable source fixture');sources[n]=O.descriptor(p)['sha256']
        s['previous_runtime_sources']={n:sources[n] for n in s['previous_runtime_sources']};f=self.root/'source.json';O.write_json(f,sources)
        with patch.object(O,'ROOT',self.root),patch.object(O,'read_spec',return_value=s):
            self.assertEqual(O.source_authority(f,O.descriptor(f)['sha256']),sources)
            n=next(iter(s['previous_runtime_sources']));p=self.root/n;p.write_text('tampered previous source');sources[n]=O.descriptor(p)['sha256'];f.write_text(json.dumps(sources))
            self.reject(O.source_authority,f,O.descriptor(f)['sha256'])
    def test_10_bad_map_pin_count(self):
        p=self.root/'map';O.write_json(p,{});self.reject(O.source_authority,p,O.descriptor(p)['sha256']);self.reject(O.pinned,p,'0'*64)
    def test_11_selected_scope_and_old128(self):
        s=O.read_spec();self.assertEqual([len(d['selected_leaves']) for d in s['data_authorities']],[50,32,62])
        old=s['data_authorities'][0];self.assertTrue(any('/off_n128/restart/lnD.dat' in n for n in old['selected_leaves']))
        self.assertEqual(sum('/ic/' in n for n in old['selected_leaves']),8)
        self.assertEqual([d['source_count'] for d in s['data_authorities']],[348,352,356]);self.assertEqual(s['reader_authority']['source_count'],344);self.assertEqual(s['binary']['compiled_source_files'],332)
    def test_12_observed_map_is_MF_binding_not_full_raw_read(self):
        p=dict(pass_=True,case='old',scientific_verdict='not_assessed',production_adoption=False,observed_sha256={'unselected/raw':'a'*64});m=dict(files={'unselected/raw':{'sha256':'a'*64}})
        self.assertTrue(O.observed_binding(p,'old',m));m['files']['unselected/raw']['sha256']='b'*64;self.reject(O.observed_binding,p,'old',m)
        m['files']['unselected/raw']['sha256']='a'*64;p['implementation_check']={'observed_sha256':{'nested-only':'c'*64}};m['files']['nested-only']={'sha256':'c'*64}
        self.assertTrue(O.observed_binding(p,'old',m));p['implementation_check']['observed_sha256']['nested-only']='d'*64;self.reject(O.observed_binding,p,'old',m)
    def test_13_selected_bytes_tamper(self):
        p=self.root/'raw';p.write_bytes(b'byte fixture');mf=dict(files={'raw':O.descriptor(p)})
        rows=O.selected_snapshot(self.root,mf,['raw']);self.assertTrue(O.verify_origin_snapshot(rows)['pass_']);p.write_bytes(b'changed');self.reject(O.selected_snapshot,self.root,mf,['raw']);self.assertFalse(O.verify_origin_snapshot(rows)['pass_'])
    def test_14_canonical_reader_no_global_rebase(self):
        tree=ast.parse((HERE/'modal_order.py').read_text());f=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='packages');text=ast.unparse(f)
        self.assertIn('Q.packages()',text);self.assertIn('O.verify_project_imports(on)',text)
        for n in ast.walk(tree):
            if isinstance(n,ast.Assign):self.assertFalse(any(isinstance(t,ast.Attribute) and isinstance(t.value,ast.Name) and t.value.id in ('O','E','Q','q') for t in n.targets))
    def test_15_no_unit_floor_in_integrity_definition(self):
        tree=ast.parse((HERE/'modal_order.py').read_text());f=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='identity');text=ast.unparse(f)
        self.assertIn('max(abs(lhs), abs(rhs))',text);self.assertIn('4096 * sys.float_info.epsilon',text);self.assertNotIn('max(1',text)
        self.assertEqual(ast.unparse(f.body[0]),'compute_guard()')
    def test_16_full_modes_weights_and_difference_first(self):
        t=ast.parse((HERE/'modal_order.py').read_text());f={n.name:n for n in t.body if isinstance(n,ast.FunctionDef)};text=ast.unparse(f['coefficient_report'])
        self.assertIn('weight[:, :, 1:-1] = 2',text);self.assertIn('g.ikx',text);self.assertIn('g.ikz',text);self.assertNotIn('g.mask',text)
        p=ast.unparse(f['pair_fields']);self.assertLess(p.index('delta ='),p.index('g.fft'));self.assertIn('raw - coefficients',p)
    def test_17_zero_ratio_order_contract(self):
        self.assertEqual(O.ratio_order(0.,1.),dict(ratio=0.,p=None));self.assertEqual(O.ratio_order(1.,0.),dict(ratio=None,p=None));self.assertEqual(O.ratio_order(2.,1.),dict(ratio=2.,p=1.))
    def test_18_all_scopes_and_no_raw_Parseval(self):
        t=ast.parse((HERE/'modal_order.py').read_text());f={n.name:n for n in t.body if isinstance(n,ast.FunctionDef)};text=ast.unparse(f['coefficient_report'])
        for key in ('shell_power','shell_L2','shell_fraction','signed_zero_real','zero_imaginary_reference','aggregate'):self.assertIn(key,text)
        self.assertEqual(len(O.read_spec()['selected']['bands']),6);self.assertEqual(O.read_spec()['selected']['shells'],list(range(33)))
        self.assertIn('real_delta=None',ast.unparse(f['coefficient_report']))
        selftest=next(n for n in t.body if isinstance(n,ast.FunctionDef) and n.name=='selftest');source=ast.unparse(selftest)
        self.assertIn('pair_fields(g, real, np.ones_like(real), np)',source)
        self.assertIn('np.cos(2 * np.pi * y / 8)',source)
    def test_19_one_shot_attempts(self):
        for phase in ('selftest','analysis'):
            O.claim_attempt(self.root,phase,'a'*64);self.reject(O.claim_attempt,self.root,phase,'a'*64)
        self.reject(O.claim_attempt,self.root,'native','a'*64)
    def test_20_selftest_partial_without_scientific_execution(self):
        with patch.object(O,'compute_guard'),patch.object(O,'locations',return_value=self.root),patch.object(O,'packages',side_effect=ValueError('metadata fixture stop')):r=O.selftest(self.root,self.root/O.CONTEXT,'a'*64)
        self.assertFalse(r['pass_']);self.assertEqual(r['tests'],0);self.assertEqual(r['expected_tests'],8);self.assertEqual(r['native_solver_runs'],0)
        self.assertTrue((self.root/O.SELFTEST).is_file());self.assertTrue(r['notes'])
    def test_21_analysis_partial_and_no_retry(self):
        O.write_json(self.root/O.SELFTEST,dict(pass_=True,tests=8,expected_tests=8,skips=0,native_solver_runs=0,build_executions=0,context_sha256='a'*64,spec_sha256=O.SPEC_SHA256))
        with patch.object(O,'compute_guard'),patch.object(O,'locations',return_value=self.root),patch.object(O,'packages',side_effect=ValueError('metadata fixture stop')):
            r=O.analyze(self.root,self.root/O.CONTEXT,'a'*64);self.reject(O.analyze,self.root,self.root/O.CONTEXT,'a'*64)
        self.assertFalse(r['pass_']);self.assertEqual((r['cases_decoded'],r['pair_count'],r['triple_count']),(0,0,0));self.assertEqual(r['analysis_executions'],1)
        # Real scalar ratio assembly, with synthetic finite metadata standing
        # for pair norms, must not leave Inf in a missing/invalid summary.
        out=self.root/'overflow';out.mkdir();O.copy_new(self.root/O.SELFTEST,out/O.SELFTEST)
        def metric(value):
            scopes=dict(shell_L2=[value],bands=[dict(bounds=[0,0],L2=value)],partitions={k:dict(L2=value) for k in ('full','zero','nonzero')})
            return dict(components={'scalar':scopes},aggregate=scopes)
        count=[0]
        def pair(*args):
            count[0]+=1;return {'canonical_real_delta_first':metric(1e308 if count[0]%2 else 1e-308)}
        data={'fixture':{'cases':{c['id']:dict(rule=c,cj={},run=out) for c in O.case_rules()}}}
        with patch.object(O,'compute_guard'),patch.object(O,'locations',return_value=out),patch.object(O,'packages',return_value=(None,SimpleNamespace(np=None),{},{})),patch.object(O,'data_origins',return_value=(data,[])),patch.object(O,'endpoint',return_value=(None,{'primitive':{'fixture':0.}}, {}, {})),patch.object(O,'pair_fields',side_effect=pair):
            bad=O.analyze(out,out/O.CONTEXT,'a'*64)
        saved=O.strict_json(out/O.SUMMARY);self.assertFalse(saved['pass_']);self.assertEqual(saved['triples'],{});self.assertEqual(saved['triple_count'],0);self.assertTrue(bad['notes'])
    def test_22_one_endpoint_primitive_no_filter_or_native(self):
        t=ast.parse((HERE/'modal_order.py').read_text());f=next(n for n in t.body if isinstance(n,ast.FunctionDef) and n.name=='endpoint');s=ast.unparse(f)
        self.assertEqual(sum(isinstance(n,ast.Call) and isinstance(n.func,ast.Attribute) and n.func.attr=='prim' for n in ast.walk(f)),1)
        self.assertNotIn('filter_state',s);self.assertNotIn('check_outputs',s);self.assertNotIn('np.fft',s)
        self.assertFalse(any(isinstance(n,ast.Call) and ast.unparse(n.func) in ('subprocess.run','subprocess.Popen','os.system') for n in ast.walk(t)))
    def test_23_fixed_triples_and_partial_counts(self):
        s=O.read_spec()['selected'];self.assertEqual(len(s['triples']),6)
        for label,steps in s['triples'].items():
            self.assertEqual(steps[1],2*steps[0]);self.assertEqual(steps[2],2*steps[1]);self.assertTrue(set(steps)<=set(s['endpoint_cases'][label.split('_')[0]]))
        self.assertEqual(s['job']['native_max'],0);self.assertEqual(s['job']['analysis_max'],1);self.assertEqual(s['job']['selftest_max'],1)
    def test_24_original_bridge_preserves_missing_reference(self):
        old={'fields':{'lnrho':dict(coarse_half_L2=.25,half_quarter_L2=.125)}}
        data={'oldoff':dict(summary={'self_convergence_off':old},rule={'summary_sha256':'a'*64})}
        metric={'canonical_real_delta_first':{'aggregate':{'partitions':{'full':dict(coarse_half_L2=.5,half_quarter_L2=.125)}}}}
        triples={'long_original':{'fields':{'primitive':{'lnrho':metric},'stored':{'lnD':metric}}}}
        with patch.object(O,'compute_guard'):rows=O.original_bridge(data,triples)
        self.assertEqual(rows[0]['values']['coarse_half_L2']['signed_discrepancy'],.25)
        self.assertIsNone(rows[1]['original_record']);self.assertIsNone(rows[1]['values']['coarse_half_L2']['original']);self.assertFalse(rows[1]['original_decision_changed'])


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--stdlib-only',action='store_true',required=True);p.add_argument('--report',type=Path,required=True);a=p.parse_args(argv)
    files=[HERE/n for n in ('modal_order.py','modal_order_spec.json','test_modal_order.py')];before={str(x):hashlib.sha256(x.read_bytes()).hexdigest() for x in files}
    result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(MetadataTests));unchanged=before=={str(x):hashlib.sha256(x.read_bytes()).hexdigest() for x in files}
    passed=result.wasSuccessful() and result.testsRun==24 and not result.skipped and unchanged
    O.write_json(a.report,dict(pass_=passed,tests=result.testsRun,expected_tests=24,skips=len(result.skipped),errors=len(result.errors),failures=len(result.failures),source_unchanged=unchanged,sources_unchanged=unchanged,python_version=list(sys.version_info[:3]),scientific_tests_executed=0,native_solver_runs=0,qsub_calls=0))
    return 0 if passed else 1


if __name__=='__main__':raise SystemExit(main())
