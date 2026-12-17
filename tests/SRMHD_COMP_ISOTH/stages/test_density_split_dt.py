#!/usr/bin/env python3
"""Metadata/byte controls only; scientific terminal comparisons run on compute."""
import argparse,ast,copy,hashlib,importlib.util,json,math,re,sys,tempfile,unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
HERE=Path(__file__).resolve().parent
sp=importlib.util.spec_from_file_location('_dt_under_test',HERE/'density_split_dt.py');D=importlib.util.module_from_spec(sp);sp.loader.exec_module(D)
EXPECTED_TESTS=20
class MetadataTests(unittest.TestCase):
 def setUp(self):
  self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup);self.root=Path(self.temp.name).resolve()
 def rejected(self,fn,*a,**kw):
  with self.assertRaises((ValueError,OSError)):fn(*a,**kw)
 def test_01_matrix_scope(self):
  s=D.read_spec();self.assertEqual(D.case_names(),[m+'_n'+str(n) for n in (128,256,512) for m in ('log','split')])
  self.assertEqual(sum(D.expected_case(n)['nstep'] for n in D.case_names()),1792)
  self.assertEqual(len(s['baseline_sources']),340);self.assertEqual(len(s['runtime_source_paths']),344)
  self.assertFalse(s['scope']['production_adoption']);self.assertFalse(s['checks']['new_native_RK_mirror'])
  self.assertEqual((s['runtime']['h_rt_s'],s['runtime']['workflow_timeout_s'],s['runtime']['last_tail_reserve_s']),(1500,1440,260));self.assertEqual(s['runtime']['native_advanced_steps_max'],1792)
 def test_02_exact_common_time(self):
  cases=[D.expected_case(n) for n in D.case_names()];self.assertEqual({c['t_end'] for c in cases},{128*D.read_spec()['physics']['dt']})
  for cj in cases:self.assertEqual(cj['dt']*cj['nstep'],cj['t_end']);self.assertEqual(cj['dt_div'],cj['nstep']//128)
  self.assertEqual(cases[2]['dt']*2,cases[0]['dt']);self.assertEqual(cases[4]['dt']*4,cases[0]['dt'])
 def test_03_nonforcing_checker_contract(self):
  for name in D.case_names():
   c=D.expected_case(name);self.assertEqual(c['profile'],'mature');self.assertEqual(c['N'],64);self.assertEqual(c['diffusion'],'hyper');self.assertFalse(c['expected_rejection']);self.assertFalse(c['forcing']);self.assertTrue(c['reg_on']);self.assertEqual(c['dissip'],c['hyper']);self.assertEqual(c['budget_columns'],22 if c['method']=='log' else 24)
  self.rejected(D.expected_case,'log_n1024')
 def test_04_compute_guards(self):
  r=Path(D.read_spec()['remote_root']);kw=dict(environ={'JOB_ID':'123','NSLOTS':'4','NHOSTS':'1'},system='Linux',isolated=1,no_bytecode=True,root=r,cwd=r)
  D.compute_guard(**kw)
  for k,v in [('system','Darwin'),('isolated',0),('no_bytecode',False),('root',self.root),('cwd',self.root)]:
   bad=dict(kw);bad[k]=v;self.rejected(D.compute_guard,**bad)
  for k,v in [('JOB_ID',''),('NSLOTS','8'),('NHOSTS','2')]:
   bad=copy.deepcopy(kw);bad['environ'][k]=v;self.rejected(D.compute_guard,**bad)
 def test_05_lazy_import_boundary(self):
  tree=ast.parse((HERE/'density_split_dt.py').read_text(),feature_version=(3,9));self.assertFalse(any(isinstance(n,ast.Import) and any(a.name=='numpy' for a in n.names) for n in tree.body))
  node=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='packages');self.assertEqual(ast.unparse(node.body[0]),'compute_guard()')
  with patch.dict(D.os.environ,{},clear=True),patch.object(D.importlib,'import_module',side_effect=AssertionError('scientific import')):self.rejected(D.packages)
 def test_06_shared_body_unchanged(self):
  D.helper_authority();s=D.read_spec();rule=s['helper_delta'];raw=(HERE/'density_split_native.py').read_bytes();restored=D.restored_helper(raw,rule)
  self.assertEqual(hashlib.sha256(restored).hexdigest(),s['baseline_sources'][rule['path']])
  self.assertEqual(restored.count(rule['old_guard_line'].encode()),1)
  self.assertNotIn('AST_sha256',json.dumps(rule));self.assertIn('calliope_srmhd_density_split_dt_20261214_r2',rule['new_guard_line'])
  # Even a re-pinned new-file digest cannot authorize a body edit or duplicate/missing line.
  bad=raw.replace(b'def check_outputs(',b'def check_outputs (',1);self.assertNotEqual(bad,raw)
  self.rejected(D.restored_helper,bad,dict(rule,new_sha256=hashlib.sha256(bad).hexdigest()))
  for bad in (raw+rule['new_guard_line'].encode(),raw.replace(rule['new_guard_line'].encode(),b'',1)):
   self.rejected(D.restored_helper,bad,dict(rule,new_sha256=hashlib.sha256(bad).hexdigest()))
 def test_07_shared_guard_allocation(self):
  sp=importlib.util.spec_from_file_location('_shared_guard_fixture',HERE/'density_split_native.py');Q=importlib.util.module_from_spec(sp);sp.loader.exec_module(Q)
  kw=dict(environ={'JOB_ID':'123','NSLOTS':'4','NHOSTS':'1'},isolated=1,no_bytecode=True,system='Linux',root_name='calliope_srmhd_density_split_dt_20261214_r2')
  Q.compute_guard(**kw);kw['environ']={};self.rejected(Q.compute_guard,**kw)
 def test_08_safe_paths_alias(self):
  for n in ('../x','/x','x//y','x/./y','x\\y',''):self.rejected(D.relative,n)
  p=self.root/'file';p.write_text('bytes');a=self.root/'alias';a.symlink_to(p);self.rejected(D.descriptor,a)
 def test_09_strict_json_and_pin(self):
  p=self.root/'j'
  for text in ('{"a":1,"a":2}','{"x":NaN}','{"x":Infinity}'):
   p.write_text(text);self.rejected(D.strict_json,p)
  p.write_text('{"a":1}');pin=D.descriptor(p)['sha256'];self.assertEqual(D.pinned(p,pin),{'a':1});p.write_text('{"a":2}');self.rejected(D.pinned,p,pin)
 def test_10_exclusive_writers(self):
  p=self.root/'j';D.write_json(p,{'pass_':False});self.rejected(D.write_json,p,{'pass_':True});self.assertFalse(D.strict_json(p)['pass_'])
  q=self.root/'copy';D.copy_new(p,q);self.assertEqual(D.descriptor(p),D.descriptor(q));self.rejected(D.copy_new,p,q)
  bad=self.root/'bad';self.rejected(D.write_json,bad,{'x':math.inf});self.assertFalse(bad.exists())
 def test_11_canonical_root(self):
  self.rejected(D.locations,runs=self.root);self.rejected(D.locations,run=self.root/'log_n128');self.rejected(D.locations,context=self.root/D.CONTEXT)
  self.rejected(D.locations,runs=Path(D.read_spec()['authorities']['donor']['root']))
 def test_12_exact_eight_ic(self):
  run=self.root/'case';(run/'ic').mkdir(parents=True)
  for f in D.FIELDS+('time',):(run/'ic'/(f+'.dat')).write_bytes(b'x')
  D.E.ic_leaves(run);p=run/'ic/extra';p.write_text('tamper');self.rejected(D.E.ic_leaves,run);p.unlink()
  node=next(n for n in ast.parse((HERE/'density_split_dt.py').read_text()).body if isinstance(n,ast.FunctionDef) and n.name=='read_context');self.assertTrue(any(isinstance(n,ast.Call) and ast.unparse(n.func)=='E.ic_leaves' for n in ast.walk(node)))
 def test_13_selected_origin_snapshot(self):
  p=self.root/'old';p.write_text('original');rows=[dict(path=str(p),**D.descriptor(p))];self.assertTrue(D.verify_origin_snapshot(rows)['pass_'])
  (self.root/'unselected').write_text('unvisited');self.assertEqual(D.verify_origin_snapshot(rows)['checked_files'],1)
  p.write_text('changed');self.assertFalse(D.verify_origin_snapshot(rows)['pass_'])
 def test_14_no_force_nml_metadata(self):
  # Actual immutable stdlib renderer, without changing its globals or calling old packages.
  sp=importlib.util.spec_from_file_location('_render_fixture',HERE/'srmhd_case.py');C=importlib.util.module_from_spec(sp);sp.loader.exec_module(C)
  nml=D.namelist(D.expected_case('log_n128'),C);self.assertFalse(nml['force']['driven']);self.assertEqual(nml['force']['nfields'],0);self.assertEqual(nml['force']['stir_seed'],314159);self.assertEqual(nml['forced_fields'],{})
  rendered=C.render(nml);self.assertIn('driven = F',rendered);self.assertIn('nfields = 0',rendered)
  nml2=D.namelist(D.expected_case('split_n128'),C);self.assertEqual(nml['force'],nml2['force'])
 def test_15_executed_input_contract(self):
  C=SimpleNamespace(render=lambda n:'dt = 0.25\nmax_wall_time = 100\ndriven = F\n');p=self.root/'calliope_run.in'
  with patch.object(D,'namelist',return_value={}):
   p.write_text('dt = 0.25\nmax_wall_time = 50\ndriven = F\n');D.executed_input(self.root,{},C)
   for text in ('dt = 0.5\nmax_wall_time = 50\ndriven = F\n','dt = 0.25\nmax_wall_time = -1\ndriven = F\n','dt = 0.25\nmax_wall_time = 50\ndriven = T\n'):
    p.write_text(text);self.rejected(D.executed_input,self.root,{},C)
 def test_16_attempt_authority(self):
  run=self.root/'log_n128';run.mkdir();c=D.expected_case(run.name);(run/'calliope.in').write_text('pinned')
  a=dict(ordinal=1,native_runs=1,resolved_origin_exe=c['exe'],exe_sha256=c['exe_sha256'],nstep=128,input_sha256=D.descriptor(run/'calliope.in')['sha256'],retry=False,independent_zero_origin=True)
  D.write_json(run/'attempt.json',a);D.write_json(run/'process_exit.json',dict(status=0,timed_out=False,elapsed_s=1.));D.process_metadata(run,c,'exit 0');self.rejected(D.process_metadata,run,c,'exit 1')
  (run/'attempt.json').write_text(json.dumps(dict(a,retry=True)));self.rejected(D.process_metadata,run,c,'exit 0')
 def test_17_zero_ratio_report(self):
  self.assertIsNone(D.scalar_ratio(1.,0.));self.assertEqual(D.scalar_ratio(2.,1.),2.)
  s=D.read_spec()['self_convergence'];self.assertFalse(s['accuracy_gate']);self.assertFalse(s['interpolation']);self.assertEqual(s['classification'],'reported_only')
 def test_18_finite_optional_detail(self):
  r=dict(pass_=False,notes=[])
  try:r.update(D.E.json_finite_record({'signed':math.inf}),pass_=True)
  except ValueError:r['notes'].append('nonfinite optional detail')
  D.write_json(self.root/'false_postcheck.json',r);self.assertFalse(D.strict_json(self.root/'false_postcheck.json')['pass_'])
 def test_19_partial_failfast(self):
  called=[]
  def check(run,*args):called.append(run.name);return dict(case=run.name,pass_=False,notes=['coverage_unmet'])
  with patch.object(D,'compute_guard'),patch.object(D,'locations'),patch.object(D,'read_context',return_value=({},None,None)),patch.object(D,'check',side_effect=check):r=D.analyze(self.root,self.root/D.CONTEXT,'a'*64)
  self.assertEqual(called,['log_n128']);self.assertFalse(r['pass_']);self.assertIsNone(r['self_convergence']);self.assertEqual(len(r['cases']),1);D.write_json(self.root/D.SUMMARY,r)
 def test_20_failure_evidence(self):
  p=self.root/'density_diffusion_fail_p000000.dat';p.write_text('# stored tt is not stage time\n1 NaN\n')
  d=D.E.failure_evidence(self.root,'nonfinite density diffusion at 1 points (step 17, stage 2)');self.assertEqual(d['stdout_step_stage'],[{'step':17,'stage':2}]);self.assertEqual(d['files'][p.name],D.descriptor(p))

def main(argv=None):
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--stdlib-only',required=True,action='store_true');p.add_argument('--report',type=Path,required=True);a=p.parse_args(argv)
 files=[HERE/n for n in ('density_split_dt.py','density_split_dt_spec.json','test_density_split_dt.py','density_split_native.py')];before={str(x):hashlib.sha256(x.read_bytes()).hexdigest() for x in files}
 r=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(MetadataTests));unchanged=before=={str(x):hashlib.sha256(x.read_bytes()).hexdigest() for x in files}
 good=r.wasSuccessful() and r.testsRun==20 and not r.skipped and unchanged
 D.write_json(a.report,dict(schema='srmhd-density-split-dt-stdlib-v1',pass_=good,tests=r.testsRun,expected_tests=20,python_version=list(sys.version_info[:3]),skips=len(r.skipped),errors=len(r.errors),failures=len(r.failures),source_unchanged=unchanged,sources_unchanged=unchanged,source_sha256=before,scientific_tests_executed=0,native_solver_runs=0,qsub_calls=0))
 return 0 if good else 1
if __name__=='__main__':raise SystemExit(main())
