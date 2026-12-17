#!/usr/bin/env python3
"""Twenty-four metadata/byte regressions; no scientific imports or calculations."""
import argparse,ast,copy,hashlib,importlib.util,json,math,re,sys,tempfile,unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
HERE=Path(__file__).resolve().parent
sp=importlib.util.spec_from_file_location('_off_under_test',HERE/'density_split_recovery_control.py');O=importlib.util.module_from_spec(sp);sp.loader.exec_module(O)
class MetadataTests(unittest.TestCase):
 def setUp(self):
  self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.root=Path(self.tmp.name).resolve()
 def rejected(self,fun,*a,**kw):
  with self.assertRaises((ValueError,OSError)):fun(*a,**kw)
 def test_01_fixed_design(self):
  s=O.read_spec();self.assertEqual(len(s['baseline_sources']),348);self.assertEqual(len(s['previous_runtime_sources']),368);self.assertEqual(len(s['runtime_source_paths']),372)
  self.assertEqual(O.case_names(),['rectol_default','rectol_tight','rectol_loose']);self.assertEqual(sum(O.expected_case(n)['nstep'] for n in O.case_names()),384)
  self.assertFalse(s['p_gate']);self.assertFalse(s['accuracy_gate']);self.assertFalse(s['mass_improvement_gate']);self.assertEqual(s['job']['last_tail_s'],200);self.assertEqual(s['job']['h_rt_s'],600);self.assertEqual(s['job']['workflow_s'],540)

 def test_02_common_time_off(self):
  rows=[O.expected_case(n) for n in O.case_names()];self.assertEqual(len({r['t_end'] for r in rows}),1)
  for c in rows:
   self.assertEqual(c['nstep'],128);self.assertEqual(c['dt_div'],16);self.assertEqual(c['dt']*128,c['t_end']);self.assertEqual(c['t_end'],8*O.read_spec()['physics']['dt'])
   self.assertFalse(c['reg_on']);self.assertFalse(c['forcing']);self.assertEqual(c['budget_columns'],22);self.assertEqual(c['N'],64);self.assertEqual(c['profile'],'mature');self.assertFalse(c['expected_rejection']);self.assertEqual(c['rec_maxit'],100)
  self.assertEqual([c['rec_tol'] for c in rows],[1e-14,1e-16,1e-8]);self.assertEqual([r['role'] for r in O.read_spec()['scalar_reference_authorities']],['mid']);self.rejected(O.expected_case,'off_n4096')
 def test_03_column_contract(self):
  c=O.column_contract();self.assertEqual(c['ncols'],22);self.assertEqual(c['correction_mass_one_based'],21);self.assertEqual(c['correction_energy_one_based'],22);self.assertEqual(c['RJD_columns'],[]);self.assertEqual(c['pure_alias'],'column10-column22')
  self.assertNotIn(19,c['rate_columns_one_based']);self.assertNotIn(20,c['rate_columns_one_based']);self.assertIn(21,c['rate_columns_one_based'])
 def test_04_compute_guard(self):
  r=Path(O.read_spec()['remote_root']);kw=dict(environ={'JOB_ID':'123','NSLOTS':'4','NHOSTS':'1'},system='Linux',isolated=1,no_bytecode=True,root=r,cwd=r);O.compute_guard(**kw)
  for k,v in [('system','Darwin'),('isolated',0),('no_bytecode',False),('root',self.root),('cwd',self.root)]:
   bad=dict(kw);bad[k]=v;self.rejected(O.compute_guard,**bad)
  for k,v in [('JOB_ID','0'),('NSLOTS','8'),('NHOSTS','2')]:
   bad=copy.deepcopy(kw);bad['environ'][k]=v;self.rejected(O.compute_guard,**bad)
 def test_05_lazy_science(self):
  text=(HERE/'density_split_recovery_control.py').read_text();t=ast.parse(text,feature_version=(3,9));self.assertFalse(any(isinstance(n,ast.Import) and any(x.name=='numpy' for x in n.names) for n in t.body));node=next(n for n in t.body if isinstance(n,ast.FunctionDef) and n.name=='packages');self.assertEqual(ast.unparse(node.body[0]),'compute_guard()')
  with patch.dict(O.os.environ,{},clear=True),patch.object(O,'on_origin_data',side_effect=AssertionError('origin/science reached')):self.rejected(O.packages)
 def test_06_on_origin_auth(self):
  old=self.root/'on';old.mkdir();q=old/'Q.py';q.write_text('# fixed checker metadata fixture\n');summary=old/'summary_density_split_dt.json';O.write_json(summary,dict(pass_=True,scientific_verdict='not_assessed',production_adoption=False))
  sources={'Q.py':O.descriptor(q)['sha256']};sources.update({'not_imported_%03d.txt'%i:'0'*64 for i in range(343)});mfsource=old/'source.json';O.write_json(mfsource,sources)
  leaves=['Q.py','source.json','summary_density_split_dt.json'];manifest=old/'manifest.json';O.write_json(manifest,dict(job_id=1,operational_success=True,files={n:O.descriptor(old/n) for n in leaves}))
  rule=dict(root=str(old),manifest='manifest.json',manifest_sha256=O.descriptor(manifest)['sha256'],source_manifest='source.json',source_manifest_sha256=O.descriptor(mfsource)['sha256'],helper_source_paths=['Q.py'],selected_leaves=leaves,identity={'job_id':1},checker_path='Q.py',checker_sha256=O.descriptor(q)['sha256'],on_runs='.',on_summary_sha256=O.descriptor(summary)['sha256'])
  # The fixture uses a canonical relative summary path, without weakening production path checks.
  (old/'run').mkdir();(old/'run/summary_density_split_dt.json').write_bytes(summary.read_bytes());rule['on_runs']='run';rule['selected_leaves'].append('run/summary_density_split_dt.json');data=O.strict_json(manifest);data['files']['run/summary_density_split_dt.json']=O.descriptor(old/'run/summary_density_split_dt.json');manifest.write_text(json.dumps(data));rule['manifest_sha256']=O.descriptor(manifest)['sha256']
  with patch.object(O,'read_spec',return_value={'on_authority':rule}):
   on,rows=O.on_origin_data();self.assertEqual(len(on['sources']),344);self.assertTrue(rows);q.write_text('# changed');self.rejected(O.on_origin_data)
 def test_07_transitive_import_origin(self):
  old=self.root/'on';old.mkdir();p=old/'gen_ic.py';p.write_text('# source fixture');leaf='gen_ic.py';on=dict(root=old,rule={'helper_source_paths':[leaf]},sources={leaf:O.descriptor(p)['sha256']})
  self.assertIn('gen_ic',O.verify_project_imports(on,{'gen_ic':SimpleNamespace(__file__=str(p))}))
  outside=self.root/'gen_ic.py';outside.write_bytes(p.read_bytes());self.rejected(O.verify_project_imports,on,{'gen_ic':SimpleNamespace(__file__=str(outside))})
  p.write_text('# tamper');self.rejected(O.verify_project_imports,on,{'gen_ic':SimpleNamespace(__file__=str(p))})
 def test_08_old_checker_selection(self):
  rule=O.read_spec()['on_authority'];self.assertEqual(rule['checker_sha256'],'7909bee84f598eaab979cd9031489c59b1b36e317082b7764ff9918056c9e347');self.assertTrue(rule['runtime_checker_compiled_binary_are_distinct_authorities']);self.assertTrue(rule['root'].endswith('density_split_dt_20261214_r2'))
  t=ast.parse((HERE/'density_split_recovery_control.py').read_text());f=next(n for n in t.body if isinstance(n,ast.FunctionDef) and n.name=='packages')
  self.assertFalse(any(isinstance(n,ast.Assign) and any(isinstance(a,ast.Attribute) and a.attr in ('ROOT','HERE','compute_guard','packages') for a in n.targets) for n in ast.walk(f)))
  sp=importlib.util.spec_from_file_location('_off_parser_fixture',HERE/'density_split_native.py');Q=importlib.util.module_from_spec(sp);sp.loader.exec_module(Q)
  text=' SRMHD_COMP_ISOTH reg_stage_stats: reg_on=F calls=0 active_calls=0 invalid_calls=0 max_nu_ratio=0.0\n';c=O.expected_case('rectol_default');self.assertEqual(Q.parse_stats(text,c),dict(reg_on=False,calls=0,active_calls=0,invalid_calls=0,max_nu_ratio=0.))
  for bad in (text.replace('invalid_calls=0','invalid_calls=1'),text.replace('max_nu_ratio=0.0','max_nu_ratio=0.1'),text.replace('calls=0 active','calls=384 active')):self.rejected(Q.parse_stats,bad,c)
 def test_09_ic_exact_eight(self):
  run=self.root/'case';(run/'ic').mkdir(parents=True)
  for f in O.FIELDS+('time',):(run/'ic'/(f+'.dat')).write_bytes(b'x')
  off=dict(rule={'off_runs':'saved','anchor_case':'off_n512'},manifest={'files':{'saved/off_n512/ic/'+f+'.dat':O.descriptor(run/'ic'/(f+'.dat')) for f in O.FIELDS+('time',)}})
  O.verify_off_ic_descriptors(off,run)
  changed=run/'ic/lnD.dat';changed.write_bytes(b'changed');self.rejected(O.verify_off_ic_descriptors,off,run);changed.write_bytes(b'x')
  O.E.ic_leaves(run);(run/'ic/extra').write_text('tamper');self.rejected(O.E.ic_leaves,run)
  O.ensure_reg_absent(run);reg=run/'reg.dat';reg.write_text('');self.rejected(O.ensure_reg_absent,run);reg.unlink();reg.symlink_to(run/'missing');self.rejected(O.ensure_reg_absent,run)

 def test_10_canonical_output(self):
  self.rejected(O.locations,runs=self.root);self.rejected(O.locations,run=self.root/'off_n128');self.rejected(O.locations,context=self.root/O.CONTEXT);self.rejected(O.locations,runs=Path(O.read_spec()['on_authority']['root']))
 def test_11_json_pin_alias(self):
  p=self.root/'j'
  for value in ('{"a":1,"a":2}','{"a":NaN}'):
   p.write_text(value);self.rejected(O.strict_json,p)
  p.write_text('{"a":1}');pin=O.descriptor(p)['sha256'];self.assertEqual(O.pinned(p,pin),{'a':1});p.write_text('{"a":2}');self.rejected(O.pinned,p,pin)
  a=self.root/'alias';a.symlink_to(p);self.rejected(O.descriptor,a)
 def test_12_exclusive_false_record(self):
  p=self.root/'j';O.write_json(p,{'pass_':False});self.rejected(O.write_json,p,{'pass_':True});self.assertFalse(O.strict_json(p)['pass_']);q=self.root/'copy';O.copy_new(p,q);self.assertEqual(O.descriptor(p),O.descriptor(q));self.rejected(O.copy_new,p,q)
 def test_13_real_pure_renderer(self):
  sp=importlib.util.spec_from_file_location('_off_renderer_fixture',HERE/'srmhd_case.py');C=importlib.util.module_from_spec(sp);sp.loader.exec_module(C)
  for name in O.case_names():
   c=O.expected_case(name);nml=O.namelist(c,C);self.assertFalse(nml['reg_parameters']['reg_on']);self.assertFalse(nml['reg_parameters']['reg_selftest']);self.assertTrue(nml['reg_parameters']['reg_stage_stats']);self.assertFalse(nml['force']['driven']);self.assertEqual(nml['force']['nfields'],0);self.assertEqual(nml['numerics_parameters']['density_diffusion_form'],"'split_D'")
   self.assertEqual(nml['numerics_parameters']['rec_tol'],c['rec_tol']);self.assertEqual(nml['numerics_parameters']['rec_maxit'],100)
 def test_14_executed_only_wall_override(self):
  C=SimpleNamespace(render=lambda n:'reg_on = F\nmax_wall_time = 100\nform = split_D\n');p=self.root/'calliope_run.in'
  with patch.object(O,'namelist',return_value={}):
   p.write_text('reg_on = F\nmax_wall_time = 50\nform = split_D\n');O.executed_input(self.root,{},C)
   for value in ('reg_on = T\nmax_wall_time = 50\nform = split_D\n','reg_on = F\nmax_wall_time = -1\nform = split_D\n'):
    p.write_text(value);self.rejected(O.executed_input,self.root,{},C)
 def test_15_attempt_process(self):
  run=self.root/'rectol_default';run.mkdir();c=O.expected_case(run.name);(run/'calliope.in').write_text('source');a=dict(ordinal=1,native_runs=1,resolved_origin_exe=c['exe'],exe_sha256=c['exe_sha256'],nstep=128,input_sha256=O.descriptor(run/'calliope.in')['sha256'],retry=False,independent_zero_origin=True);O.write_json(run/'attempt.json',a);O.write_json(run/'process_exit.json',dict(status=0,timed_out=False,elapsed_s=1.));O.process_metadata(run,c,'exit 0');self.rejected(O.process_metadata,run,c,'exit 1');(run/'attempt.json').write_text(json.dumps(dict(a,retry=True)));self.rejected(O.process_metadata,run,c,'exit 0')

 def test_16_finite_optional_record(self):
  result=dict(pass_=False,notes=[])
  try:result.update(O.E.json_finite_record({'signed':math.inf}),pass_=True)
  except ValueError:result['notes'].append('nonfinite optional detail')
  O.write_json(self.root/'postcheck.json',result);self.assertFalse(O.strict_json(self.root/'postcheck.json')['pass_'])
  # Exercise the actual candidate-check commit order with only synthetic bytes
  # and new-module mocks. No frozen helper/global is patched or science called.
  run=self.root/'rectol_default';(run/'restart').mkdir(parents=True);cj=O.expected_case(run.name)
  for leaf in ('case.json','calliope.out.std','exit_status','conservation.dat','budget.dat','cfl.dat','calliope_run.in','attempt.json','process_exit.json')+tuple('restart/'+f+'.dat' for f in O.FIELDS+('time',)):
   (run/leaf).write_bytes(b'metadata fixture')
  (run/'case.json').write_text(json.dumps(cj));(run/'exit_status').write_text('exit 0');(run/'calliope.out.std').write_text('steps=128\nforcing: nk_stir = 0 modes per field, stir_seed = 314159\n')
  q=SimpleNamespace(C=None,np=None,K=SimpleNamespace(parse_failure=lambda *a,**kw:dict(cause=None)))
  Q=SimpleNamespace(STEPS_RE=re.compile(r'steps=(\d+)'));fakeE=SimpleNamespace(read_ic=lambda *a:(None,None),failure_evidence=lambda *a:{},json_finite_record=O.E.json_finite_record)
  with patch.object(O,'compute_guard'),patch.object(O,'locations'),patch.object(O,'read_context',return_value=({'origin_snapshot':[]},Q,q,None,{})),patch.object(O,'executed_input'),patch.object(O,'process_metadata',return_value={'preserved':True}),patch.object(O,'check_candidate_outputs',return_value={'pass_':True}),patch.object(O,'signed_report',return_value={'mass':1.}),patch.object(O,'reference_origins',return_value=({'mid':{}},[])),patch.object(O,'baseline_replay',return_value=dict(pass_=False,classification='reproducibility_unresolved')),patch.object(O,'E',fakeE):
   rejected=O.check(run,self.root/O.CONTEXT,'a'*64)
  self.assertFalse(rejected['pass_']);self.assertEqual(rejected['classification'],'reproducibility_unresolved');self.assertEqual(rejected['signed_budget'],{'mass':1.});self.assertTrue(rejected['process_metadata']['preserved']);self.assertEqual(len(rejected['observed_sha256']),16);self.assertTrue(rejected['implementation_check']['pass_']);O.write_json(self.root/'replay_false.json',rejected)
 def test_17_failfast_partial_analysis(self):
  seen=[]
  def check(run,*args):seen.append(run.name);return dict(case=run.name,pass_=False,classification='reproducibility_unresolved')
  with patch.object(O,'compute_guard'),patch.object(O,'locations',return_value=self.root),patch.object(O,'read_context',return_value=({'origin_snapshot':[]},None,SimpleNamespace(np=None),{},{})),patch.object(O,'check',side_effect=check):result=O.analyze(self.root,self.root/O.CONTEXT,'a'*64)
  self.assertEqual(seen,['rectol_default']);self.assertFalse(result['pass_']);self.assertTrue(result['RJD_disabled']);self.assertFalse(result['p_computed']);self.assertIsNone(result['stored_contrasts']);self.assertIsNone(result['common_analysis_primitive_contrasts']);self.assertTrue(result['shared_default_nonindependent']);self.assertTrue(result['B_same_quantity']);self.assertEqual(result['cases'][0]['classification'],'reproducibility_unresolved');O.write_json(self.root/O.SUMMARY,result)

 def test_18_on_quoted_without_mutation(self):
  s=O.read_spec()['off_authority'];self.assertFalse(s['old_scheduler_completion_confirmed']);self.assertFalse(s['old_accounting_collected']);self.assertEqual(s['old_job_queries'],0)
  self.assertEqual(s['endpoint_cases'],['off_n256','off_n512']);self.assertEqual(s['anchor_case'],'off_n512');self.assertEqual(s['source_count'],348)
  for c in s['endpoint_cases']:
   for f in O.FIELDS+('time',):self.assertIn(s['off_runs']+'/'+c+'/restart/'+f+'.dat',s['selected_leaves'])
  self.assertFalse(any('/off_n128/restart/' in n for n in s['selected_leaves']))
  rules=[]
  for role,count in (('mid',364),):
   root=self.root/role;(root/'audit').mkdir(parents=True);(root/'run').mkdir()
   names=['source_sha256.json','authorization.json','official_policy.json','approval_receipt.json','commit_receipt.json','origin_binding.json','job_launcher.sh']
   for name in names:O.write_json(root/'audit'/name,{})
   source=root/'audit/source_sha256.json';source.write_text(json.dumps({'source_%03d'%i:'0'*64 for i in range(count)}));sourcepin=O.descriptor(source)['sha256']
   context=root/'run/context.json';O.write_json(context,dict(source_manifest_sha256=sourcepin,checker_sha256='b'*64))
   key={'fine':'self_convergence_off_fine','short':'self_convergence_off_short','mid':'self_convergence_off_mid'}[role]
   summary=root/'run/summary.json';O.write_json(summary,dict(pass_=True,scientific_verdict='not_assessed',production_adoption=False,RJD_disabled=True,forcing=False,context_sha256=O.descriptor(context)['sha256'],**{key:{'fixture':'quoted only'}}))
   for name in ('job_started.json','qsub_ack.json'):O.write_json(root/'audit'/name,{})
   O.write_json(root/'audit/workflow_exit.json',dict(status=0,source_commit='c'*40,source_manifest_sha256=sourcepin,runtime_sources_unchanged=True,original_binary_unchanged=True,origin_selected_leaves_unchanged=True))
   leaves=sorted({'audit/'+n for n in names}|{'audit/workflow_exit.json','audit/job_started.json','audit/qsub_ack.json','run/context.json','run/summary.json'})
   control={n:O.descriptor(root/'audit'/n)['sha256'] for n in names};mf=root/'manifest.json'
   O.write_json(mf,dict(schema='fixture-v1',job_id=42,source_commit='c'*40,source_manifest_sha256=sourcepin,control_files=control,files={n:O.descriptor(root/n) for n in leaves}))
   rules.append(dict(role=role,root=str(root),manifest='manifest.json',manifest_sha256=O.descriptor(mf)['sha256'],schema='fixture-v1',job_id=42,source_commit='c'*40,source_manifest='audit/source_sha256.json',source_manifest_sha256=sourcepin,source_count=count,control_files=control,selected_leaves=leaves,summary='run/summary.json',summary_sha256=O.descriptor(summary)['sha256'],context='run/context.json'))
  with patch.object(O,'read_spec',return_value=dict(scalar_reference_authorities=rules,on_authority={'checker_sha256':'b'*64})):
   references,snapshot=O.reference_origins();self.assertEqual(len(snapshot),13);self.assertEqual(set(references),{'mid'});self.assertEqual(references['mid']['summary']['self_convergence_off_mid'],{'fixture':'quoted only'})
   (self.root/'mid/run/summary.json').write_text('{}');self.rejected(O.reference_origins)

 def test_19_byte_replay_and_no_reg_arithmetic(self):
  run=self.root/'rectol_default';run.mkdir();rule=O.read_spec()['baseline_replay'];files={}
  for leaf in rule['leaves']:
   p=run/leaf;p.parent.mkdir(exist_ok=True);p.write_bytes(b'fixed new bytes');files[rule['prefix']+'/'+leaf]=O.descriptor(p)
  ref=dict(rule={'manifest_sha256':'a'*64},manifest={'files':files});self.assertTrue(O.baseline_replay(run,ref)['pass_'])
  (run/'budget.dat').write_bytes(b'changed');r=O.baseline_replay(run,ref);self.assertFalse(r['pass_']);self.assertEqual(r['changed'],['budget.dat']);self.assertEqual(r['classification'],'reproducibility_unresolved');self.assertFalse(r['old_raw_reread']);self.assertFalse(r['attributive_interpretation_allowed']);self.assertTrue(r['table_headers_included'])
  tree=ast.parse((HERE/'density_split_recovery_control.py').read_text());f=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='signed_report');source=ast.unparse(f)
  self.assertIn('direct_RJD_mass=None',source);self.assertIn('direct_RJD_energy=None',source);self.assertIn('alias = b[:, 9] - b[:, 21]',source)
 def test_20_invalid_source_map_rejected(self):
  p=self.root/'source.json';O.write_json(p,{});self.rejected(O.source_authority,p,O.descriptor(p)['sha256'])
  snapshot=[dict(path=str(p),**O.descriptor(p))];self.assertTrue(O.verify_origin_snapshot(snapshot)['pass_']);p.write_text('changed');self.assertFalse(O.verify_origin_snapshot(snapshot)['pass_'])
  # A re-pinned runtime map cannot authorize a mutation in the four previous
  # fine sources which were outside the older348 baseline.
  spec=copy.deepcopy(O.read_spec());sources={}
  for name in spec['runtime_source_paths']:
   leaf=self.root/name;leaf.parent.mkdir(parents=True,exist_ok=True);leaf.write_text('immutable fixture source');sources[name]=O.descriptor(leaf)['sha256']
  spec['baseline_sources']={n:sources[n] for n in spec['baseline_sources']}
  spec['previous_runtime_sources']={n:sources[n] for n in spec['previous_runtime_sources']}
  p.write_text(json.dumps(sources))
  with patch.object(O,'ROOT',self.root),patch.object(O,'read_spec',return_value=spec):
   self.assertEqual(O.source_authority(p,O.descriptor(p)['sha256']),sources)
   extra_previous=next(n for n in spec['previous_runtime_sources'] if n not in spec['baseline_sources'])
   leaf=self.root/extra_previous;leaf.write_text('changed previous fine source');sources[extra_previous]=O.descriptor(leaf)['sha256'];p.write_text(json.dumps(sources))
   self.rejected(O.source_authority,p,O.descriptor(p)['sha256'])
 def test_21_new_map_candidate_and_common(self):
  made=[]
  def make(cj,g):m=SimpleNamespace(rec_tol=999.,rec_maxit=9);made.append(m);return m
  Q=SimpleNamespace(make_map=make,rec_tol='module unchanged');before=dict(Q.__dict__)
  with patch.object(O,'compute_guard'):
   for name in O.case_names():
    cj=O.expected_case(name);candidate=O.candidate_map(Q,cj,None);common=O.candidate_map(Q,cj,None,common_analysis=True)
    self.assertEqual(candidate.rec_tol,cj['rec_tol']);self.assertEqual(candidate.rec_maxit,100);self.assertEqual(common.rec_tol,1e-14);self.assertEqual(common.rec_maxit,100);self.assertIsNot(candidate,common)
  self.assertEqual(Q.__dict__,before);self.assertEqual(len(made),6)
 def test_22_off_manifest_bad_pin(self):
  root=self.root/'old';root.mkdir();f=root/'manifest.json';O.write_json(f,{'program_terminal_markers_bound':False})
  rule={'root':str(root),'manifest':'manifest.json','manifest_sha256':'0'*64}
  with patch.object(O,'read_spec',return_value={'off_authority':rule}):self.rejected(O.off_origin_data)
 def test_23_cli_refuses_before_origin(self):
  with patch.object(O,'compute_guard',side_effect=ValueError('allocation denied')),patch.object(O,'off_origin_data',side_effect=AssertionError('must not reach origin')):
   self.rejected(O.main,['prepare','--source-manifest',str(self.root/'s'),'--source-sha256','a'*64,'--out-dir',str(O.ROOT/O.read_spec()['output'])])
 def test_24_old_globals_immutable_and_scope(self):
  tree=ast.parse((HERE/'density_split_recovery_control.py').read_text(),feature_version=(3,9))
  self.assertFalse(any(isinstance(n,ast.Assign) and any(isinstance(a,ast.Attribute) and a.attr in ('ROOT','HERE','compute_guard','packages') for a in n.targets) for n in ast.walk(tree)))
  calls={ast.unparse(n.func) for n in ast.walk(tree) if isinstance(n,ast.Call)}
  self.assertFalse(calls&{'subprocess.run','subprocess.Popen','os.system','Q.check_outputs','math.log2','np.log2'});self.assertNotIn('self_convergence', {n.name for n in tree.body if isinstance(n,ast.FunctionDef)})
  s=O.read_spec();self.assertTrue(s['comparison']['no_p_or_self_convergence']);self.assertEqual(s['analysis_recovery'],dict(rec_tol=1e-14,rec_maxit=100))
  f=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='analyze');source=ast.unparse(f)
  self.assertLess(source.index('g.ifft'),source.index('common_analysis=True'));self.assertIn('shared_default_nonindependent=True',source);self.assertIn('B_same_quantity=True',source);self.assertIn('raw_restart_hash_equality',source)
  ref=dict(rule={'manifest_sha256':'a'*64,'summary_sha256':'b'*64},summary={'self_convergence_off_mid':{'primary':{k:{'fields':{'x':dict(coarse_half_L2=2.,half_quarter_L2=1.,p=1.,ratio=2.)}} for k in ('primitive','stored')}}});before=copy.deepcopy(ref);scale=O.old_mid_scale(ref);self.assertEqual(ref,before);self.assertEqual(set(scale['RMS_scale']['stored']['x']),{'coarse_half_L2','half_quarter_L2'});self.assertFalse(scale['old_raw_reanalyzed'])

def main(argv=None):
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--stdlib-only',action='store_true',required=True);p.add_argument('--report',type=Path,required=True);a=p.parse_args(argv)
 files=[HERE/n for n in ('density_split_recovery_control.py','density_split_recovery_control_spec.json','test_density_split_recovery_control.py')];before={str(x):hashlib.sha256(x.read_bytes()).hexdigest() for x in files};r=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(MetadataTests));unchanged=before=={str(x):hashlib.sha256(x.read_bytes()).hexdigest() for x in files};good=r.wasSuccessful() and r.testsRun==24 and not r.skipped and unchanged
 O.write_json(a.report,dict(schema='srmhd-density-split-recovery-control-stdlib-v1',pass_=good,tests=r.testsRun,expected_tests=24,python_version=list(sys.version_info[:3]),skips=len(r.skipped),errors=len(r.errors),failures=len(r.failures),source_unchanged=unchanged,sources_unchanged=unchanged,source_sha256=before,scientific_tests_executed=0,native_solver_runs=0,qsub_calls=0))
 return 0 if good else 1
if __name__=='__main__':raise SystemExit(main())
