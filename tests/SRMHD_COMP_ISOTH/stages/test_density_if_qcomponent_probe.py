#!/usr/bin/env python3
"""Pure metadata/opaque-byte controls; no scientific imports or child execution."""
import argparse
import ast
import copy
from contextlib import ExitStack
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

SCIENTIFIC_IMPORT_ATTEMPTS = []
FORBIDDEN = {'numpy','scipy','matplotlib','h5py','netCDF4','gen_ic','srmhd_rhs3d',
             'srmhd_reg','srmhd_stage3','srmhd_recovery'}


class ScientificTripwire:
    def find_spec(self, fullname, path=None, target=None):
        if fullname.split('.')[0] in FORBIDDEN:
            SCIENTIFIC_IMPORT_ATTEMPTS.append(fullname)
            raise AssertionError('scientific import forbidden in metadata tests')
        return None


_TRIPWIRE = ScientificTripwire()
sys.meta_path.insert(0, _TRIPWIRE)
if any(name.split('.')[0] in FORBIDDEN for name in sys.modules):
    raise AssertionError('metadata interpreter already contains scientific modules')
HERE = Path(__file__).resolve().parent
_sp = importlib.util.spec_from_file_location('_qcomponent_metadata_under_test', HERE/'density_if_qcomponent_probe.py')
D = importlib.util.module_from_spec(_sp)
_sp.loader.exec_module(D)


def digest_bytes(payload):
    return dict(size_bytes=len(payload), sha256=hashlib.sha256(payload).hexdigest(),
                md5=hashlib.md5(payload).hexdigest())


class MetadataTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name).resolve()


    def rejected(self, function, *args, **kwargs):
        with self.assertRaises((ValueError, OSError)):
            function(*args, **kwargs)


    def replay(self, root=None):
        root = self.root/'replay' if root is None else root
        root.mkdir()
        expected = {}
        for name in D.read_spec()['compatibility']['descriptors']:
            p=root/name; p.parent.mkdir(parents=True,exist_ok=True)
            payload=('opaque frozen byte fixture '+name+'\nterminal retained\n').encode()
            p.write_bytes(payload); expected[name]=digest_bytes(payload)
        return root,dict(descriptors=expected,manifest_sha256='1'*64)


    def source_fixture(self):
        spec=copy.deepcopy(D.read_spec());tree=self.root/'source';tree.mkdir()
        sources={}
        for n in set(spec['previous_runtime_sources'])|set(spec['new_exact_paths']):
            path=tree/n;path.parent.mkdir(parents=True,exist_ok=True)
            payload=('metadata-only committed blob fixture '+n).encode()
            path.write_bytes(payload);sources[n]=hashlib.sha256(payload).hexdigest()
        spec['previous_runtime_sources']={n:sources[n] for n in spec['previous_runtime_sources']}
        manifest=self.root/'source_map.json';manifest.write_text(json.dumps(sources))
        return tree,spec,sources,manifest


    def workflow_fixture(self):
        tree=self.root/'workflow';tree.mkdir();audit=tree/'audit';audit.mkdir()
        spec=copy.deepcopy(D.read_spec());out=tree/spec['output'];out.parent.mkdir(parents=True)
        source=audit/'source_sha256.json';source.write_text('{}')
        source_pin=hashlib.sha256(source.read_bytes()).hexdigest()
        auth=dict(approved=True,mode='density_if_qcomponent_probe',max_jobs=1,resource='cpu_4',slots=4,
            hosts=1,h_rt_s=600,workflow_timeout_s=540,points_upper=.002,core_h_upper='2/3',
            build_attempts_max=0,native_solver_runs_max=5,native_advanced_steps_max=128,
            component_rhs_budget_evaluations_max=12,nondefault_advanced_steps_max=0,
            retry=False,resume=False,resource_increase=False,source_commit='a'*40,
            source_manifest_sha256=source_pin)
        approval=audit/'authorization.json';approval.write_text(json.dumps(auth))
        policy=audit/'official_policy.json';policy.write_text(json.dumps(dict(pass_=True,single_actor=True,
            serialized_scheduler=True,source_manifest_sha256=source_pin,checked_unix=1000.,
            **{k:auth[k] for k in ('resource','slots','hosts','h_rt_s','core_h_upper','points_upper')})))
        args=SimpleNamespace(source_manifest=source,source_sha256=source_pin,approval=approval,
            approval_sha256=hashlib.sha256(approval.read_bytes()).hexdigest(),policy=policy,
            policy_sha256=hashlib.sha256(policy.read_bytes()).hexdigest(),commit='a'*40,
            started_monotonic=100.,deadline_monotonic=640.)
        helper=SimpleNamespace(_dipp_inventory=lambda *a:dict(files=0,bytes=0),
                               _dipp_snapshot_ok=lambda *a:dict(pass_=True,changed=[]))
        return tree,out,spec,args,helper


    def test_04_own_compute_guard(self):
        r=Path(D.read_spec()['remote_root'])
        kwargs=dict(environ={'JOB_ID':'123','NSLOTS':'4','NHOSTS':'1'},system='Linux',
                    isolated=1,no_bytecode=True,root=r,cwd=r)
        D.compute_guard(**kwargs)
        for k,v in [('system','Darwin'),('isolated',0),('no_bytecode',False),('root',self.root),('cwd',self.root)]:
            bad=dict(kwargs); bad[k]=v; self.rejected(D.compute_guard,**bad)
        for k,v in [('JOB_ID','0'),('NSLOTS','8'),('NHOSTS','2')]:
            bad=copy.deepcopy(kwargs);bad['environ'][k]=v;self.rejected(D.compute_guard,**bad)


    def test_06_strict_json_nonfinite_duplicate(self):
        p=self.root/'j'
        for raw in ('{"a":1,"a":2}','{"x":NaN}','{"x":Infinity}','{"x":1e999}','[]'):
            p.write_text(raw); self.rejected(D.strict_json,p)
        p.write_text('{"pass_":false}');self.assertEqual(D.strict_json(p),{'pass_':False})


    def test_07_exclusive_failure_and_finite_output(self):
        p=self.root/'out';D.write_json(p,{'pass_':False})
        self.rejected(D.write_json,p,{'pass_':True})
        self.assertEqual(D.strict_json(p),{'pass_':False})
        self.rejected(D.write_json,self.root/'bad',{'value':math.inf})


    def test_08_descriptor_alias_and_missing(self):
        p=self.root/'raw';p.write_bytes(b'opaque bytes')
        self.assertEqual(D.descriptor(p),digest_bytes(b'opaque bytes'))
        alias=self.root/'alias';alias.symlink_to(p);self.rejected(D.descriptor,alias)
        dangling=self.root/'dangling';dangling.symlink_to(self.root/'missing');self.rejected(D.descriptor,dangling)
        self.rejected(D.descriptor,self.root/'missing')


    def test_10_exact_eleven_descriptor_success(self):
        run,rule=self.replay();before=copy.deepcopy(rule);result=D.compare_descriptors(run,rule)
        self.assertTrue(result['pass_']);self.assertEqual(rule,before)
        self.assertEqual(set(result['observed']),set(rule['descriptors']))


    def test_11_equal_size_change_is_not_success(self):
        run,rule=self.replay();p=run/'restart/lnD.dat';old=p.read_bytes();p.write_bytes(b'X'+old[1:])
        result=D.compare_descriptors(run,rule)
        self.assertFalse(result['pass_'])
        self.assertEqual(result['observed']['restart/lnD.dat']['size_bytes'],rule['descriptors']['restart/lnD.dat']['size_bytes'])
        self.assertNotEqual(result['observed']['restart/lnD.dat']['sha256'],rule['descriptors']['restart/lnD.dat']['sha256'])


    def test_12_header_and_terminal_rows_not_excluded(self):
        run,rule=self.replay();p=run/'conservation.dat';original=p.read_bytes()
        for replacement in (b'changed header\n'+original,original.replace(b'terminal retained',b'terminal changed!')):
            p.write_bytes(replacement);self.assertFalse(D.compare_descriptors(run,rule)['pass_'])


    def test_13_temporary_runtime_authority_exact_count(self):
        tree,spec,sources,manifest=self.source_fixture()
        with patch.object(D,'ROOT',tree),patch.object(D,'read_spec',return_value=spec):
            self.assertEqual(D.source_authority(manifest,hashlib.sha256(manifest.read_bytes()).hexdigest()),sources)
            fewer=dict(sources);fewer.pop(next(iter(fewer)));manifest.write_text(json.dumps(fewer))
            self.rejected(D.source_authority,manifest,hashlib.sha256(manifest.read_bytes()).hexdigest())


    def test_14_unsafe_and_dot_source_paths(self):
        tree,spec,sources,manifest=self.source_fixture();new=spec['new_exact_paths'][0]
        for bad in ('.','../outside','/absolute','a//b','a/../b','a\\b'):
            altered=copy.deepcopy(spec);altered['new_exact_paths']=[bad if n==new else n for n in altered['new_exact_paths']]
            replaced=dict(sources);replaced[bad]=replaced.pop(new);manifest.write_text(json.dumps(replaced))
            with patch.object(D,'ROOT',tree),patch.object(D,'read_spec',return_value=altered):
                self.rejected(D.source_authority,manifest,hashlib.sha256(manifest.read_bytes()).hexdigest())


    def test_15_repin_cannot_authorize_old_source_mutation(self):
        tree,spec,sources,manifest=self.source_fixture();old=next(iter(spec['previous_runtime_sources']))
        (tree/old).write_bytes(b'changed prior committed blob')
        sources[old]=hashlib.sha256((tree/old).read_bytes()).hexdigest();manifest.write_text(json.dumps(sources))
        with patch.object(D,'ROOT',tree),patch.object(D,'read_spec',return_value=spec):
            self.rejected(D.source_authority,manifest,hashlib.sha256(manifest.read_bytes()).hexdigest())


    def test_01_fixed_buildless_five_program_matrix(self):
        s=D.read_spec();res=s['selected_design']['resource']
        self.assertEqual(D.case_names(),['compatibility','uniform','real_nyquist','raw_projection','mature'])
        self.assertEqual([s['runtime_source_count'],s['previous_runtime_source_count'],len(s['previous_runtime_sources'])],[392,388,388])
        self.assertEqual([res[k] for k in ('build_attempts','compiler_queries','source_transformations','native_programs','native_advanced_steps','component_rhs_budget_evaluations','nondefault_advanced_steps')],[0,0,0,5,128,12,0])
        self.assertEqual([f['name'] for f in s['selected_design']['fixtures']],D.case_names()[1:])
        self.assertFalse(s['production_adoption']);self.assertEqual(s['scientific_verdict'],'not_assessed')

    def test_02_Q_authority_and_historical_scope_are_distinct(self):
        s=D.read_spec();q=s['q_authority']
        self.assertEqual(len(q['source_map']),332);self.assertEqual(len(q['selected_records']),10)
        self.assertEqual(q['binary_descriptor']['sha256'],'6d4ff48d44e5a9e816e9779ae2d9397611a17ee21e65f3f087a7bd03eb0bc2f6')
        self.assertTrue(q['historical_default_only'])
        self.assertEqual(q['historical_restored_if_calls'],7)
        self.assertEqual(q['historical_source_transformations'],2)
        self.assertEqual(len(s['compatibility']['descriptors']),11)
        self.assertEqual(set(s['fixture_authorities']),set(D.case_names()[1:]))

    def test_03_build_authorization_cannot_be_enabled(self):
        tree,out,spec,args,H=self.workflow_fixture();auth=D.strict_json(args.approval)
        auth['build_attempts_max']=1;args.approval.write_text(json.dumps(auth));args.approval_sha256=hashlib.sha256(args.approval.read_bytes()).hexdigest()
        with patch.object(D,'ROOT',tree),patch.object(D,'read_spec',return_value=spec),patch.object(D,'compute_guard',return_value=tree),patch.object(D,'source_authority',return_value={}),patch.object(D,'time',SimpleNamespace(monotonic=lambda:100.,time=lambda:1000.)),patch.object(D,'load_helper',side_effect=AssertionError('bad authorization must precede import')):
            self.rejected(D.workflow,args)
        self.assertFalse(out.exists());self.assertFalse((tree/'audit/job_started.json').exists())

    def test_05_guard_and_pin_before_single_helper_import(self):
        with patch.object(D,'compute_guard',side_effect=ValueError('allocation refused')):self.rejected(D.load_helper)
        p=self.root/'H.py';p.write_text('marker=1\n');s={'helper':{'path':p.name,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}}
        with patch.object(D,'ROOT',self.root),patch.object(D,'read_spec',return_value=s),patch.object(D,'compute_guard'):
            self.assertEqual(D.load_helper().marker,1)
            p.write_text('raise AssertionError("changed helper must not load")\n');self.rejected(D.load_helper)
        self.assertEqual(SCIENTIFIC_IMPORT_ATTEMPTS,[])

    def real_H(self):
        s=D.read_spec();p=HERE.parents[2]/s['helper']['path']
        self.assertEqual(hashlib.sha256(p.read_bytes()).hexdigest(),s['helper']['sha256'])
        loader=importlib.util.spec_from_file_location('_qcomponent_metadata_H',p);H=importlib.util.module_from_spec(loader);loader.loader.exec_module(H);return H

    def test_09_actual_helper_opaque_input_modes_and_globals(self):
        s=D.read_spec();H=self.real_H();before={k:id(v) for k,v in H.__dict__.items()}
        donor=self.root/'donor';(donor/'case/ic').mkdir(parents=True)
        (donor/'case/calliope.in').write_bytes(b'original physical/maxwall bytes\n');(donor/'case/case.json').write_text('{}')
        for n in s['fields']:(donor/'case/ic'/n).write_bytes(b'opaque '+n.encode())
        rule=dict(case_prefix='case',calliope_in=digest_bytes((donor/'case/calliope.in').read_bytes()),case_json=digest_bytes((donor/'case/case.json').read_bytes()),ic_descriptors={n:digest_bytes((donor/'case/ic'/n).read_bytes()) for n in s['fields']})
        out=self.root/'out';out.mkdir()
        for i,name in enumerate(D.case_names()):
            run=H._dipp_prepare_run(out,name,(donor,rule),None if i==0 else i,s)
            self.assertEqual((run/'calliope_run.in').read_bytes(),(donor/'case/calliope.in').read_bytes())
            for n in s['fields']:self.assertEqual((run/'ic'/n).read_bytes(),(run/'restart'/n).read_bytes())
        self.assertEqual({k:id(v) for k,v in H.__dict__.items()},before)

    def test_16_buildless_reservation_edges(self):
        res=D.read_spec()['selected_design']['resource']
        self.assertEqual([res[k] for k in ('h_rt_s','workflow_s','compat_cap_s','probe_cap_s','final_tail_s')],[600,540,60,30,200])
        self.assertEqual(res['compat_admission_s'],380);self.assertEqual(res['probe_admissions_s'],[320,290,260,230]);self.assertEqual(res['probe_reserves_s'],[290,260,230,200])
        with patch.object(D,'time',SimpleNamespace(monotonic=lambda:100.)):
            for threshold in (380,320,290,260,230):self.rejected(D.admission,100.+threshold,threshold);D.admission(101.+threshold,threshold)

    def Q_fixture(self):
        """Actual Q source/ELF/10JSON, private path transplant; real IC is never read."""
        s=copy.deepcopy(D.read_spec());a=s['q_authority'];H=self.real_H()
        canonical=HERE.parents[2]/'tests/SRMHD_COMP_ISOTH/runs/density_if_callsite_probe_20261215_archive'
        raw=(canonical/a['manifest']).read_bytes();self.assertEqual(hashlib.sha256(raw).hexdigest(),a['manifest_sha256']);mf=json.loads(raw)
        q=self.root/'Q';q.mkdir();original_records={}
        leaves=set(a['selected_records'])|{a['binary']}|{a['source_prefix']+'/'+n for n in a['source_map']}
        for name in leaves:
            data=(canonical/name).read_bytes();self.assertEqual(digest_bytes(data),D.normalized(mf['files'][name]))
            if name in a['selected_records']:self.assertEqual(digest_bytes(data),D.normalized(a['selected_records'][name]));original_records[name]=json.loads(data)
            target=q/name;target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(data)
        self.assertEqual(len(original_records),10)
        self.assertEqual({n:hashlib.sha256((q/a['source_prefix']/n).read_bytes()).hexdigest() for n in a['source_map']},a['source_map'])
        # Only this private buildreceipt path must follow the transplanted ELF.
        build=original_records[a['build_receipt']];build=copy.deepcopy(build);build['binary']['path']=str(q/a['binary'])
        path=q/a['build_receipt'];path.write_text(json.dumps(build));desc=digest_bytes(path.read_bytes());a['selected_records'][a['build_receipt']]=desc;mf['files'][a['build_receipt']]=desc
        (q/a['binary']).chmod(0o700);a['root']=str(q)
        def repin_manifest():
            path=q/a['manifest'];path.parent.mkdir(parents=True,exist_ok=True);path.write_text(json.dumps(mf));a['manifest_sha256']=hashlib.sha256(path.read_bytes()).hexdigest()
        repin_manifest()
        # Installed dependency availability is not measured locally; four local
        # opaque dependency fixtures exercise the same path/hash/type checks.
        s['dependencies']={}
        for k in range(4):
            dep=self.root/('dependency%d'%k);dep.write_bytes(('opaqueABI%d'%k).encode());s['dependencies'][str(k)]=dict(reported_path=str(dep),resolved_path=str(dep),**digest_bytes(dep.read_bytes()))
        provider_mfs={}
        for name,rule in dict(compatibility=s['compatibility'],**s['fixture_authorities']).items():
            files={rule['case_prefix']+'/calliope.in':rule['calliope_in'],rule['case_prefix']+'/case.json':rule['case_json']}
            files.update({rule['case_prefix']+'/ic/'+n:d for n,d in rule['ic_descriptors'].items()})
            if name=='compatibility':files.update({rule['case_prefix']+'/'+n:d for n,d in rule['descriptors'].items()})
            provider_mfs[id(rule)]=dict(files=files,**rule['identity'])
        def origin(rule,snapshot):
            if rule is a:return H._dipp_origin(rule,snapshot)
            return Path(rule['root']),provider_mfs[id(rule)]
        def leaf(origin,mf_in,name,snapshot,expected=None):
            if origin==q:return H._dipp_bound_leaf(origin,mf_in,name,snapshot,expected)
            observed=D.normalized(mf_in['files'][name])
            if expected is not None:self.assertEqual(observed,D.normalized(expected))
            # Descriptor-only provider fixture: no real scientific IC/file reads.
            return origin/name
        proxy=SimpleNamespace(**H.__dict__);proxy._dipp_origin=origin;proxy._dipp_bound_leaf=leaf
        def change_record(name,data):
            path=q/name;path.write_text(json.dumps(data));desc=digest_bytes(path.read_bytes());a['selected_records'][name]=desc;mf['files'][name]=desc;repin_manifest()
        return s,proxy,q,mf,change_record,repin_manifest

    def test_17_actual_Q_metadata_source332_and_binary_authenticated(self):
        s,H,q,mf,change,repin=self.Q_fixture();binary,desc,providers,snapshot=D.authenticate_Q(s,H)
        self.assertEqual(binary,q/s['q_authority']['binary']);self.assertEqual(desc,s['q_authority']['binary_descriptor'])
        self.assertEqual(set(providers),set(D.case_names()));self.assertGreaterEqual(len(snapshot),343)
        self.assertEqual(SCIENTIFIC_IMPORT_ATTEMPTS,[])

    def test_18_wrong_binary_or_permission_rejected(self):
        s,H,q,mf,change,repin=self.Q_fixture();exe=q/s['q_authority']['binary'];raw=exe.read_bytes();exe.write_bytes(b'X'+raw[1:])
        self.rejected(D.authenticate_Q,s,H);exe.write_bytes(raw);exe.chmod(0o600);self.rejected(D.authenticate_Q,s,H)

    def test_19_historical_default_only_scope_cannot_be_relaxed(self):
        s,H,q,mf,change,repin=self.Q_fixture();name=s['q_authority']['build_receipt'];data=D.strict_json(q/name);data['default_only']=False;change(name,data)
        self.rejected(D.authenticate_Q,s,H)

    def test_20_changed_Q_map_rejected_after_fixture_repin(self):
        s,H,q,mf,change,repin=self.Q_fixture();name='audit/copied_source_after.json';data=D.strict_json(q/name);data['src/calliope.F90']='0'*64;change(name,data)
        self.rejected(D.authenticate_Q,s,H)

    def test_21_actual_Q_source_change_rejected_after_MF_repin(self):
        s,H,q,mf,change,repin=self.Q_fixture();name=s['q_authority']['source_prefix']+'/src/calliope.F90';path=q/name;path.write_bytes(path.read_bytes()+b'! unauthorized\n');mf['files'][name]=digest_bytes(path.read_bytes());repin()
        self.rejected(D.authenticate_Q,s,H)

    def mocked_workflow(self,scenario):
        tree,out,spec,args,H=self.workflow_fixture();binary=tree/'readonly_Q';binary.write_bytes(b'opaqueQ');desc=D.descriptor(binary)
        marker=self.root/'origin';marker.write_bytes(b'opaque');snapshot={str(marker):digest_bytes(marker.read_bytes())}
        clock=SimpleNamespace(now=100.,monotonic=lambda:clock.now,time=lambda:1000.)
        calls=[];inventory_calls=[]
        def inventory(*args):
            inventory_calls.append(1)
            if scenario=='inventory' and len(inventory_calls)>1:raise ValueError('synthetic final inventory failure')
            return dict(files=0,bytes=0)
        H._dipp_inventory=inventory
        def compatibility(helper,s,state,root,output,exe,exe_desc,deadline):
            calls.append('compatibility');state['native_attempts'].append(dict(name='compatibility',mode=None,advanced_steps_max=128))
            post=dict(case='compatibility',pass_=scenario!='defaultfalse',program_complete=True,primary={'pass_':scenario!='defaultfalse'})
            state['postchecks']['compatibility']=post;return post
        def component(helper,s,state,root,output,exe,exe_desc,deadline,enum,fixture):
            name=fixture['name'];calls.append(name);state['native_attempts'].append(dict(name=name,mode=enum,advanced_steps_max=0))
            if scenario=='partial' and enum==2:
                state['postchecks'][name]=dict(pass_=False,component_evaluations_established=None,component_evaluations_max=3)
                raise ValueError('synthetic partial component failure')
            state['postchecks'][name]=dict(pass_=True,component_evaluations_established=3,component_evaluations_max=3);state['completed_fixtures'].append(name)
            if scenario=='deadline' and enum==4:clock.now=639.
        with ExitStack() as stack:
            for name,value in [('ROOT',tree),('time',clock),('shutil',SimpleNamespace(disk_usage=lambda *a:SimpleNamespace(free=2**31)))]:stack.enter_context(patch.object(D,name,value))
            stack.enter_context(patch.dict(D.os.environ,{'JOB_ID':'123','NSLOTS':'4','NHOSTS':'1'},clear=True))
            stack.enter_context(patch.object(D,'read_spec',return_value=spec));stack.enter_context(patch.object(D,'compute_guard',return_value=tree));stack.enter_context(patch.object(D,'source_authority',return_value={}))
            stack.enter_context(patch.object(D,'load_helper',return_value=H));stack.enter_context(patch.object(D,'authenticate_Q',return_value=(binary,desc,{},snapshot)))
            stack.enter_context(patch.object(D,'compatibility_run',side_effect=compatibility));stack.enter_context(patch.object(D,'component_run',side_effect=component))
            result=D.workflow(args)
        self.assertEqual(result['build_attempts'],0);self.assertEqual(result['source_transformations'],0);self.assertEqual(result['compiler_queries'],0)
        self.assertFalse(D.strict_json(out/D.SUMMARY)['production_adoption'])
        return result,calls

    def test_22_default_false_stops_all_components_build0(self):
        result,calls=self.mocked_workflow('defaultfalse');self.assertEqual(calls,['compatibility']);self.assertEqual(result['status'],1)
        self.assertEqual(result['component_evaluations_established'],0);self.assertEqual(result['unattempted_cases'],D.case_names()[1:])

    def test_23_partial_component_max_vs_established_preserved(self):
        result,calls=self.mocked_workflow('partial');self.assertEqual(calls,D.case_names()[:3]);self.assertEqual(result['status'],1)
        self.assertEqual(result['component_probes_completed'],1);self.assertEqual(result['component_evaluations_established'],3);self.assertEqual(result['component_evaluations_max'],6)
        self.assertEqual(result['unvalidated_component_evaluations'],'NOT_ESTABLISHED')

    def test_24_final_inventory_and_deadline_cannot_publish_success(self):
        for scenario in ('inventory','deadline'):
            with self.subTest(scenario=scenario):
                child=MetadataTests();child.setUp()
                try:result,calls=child.mocked_workflow(scenario)
                finally:child.doCleanups()
                self.assertEqual(calls,D.case_names());self.assertEqual(result['status'],1);self.assertFalse(result['pass_'])
                self.assertEqual(result['outcome'],'integrity_or_deadline_failure');self.assertEqual(result['error']['type'],'PostconditionFailure')

    def test_25_fresh_output_rejects_before_helper(self):
        tree,out,spec,args,H=self.workflow_fixture();out.mkdir();(out/'preserve').write_bytes(b'old')
        with patch.object(D,'read_spec',return_value=spec),patch.object(D,'compute_guard',return_value=tree),patch.object(D,'time',SimpleNamespace(monotonic=lambda:100.)),patch.object(D,'source_authority',side_effect=AssertionError('must not authenticate')),patch.object(D,'load_helper',side_effect=AssertionError('must not import')):
            self.rejected(D.workflow,args)
        self.assertEqual((out/'preserve').read_bytes(),b'old')

    def test_26_no_build_transform_query_or_helper_global_override(self):
        t=ast.parse((HERE/'density_if_qcomponent_probe.py').read_text(),feature_version=(3,9));calls={ast.unparse(n.func) for n in ast.walk(t) if isinstance(n,ast.Call)}
        self.assertFalse(calls & {'H.workflow','H._dipp_guard','H._dipp_sources','H._dipp_authenticate','H.transform_sources','subprocess.run','subprocess.Popen','os.system'})
        self.assertFalse(any(isinstance(n,ast.FunctionDef) and n.name=='_build' for n in t.body))
        for n in ast.walk(t):
            if isinstance(n,(ast.Assign,ast.AnnAssign,ast.AugAssign)):
                targets=n.targets if isinstance(n,ast.Assign) else [n.target]
                self.assertFalse(any(isinstance(x,ast.Attribute) and isinstance(x.value,ast.Name) and x.value.id=='H' for target in targets for x in ast.walk(target)))
        self.assertEqual(SCIENTIFIC_IMPORT_ATTEMPTS,[])

    def test_27_actual_component_control_with_stubbed_parser_only(self):
        spec=D.read_spec();real=self.real_H()
        for passing in (True,False):
            root=self.root/str(passing);root.mkdir();out=root/spec['output'];out.mkdir(parents=True)
            donor=root/'donor';(donor/'case/ic').mkdir(parents=True)
            (donor/'case/calliope.in').write_bytes(b'opaque nml');(donor/'case/case.json').write_text(json.dumps(dict(N=16,reg_on=False,forcing=False,density_diffusion_form='split_D',nstep=1)))
            for name in spec['fields']:(donor/'case/ic'/name).write_bytes(b'opaque '+name.encode())
            rule=dict(case_prefix='case',calliope_in=digest_bytes((donor/'case/calliope.in').read_bytes()),case_json=digest_bytes((donor/'case/case.json').read_bytes()),ic_descriptors={name:digest_bytes((donor/'case/ic'/name).read_bytes()) for name in spec['fields']})
            s=copy.deepcopy(spec);s['fixture_authorities']['uniform']=rule
            binary=root/'fake_Q';binary.write_bytes(b'not executable simulation code');binary.chmod(0o700)
            state=dict(providers={'uniform':(donor,rule)},native_attempts=[],postchecks={},completed_fixtures=[])
            helper=SimpleNamespace(**real.__dict__)
            def fake_run(argv,cwd,log,*rest):
                log.write_bytes(b'metadata fake process');(cwd/'partition_probe.txt').write_bytes(b'opaque parser fixture');return dict(status=0,timed_out=False,elapsed_s=0)
            parser_calls=[]
            def fake_parser(*args):parser_calls.append(1);return dict(pass_=passing,alpha_evaluations=3,accepted_steps=0)
            helper._dipp_run=fake_run;helper._dipp_parse_probe=fake_parser
            with patch.object(D,'time',SimpleNamespace(monotonic=lambda:100.)):
                if passing:post=D.component_run(helper,s,state,root,out,binary,D.descriptor(binary),1000.,1,s['selected_design']['fixtures'][0]);self.assertTrue(post['pass_'])
                else:self.rejected(D.component_run,helper,s,state,root,out,binary,D.descriptor(binary),1000.,1,s['selected_design']['fixtures'][0])
            self.assertEqual(parser_calls,[1]);self.assertEqual(len(state['native_attempts']),1)
            saved=D.strict_json(out/'uniform'/D.POSTCHECK);self.assertEqual(saved['pass_'],passing)
            self.assertEqual(saved['component_evaluations_established'],3 if passing else None)
            self.assertEqual(state['completed_fixtures'],['uniform'] if passing else [])


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--stdlib-only',action='store_true',required=True)
    p.add_argument('--report',type=Path,required=True)
    args=p.parse_args(argv)
    files=[HERE/n for n in ('density_if_qcomponent_probe.py','density_if_qcomponent_probe_spec.json',
                           'test_density_if_qcomponent_probe.py','job-density-if-qcomponent-probe.sh')]
    before={str(q):hashlib.sha256(q.read_bytes()).hexdigest() for q in files}
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(MetadataTests)
    expected=suite.countTestCases()
    result=unittest.TextTestRunner(verbosity=2).run(suite)
    after={str(q):hashlib.sha256(q.read_bytes()).hexdigest() for q in files}
    success=result.wasSuccessful() and result.testsRun==expected==27 and not result.skipped and before==after and not SCIENTIFIC_IMPORT_ATTEMPTS
    D.write_json(args.report,dict(schema='srmhd-density-if-qcomponent-probe-metadata-v1',pass_=success,
        tests=result.testsRun,expected_tests=expected,errors=len(result.errors),
        failures=len(result.failures),skips=len(result.skipped),source_unchanged=before==after,
        source_sha256=before,scientific_import_attempts=len(SCIENTIFIC_IMPORT_ATTEMPTS),
        scientific_tests_executed=0,science=0,native_solver_runs=0,qsub_calls=0,
        python_version=list(sys.version_info[:3])))
    return 0 if success else 1


if __name__=='__main__':raise SystemExit(main())
