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
             'srmhd_reg','srmhd_stage3','srmhd_recovery','srmhd_ref',
             'density_split_native','gen_driven_perf','check_driven_perf','srmhd_case'}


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
_sp = importlib.util.spec_from_file_location('_step_metadata_under_test', HERE/'density_if_step_probe.py')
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
        auth=dict(approved=True,mode='density_if_step_probe',max_jobs=1,resource='cpu_4',slots=4,
            hosts=1,h_rt_s=600,workflow_timeout_s=540,points_upper=.002,core_h_upper='2/3',
            build_attempts_max=1,native_solver_runs_max=9,native_advanced_steps_max=132,
            component_rhs_budget_evaluations_max=12,nondefault_advanced_steps_max=2,
            hard_file_count=1280,hard_payload_bytes=536870912,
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


    def test_01_fixed_one_step_nine_program_matrix(self):
        s=D.read_spec();res=s['selected_design']['resource']
        self.assertEqual(D.case_names(),['compatibility','uniform','real_nyquist','raw_projection','mature','saved_Q_n1','entry_a1_n1','entry_ahalf_n1','entry_a0_n1'])
        self.assertEqual([s['runtime_source_count'],s['previous_runtime_source_count'],len(s['previous_runtime_sources'])],[396,392,392])
        self.assertEqual([res[k] for k in ('build_attempts','native_programs_max','accepted_steps_max','component_evaluations_max','nondefault_steps_max')],[1,9,132,12,2])
        self.assertEqual([res[k] for k in ('h_rt_s','workflow_s','hard_file_count','hard_payload_bytes')],[600,540,1280,536870912])
        self.assertFalse(s['production_adoption']);self.assertEqual(s['scientific_verdict'],'not_assessed')

    def test_02_Q_authority_and_historical_scope_are_distinct(self):
        s=D.read_spec();q=s['q_authority']
        self.assertEqual(len(q['source_map']),332);self.assertEqual(len(q['selected_records']),10)
        self.assertEqual(q['binary_descriptor']['sha256'],'6d4ff48d44e5a9e816e9779ae2d9397611a17ee21e65f3f087a7bd03eb0bc2f6')
        self.assertTrue(q['historical_default_only'])
        self.assertEqual(q['historical_restored_if_calls'],7)
        self.assertEqual(q['historical_source_transformations'],2)
        self.assertEqual(len(s['compatibility']['descriptors']),11)
        self.assertEqual(set(s['fixture_authorities']),set(D.case_names()[1:5]))

    def test_03_build_authorization_cannot_be_changed(self):
        tree,out,spec,args,H=self.workflow_fixture();auth=D.strict_json(args.approval)
        auth['build_attempts_max']=0;args.approval.write_text(json.dumps(auth));args.approval_sha256=hashlib.sha256(args.approval.read_bytes()).hexdigest()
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
        loader=importlib.util.spec_from_file_location('_step_metadata_H',p);H=importlib.util.module_from_spec(loader);loader.loader.exec_module(H);return H

    def test_09_actual_helper_opaque_input_modes_and_globals(self):
        s=D.read_spec();H=self.real_H();before={k:id(v) for k,v in H.__dict__.items()}
        donor=self.root/'donor';(donor/'case/ic').mkdir(parents=True)
        (donor/'case/calliope.in').write_bytes(b'original physical/maxwall bytes\n');(donor/'case/case.json').write_text('{}')
        for n in s['fields']:(donor/'case/ic'/n).write_bytes(b'opaque '+n.encode())
        rule=dict(case_prefix='case',calliope_in=digest_bytes((donor/'case/calliope.in').read_bytes()),case_json=digest_bytes((donor/'case/case.json').read_bytes()),ic_descriptors={n:digest_bytes((donor/'case/ic'/n).read_bytes()) for n in s['fields']})
        out=self.root/'out';out.mkdir()
        for i,name in enumerate(D.case_names()[:5]):
            run=H._dipp_prepare_run(out,name,(donor,rule),None if i==0 else i,dict(s,selected_design=s['component_design']))
            self.assertEqual((run/'calliope_run.in').read_bytes(),(donor/'case/calliope.in').read_bytes())
            for n in s['fields']:self.assertEqual((run/'ic'/n).read_bytes(),(run/'restart'/n).read_bytes())
        self.assertEqual({k:id(v) for k,v in H.__dict__.items()},before)

    def test_16_all_phases_share_fixed_reservation_edges(self):
        res=D.read_spec()['selected_design']['resource']
        self.assertEqual([res[k] for k in ('build_cap_s','default_cap_s','component_cap_s','step_cap_s','analysis_per_step_cap_s','final_tail_s')],[90,60,15,15,30,80])
        self.assertEqual(res['build_admission_s'],470);self.assertEqual(res['default_admission_s'],380)
        self.assertEqual(res['component_admissions_s'],[320,305,290,275])
        self.assertEqual(res['step_admissions_s'],[260,215,170,125])
        self.assertEqual(res['step_reserves_s'],[245,200,155,110])
        self.assertEqual(res['analysis_reserves_s'],[215,170,125,80])
        self.assertEqual(90+60+4*15+4*(15+30)+80,470)
        with patch.object(D,'time',SimpleNamespace(monotonic=lambda:100.)):
            for threshold in (470,380,320,305,290,275,260,215,170,125):
                self.rejected(D.admission,100.+threshold,threshold);D.admission(101.+threshold,threshold)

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
        self.assertEqual(set(providers),set(D.case_names()[:5]));self.assertGreaterEqual(len(snapshot),343)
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
        def build(helper,s,state,root,audit,deadline):
            calls.append('build');exe=root/'candidate';exe.write_bytes(b'opaque new binary');exe.chmod(0o700)
            state.update(build_attempts=1,new_binary=exe,new_binary_descriptor=D.descriptor(exe),source_transformations=1,if_coefficient_argument_sites=7)
            return exe
        def compatibility(helper,s,state,root,output,exe,exe_desc,deadline):
            calls.append('compatibility');state['native_attempts'].append(dict(name='compatibility',mode=None,advanced_steps_max=128))
            post=dict(case='compatibility',pass_=scenario!='defaultfalse',normal_native_steps=128,program_complete=True,primary={'pass_':scenario!='defaultfalse'})
            state['postchecks']['compatibility']=post;return post
        def component(helper,s,state,root,output,exe,exe_desc,deadline,enum,fixture):
            name=fixture['name'];calls.append(name);state['native_attempts'].append(dict(name=name,mode=enum,advanced_steps_max=0))
            if scenario=='partial' and enum==2:
                state['postchecks'][name]=dict(pass_=False,component_evaluations_established=None,component_evaluations_max=3)
                raise ValueError('synthetic partial component failure')
            state['postchecks'][name]=dict(pass_=True,component_evaluations_established=3,component_evaluations_max=3);state['completed_fixtures'].append(name)
            return state['postchecks'][name]
        def step(helper,s,state,root,output,exe,exe_desc,deadline,index):
            name=D.case_names()[5+index];calls.extend([name,'checker:'+name])
            state['native_attempts'].append(dict(name=name,mode=None if index==0 else index,advanced_steps_max=1))
            passing=scenario!='stepfalse'+str(index)
            checked=dict(pass_=passing,checker_result=dict(pass_=passing,notes=['original mock physical result retained']))
            state['step_checks'][name]=checked
            post=dict(pass_=passing,program_complete=True,accepted_steps_established=1,step_check=checked)
            if index==1:
                post['primary']={'pass_':scenario!='a1false'}
                if scenario=='a1false':post['pass_']=False
            state['postchecks'][name]=post
            if scenario=='deadline' and index==3:clock.now=639.
            return post
        with ExitStack() as stack:
            for name,value in [('ROOT',tree),('time',clock),('shutil',SimpleNamespace(disk_usage=lambda *a:SimpleNamespace(free=2**31)))]:stack.enter_context(patch.object(D,name,value))
            stack.enter_context(patch.dict(D.os.environ,{'JOB_ID':'123','NSLOTS':'4','NHOSTS':'1'},clear=True))
            stack.enter_context(patch.object(D,'read_spec',return_value=spec));stack.enter_context(patch.object(D,'compute_guard',return_value=tree));stack.enter_context(patch.object(D,'source_authority',return_value={}))
            stack.enter_context(patch.object(D,'load_helper',return_value=H));stack.enter_context(patch.object(D,'authenticate_Q',return_value=(binary,desc,{},snapshot)))
            stack.enter_context(patch.object(D,'authenticate_step'));stack.enter_context(patch.object(D,'_build',side_effect=build))
            stack.enter_context(patch.object(D,'compatibility_run',side_effect=compatibility));stack.enter_context(patch.object(D,'component_run',side_effect=component));stack.enter_context(patch.object(D,'step_run',side_effect=step))
            result=D.workflow(args)
        self.assertEqual(result['build_attempts'],1)
        self.assertFalse(D.strict_json(out/D.SUMMARY)['production_adoption'])
        return result,calls

    def test_22_default_false_stops_all_components_and_steps(self):
        result,calls=self.mocked_workflow('defaultfalse');self.assertEqual(calls,['build','compatibility']);self.assertEqual(result['status'],1)
        self.assertEqual(result['component_evaluations_established'],0);self.assertEqual(result['unattempted_cases'],D.case_names()[1:])

    def test_23_partial_component_max_vs_established_preserved(self):
        result,calls=self.mocked_workflow('partial');self.assertEqual(calls,['build']+D.case_names()[:3]);self.assertEqual(result['status'],1)
        self.assertEqual(result['component_probes_completed'],1);self.assertEqual(result['component_evaluations_established'],3);self.assertEqual(result['component_evaluations_max'],6)
        self.assertEqual(result['unvalidated_component_evaluations'],'NOT_ESTABLISHED')

    def test_24_final_inventory_and_deadline_cannot_publish_success(self):
        for scenario in ('inventory','deadline'):
            with self.subTest(scenario=scenario):
                child=MetadataTests();child.setUp()
                try:result,calls=child.mocked_workflow(scenario)
                finally:child.doCleanups()
                self.assertEqual(result['native_attempted_cases'],D.case_names());self.assertEqual(result['status'],1);self.assertFalse(result['pass_'])
                self.assertEqual(result['outcome'],'integrity_or_deadline_failure');self.assertEqual(result['error']['type'],'PostconditionFailure')

    def test_25_fresh_output_rejects_before_helper(self):
        tree,out,spec,args,H=self.workflow_fixture();out.mkdir();(out/'preserve').write_bytes(b'old')
        with patch.object(D,'read_spec',return_value=spec),patch.object(D,'compute_guard',return_value=tree),patch.object(D,'time',SimpleNamespace(monotonic=lambda:100.)),patch.object(D,'source_authority',side_effect=AssertionError('must not authenticate')),patch.object(D,'load_helper',side_effect=AssertionError('must not import')):
            self.rejected(D.workflow,args)
        self.assertEqual((out/'preserve').read_bytes(),b'old')

    def test_26_no_high_level_helper_or_global_override(self):
        t=ast.parse((HERE/'density_if_step_probe.py').read_text(),feature_version=(3,9));calls={ast.unparse(n.func) for n in ast.walk(t) if isinstance(n,ast.Call)}
        self.assertFalse(calls & {'H.workflow','H._dipp_guard','H._dipp_sources','H._dipp_authenticate','H.transform_sources','os.system'})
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
                if passing:post=D.component_run(helper,s,state,root,out,binary,D.descriptor(binary),1000.,1,s['component_design']['fixtures'][0]);self.assertTrue(post['pass_'])
                else:self.rejected(D.component_run,helper,s,state,root,out,binary,D.descriptor(binary),1000.,1,s['component_design']['fixtures'][0])
            self.assertEqual(parser_calls,[1]);self.assertEqual(len(state['native_attempts']),1)
            saved=D.strict_json(out/'uniform'/D.POSTCHECK);self.assertEqual(saved['pass_'],passing)
            self.assertEqual(saved['component_evaluations_established'],3 if passing else None)
            self.assertEqual(state['completed_fixtures'],['uniform'] if passing else [])



    def step_source_fixture(self):
        """Only manifest-authorized source text; no scientific IC/raw output."""
        spec=D.read_spec();a=spec['q_authority']
        root=HERE.parents[2]/'tests/SRMHD_COMP_ISOTH/runs/density_if_callsite_probe_20261215_archive'
        blob=(root/a['manifest']).read_bytes()
        self.assertEqual(hashlib.sha256(blob).hexdigest(),a['manifest_sha256'])
        mf=json.loads(blob);mapping={}
        for name,pin in a['source_map'].items():
            payload=(root/a['source_prefix']/name).read_bytes()
            self.assertEqual(hashlib.sha256(payload).hexdigest(),pin)
            self.assertEqual(digest_bytes(payload),D.normalized(mf['files'][a['source_prefix']+'/'+name]))
            mapping[name]=payload
        self.assertEqual(len(mapping),332)
        return spec,mapping

    def test_28_actual_Q332_pure_step_composition_preserves_four_routines(self):
        s,old=self.step_source_fixture();before=dict(old)
        generated=D.make_step_sources(old,s)
        self.assertEqual(old,before);self.assertEqual(set(generated),set(old))
        self.assertEqual({n for n in old if generated[n]!=old[n]},{D.STEP_ADVANCE,D.STEP_MAIN})
        A=generated[D.STEP_ADVANCE].decode();O=old[D.STEP_ADVANCE].decode()
        for name in ('solve','get_imp_terms_tintg','add_density_diffusion_correction','stage_budget'):
            self.assertEqual(D._step_routine(A,name),D._step_routine(O,name))
        self.assertEqual(D.make_step_sources(old,s),generated)

    def test_29_clone_IF_only_arguments_and_whole_solve_inverse(self):
        s,old=self.step_source_fixture();A=D.make_step_sources(old,s)[D.STEP_ADVANCE].decode()
        clone=D._step_routine(A,'solve_partition_step');original=D._step_routine(old[D.STEP_ADVANCE].decode(),'solve')
        oldcoef='dcoef(n), dcoef_h(n), dcoef_exp(n))'
        newcoef='ifp_if_dcoef(n), ifp_if_dcoef_h(n), dcoef_exp(n))'
        self.assertEqual(clone.count(newcoef),7)
        inverse=clone.replace(newcoef,oldcoef)
        for extra in ('    call ifp_step_require_entry\n','    call ifp_set_if_view(ifp_step_alpha)\n    call ifp_step_begin\n\n','    call ifp_step_complete\n'):
            self.assertEqual(inverse.count(extra),1);inverse=inverse.replace(extra,'',1)
        for call,bit in [('    call get_nonlinear_terms(u0, 1)\n',1),('    call get_nonlinear_terms(u_tmp, 2)\n',2),('    call get_nonlinear_terms(u_tmp, 3)\n',4),('      call get_nonlinear_terms(u0, 0)\n',8)]:
            indent=call[:len(call)-len(call.lstrip())]
            added=indent+'ifp_step_stage_mask = ior(ifp_step_stage_mask, '+str(bit)+')\n'
            self.assertIn(call+added,clone);inverse=inverse.replace(added,'',1)
        inverse=inverse.replace('  subroutine solve_partition_step\n','  subroutine solve\n',1).replace('  end subroutine solve_partition_step\n','  end subroutine solve\n',1)
        self.assertEqual(inverse,original)
        setter=D._step_routine(A,'ifp_set_if_view')
        assignments=[line.strip().split('=',1)[0].strip() for line in setter.splitlines() if '=' in line and not line.lstrip().startswith(('if','call','!'))]
        self.assertFalse(any(x in {'dcoef','dcoef_h','dcoef_exp'} or x.startswith(('dcoef(','dcoef_h(','dcoef_exp(')) for x in assignments))
        self.assertIn('ifp_if_dcoef = dcoef',setter);self.assertIn('ifp_if_dcoef_h = dcoef_h',setter)
        self.assertNotIn('ifp_alpha',clone)

    def test_30_pure_Q_tamper_and_pretransformed_map_rejected(self):
        s,old=self.step_source_fixture();generated=D.make_step_sources(old,s)
        for mapping in (dict(old,**{D.STEP_MAIN:old[D.STEP_MAIN]+b'!tamper\n'}),{n:b for n,b in old.items() if n!=D.STEP_MAIN},generated):
            self.rejected(D.make_step_sources,mapping,s)
        altered=copy.deepcopy(s);altered['selected_design_sha256']='0'*64
        self.rejected(D.make_step_sources,old,altered)
        self.assertEqual(SCIENTIFIC_IMPORT_ATTEMPTS,[])

    def test_31_mode_mutual_exclusion_and_source_marker_contract(self):
        s,old=self.step_source_fixture();generated=D.make_step_sources(old,s);A=generated[D.STEP_ADVANCE].decode()
        init=D._step_routine(A,'ifp_init_step_mode')
        self.assertIn('step and component modes are mutually exclusive',init)
        self.assertIn('mode_bytes /= 2',init);self.assertIn('mode_record(2:2) /= achar(10)',init)
        self.assertNotIn('call init_work_fields',init)
        self.assertNotIn('call allocate_advance',init)
        self.assertIn('counter /= 0',init);self.assertIn('nstep /= 1',init)
        self.assertIn("'# density_if_partition_step_v1'",A)
        for text in ('istep_adv /= 1','ifp_step_stage_mask /= 15','dt /= ifp_step_dt'):
            self.assertIn(text,D._step_routine(A,'ifp_step_complete'))



    def test_32_one_step_NML_changes_only_fixed_nstep_bytes(self):
        s=D.read_spec();old=s['step_original_input_text'];new=s['step_input_text']
        self.assertEqual(old.count('  nstep = 1024\n'),1)
        self.assertEqual(new,old.replace('  nstep = 1024\n','  nstep = 1\n',1))
        self.assertEqual(hashlib.sha256(new.encode()).hexdigest(),s['step_input_sha256'])
        self.assertEqual(digest_bytes(old.encode()),D.normalized(s['step_fixture_authority']['calliope_in']))
        cj=s['step_original_case']
        self.assertEqual(cj['N'],64);self.assertEqual(cj['nstep'],1024)
        self.assertFalse(cj['reg_on']);self.assertFalse(cj['forcing'])
        self.assertEqual(cj['density_diffusion_form'],'split_D')
        self.assertEqual(cj['dt'],s['selected_design']['h_values'][0])
        self.assertEqual(set(s['step_fixture_authority']['ic_descriptors']),set(s['fields']))

    def test_33_analysis_runtime344_is_distinct_and_complete(self):
        a=D.read_spec()['analysis_authority']
        self.assertEqual(a['source_count'],344)
        self.assertEqual(a['checker_path'],'tests/SRMHD_COMP_ISOTH/stages/density_split_native.py')
        self.assertEqual(a['helper_sha256'][a['checker_path']],'7909bee84f598eaab979cd9031489c59b1b36e317082b7764ff9918056c9e347')
        self.assertEqual(a['helper_source_paths'],sorted(a['helper_sha256']))
        self.assertNotEqual(a['root'],D.read_spec()['remote_root'])
        self.assertNotEqual(a['source_manifest_sha256'],D.read_spec()['q_authority']['identity']['source_manifest_sha256'])
        local=copy.deepcopy(D.read_spec())
        local['analysis_authority']['root']=str(HERE.parents[2]/'tests/SRMHD_COMP_ISOTH/runs/density_split_dt_20261214_r2_archive')
        authority,root,sources,checker=D._analysis_authority(local)
        self.assertEqual(len(sources),344)
        self.assertEqual(checker,root/a['checker_path'])
        bad=copy.deepcopy(local);bad['analysis_authority']['source_count']=332
        self.rejected(D._analysis_authority,bad)
        self.assertEqual(SCIENTIFIC_IMPORT_ATTEMPTS,[])



    def test_34_scientific_checker_guard_precedes_import_and_wrong_scope(self):
        def denied():raise ValueError('allocation denied before authority/import')
        with patch.object(D,'_analysis_authority',side_effect=AssertionError('authority reached before guard')):
            self.rejected(D.load_step_checker,{},denied)
        case=dict(N=16,nstep=1,reg_on=False,density_diffusion_form='split_D',budget_columns=22,expected_rejection=None)
        with patch.object(D,'load_step_checker',side_effect=AssertionError('numerical checker import reached')):
            self.rejected(D.check_one_step,self.root,case,{},lambda:None)
        self.assertEqual(SCIENTIFIC_IMPORT_ATTEMPTS,[])



    def test_35_four_row_step_metadata_schema_and_strict_rejections(self):
        case=dict(nstep=1,dt=.125,dissip=dict(lmd=.5,lmd_h=2.))
        p=self.root/'step.txt'
        for enum,alpha,coef in ((1,1.,'.5 2 .5 2'),(2,.5,'.5 2 .25 1'),(3,0.,'.5 2 0 0')):
            raw='# density_if_partition_step_v1\nCONFIG %d %s\nCOEFF %s\nCOMPLETE %d %s 1 15 .125 .125 .125\n'%(enum,alpha,coef,enum,alpha)
            p.write_text(raw);result=D.parse_step_metadata(p,enum,alpha,case)
            self.assertTrue(result['pass_']);self.assertEqual(result['stage_mask'],15);self.assertEqual(result['accepted_steps'],1)
        raw='# density_if_partition_step_v1\nCONFIG 1 1.0\nCOEFF .5 2 .5 2\nCOMPLETE 1 1.0 1 15 .125 .125 .125\n'
        malformed=[raw+'EXTRA\n',raw.replace('CONFIG 1 1.0',''),raw.replace(' 1 15 ',' 2 15 '),raw.replace(' 1 15 ',' 1 14 '),raw.replace('CONFIG 1','CONFIG +1'),raw.replace('COEFF .5 2 .5 2','COEFF .5 2 .25 1'),raw.replace('CONFIG 1 1.0','CONFIG 1 NaN'),raw.replace('.125 .125 .125','.125 .125 .25')]
        for bad in malformed:
            with self.subTest(raw=bad):p.write_text(bad);self.rejected(D.parse_step_metadata,p,1,1.,case)
        p.write_text(raw);self.rejected(D.parse_step_metadata,p,True,1.,case)

    def test_36_workflow_order_and_immediate_failed_checker_stops_successors(self):
        scenarios=['success','a1false']+['stepfalse'+str(i) for i in range(4)]
        for scenario in scenarios:
            with self.subTest(scenario=scenario):
                child=MetadataTests();child.setUp()
                try:result,calls=child.mocked_workflow(scenario)
                finally:child.doCleanups()
                if scenario=='success':
                    self.assertEqual(result['status'],0);self.assertTrue(result['pass_'])
                    self.assertEqual(result['native_attempted_cases'],D.case_names())
                    self.assertEqual(result['native_advanced_steps_max'],132)
                    self.assertEqual(result['native_advanced_steps_established'],132)
                    self.assertEqual(result['nondefault_advanced_steps_max'],2)
                    self.assertEqual(result['component_evaluations_established'],12)
                else:
                    index=1 if scenario=='a1false' else int(scenario[-1])
                    self.assertEqual(result['status'],1);self.assertFalse(result['pass_'])
                    self.assertEqual(result['native_attempted_cases'],D.case_names()[:6+index])
                    if scenario=='a1false':self.assertEqual(result['outcome'],'clone_alpha1_compatibility_unresolved')
                self.assertEqual(calls[:6],['build']+D.case_names()[:5])
                for index,name in enumerate(result['native_attempted_cases'][5:]):
                    self.assertEqual(calls[6+index*2:8+index*2],[name,'checker:'+name])

    def test_37_actual_step_control_uses_separate_bounded_checker_and_keeps_false(self):
        for passing in (True,False):
            root=self.root/('worker_'+str(passing));root.mkdir();s=copy.deepcopy(D.read_spec());out=root/s['output'];out.mkdir(parents=True)
            donor=root/'donor';old=donor/'case';(old/'ic').mkdir(parents=True)
            (old/'calliope.in').write_text(s['step_original_input_text']);(old/'case.json').write_text(json.dumps(s['step_original_case']))
            for name in s['fields']:(old/'ic'/name).write_bytes(b'opaque seed '+name.encode())
            rule=dict(case_prefix='case',ic_descriptors={n:digest_bytes((old/'ic'/n).read_bytes()) for n in s['fields']})
            binary=root/'opaque_binary';binary.write_bytes(b'not an executable scientific fixture');binary.chmod(0o700);bd=D.descriptor(binary)
            state=dict(step_provider=(donor,rule),native_attempts=[],postchecks={},step_checks={},controls={},commit='a'*40,source_pin='b'*64,deadline=1000.)
            calls=[]
            def run(argv,cwd,log,cap,reserve,deadline,actual_root,resource):
                log.write_bytes(b'metadata-only child fixture');result=dict(status=0,timed_out=False,elapsed_s=0.,error=None)
                D.write_json(Path(str(log)+'.process.json'),result)
                if 'check-step' in argv:
                    calls.append(('checker',cap,reserve));target=Path(argv[argv.index('--out')+1])
                    D.write_json(target,dict(pass_=passing,checker_result=dict(pass_=passing,notes=['original physical false retained'])))
                else:
                    calls.append(('native',cap,reserve));log.write_bytes(b'# of steps advanced 1\n')
                    for name in s['compatibility']['descriptors']:
                        path=cwd/name;path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes(b'opaque terminal '+name.encode())
                    if (cwd/'partition_step.mode').exists():(cwd/D.STEP_METADATA_FILE).write_bytes(b'opaque metadata parsed only by mock')
                return result
            H=SimpleNamespace(_dipp_native=lambda b:['mock-MPI',str(b)],_dipp_run=run)
            with patch.object(D,'time',SimpleNamespace(monotonic=lambda:100.)),patch.object(D,'parse_step_metadata',return_value=dict(pass_=True,accepted_steps=1,stage_mask=15)),patch.dict(D.os.environ,{'JOB_ID':'123'},clear=True):
                for index in range(4 if passing else 1):
                    if passing:post=D.step_run(H,s,state,root,out,binary,bd,1000.,index);self.assertTrue(post['pass_'])
                    else:self.rejected(D.step_run,H,s,state,root,out,binary,bd,1000.,index)
            expected=[]
            for index in range(4 if passing else 1):expected += [('native',15,[245,200,155,110][index]),('checker',30,[215,170,125,80][index])]
            self.assertEqual(calls,expected)
            self.assertEqual(len(state['native_attempts']),4 if passing else 1)
            for name,checked in state['step_checks'].items():
                self.assertEqual(checked['pass_'],passing)
                saved=D.strict_json(out/name/D.POSTCHECK);self.assertEqual(saved['pass_'],passing)
                self.assertEqual(saved['step_check']['checker_result']['notes'],['original physical false retained'])
            self.assertEqual(SCIENTIFIC_IMPORT_ATTEMPTS,[])


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--stdlib-only',action='store_true',required=True)
    p.add_argument('--report',type=Path,required=True)
    args=p.parse_args(argv)
    files=[HERE/n for n in ('density_if_step_probe.py','density_if_step_probe_spec.json',
                           'test_density_if_step_probe.py','job-density-if-step-probe.sh')]
    before={str(q):hashlib.sha256(q.read_bytes()).hexdigest() for q in files}
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(MetadataTests)
    expected=suite.countTestCases()
    result=unittest.TextTestRunner(verbosity=2).run(suite)
    after={str(q):hashlib.sha256(q.read_bytes()).hexdigest() for q in files}
    success=result.wasSuccessful() and result.testsRun==expected==37 and not result.skipped and before==after and not SCIENTIFIC_IMPORT_ATTEMPTS
    D.write_json(args.report,dict(schema='srmhd-density-if-step-probe-metadata-v1',pass_=success,
        tests=result.testsRun,expected_tests=expected,errors=len(result.errors),
        failures=len(result.failures),skips=len(result.skipped),source_unchanged=before==after,
        source_sha256=before,scientific_import_attempts=len(SCIENTIFIC_IMPORT_ATTEMPTS),
        scientific_tests_executed=0,science=0,native_solver_runs=0,qsub_calls=0,
        python_version=list(sys.version_info[:3])))
    return 0 if success else 1


if __name__=='__main__':raise SystemExit(main())
