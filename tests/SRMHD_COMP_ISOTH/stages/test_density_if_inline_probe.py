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
_sp = importlib.util.spec_from_file_location('_if_inline_metadata_under_test', HERE/'density_if_inline_probe.py')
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
        auth=dict(approved=True,mode='density_if_inline_probe',max_jobs=1,resource='cpu_4',slots=4,
            hosts=1,h_rt_s=600,workflow_timeout_s=540,points_upper=.002,core_h_upper='2/3',
            build_attempts_max=1,native_solver_runs_max=5,native_advanced_steps_max=128,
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


    def test_02_input_and_failed_reference_roles(self):
        s=D.read_spec(); a=s['compatibility']; c=s['failed_probe_reference']
        self.assertEqual(set(s['fields']),{'lnD.dat','sx.dat','sy.dat','sz.dat','bx.dat','by.dat','bz.dat','time.dat'})
        self.assertEqual(set(a['ic_descriptors']),set(s['fields']))
        self.assertEqual(set(a['descriptors']),set(c['descriptors']))
        self.assertEqual(len(c['descriptors']),11)
        self.assertFalse(c['expected_compatibility_pass'])
        self.assertEqual(c['expected_native_status'],0)
        self.assertEqual(c['expected_native_steps'],128)
        self.assertEqual(c['expected_workflow_status'],1)
        self.assertEqual(len(c['selected_records']),9)
        self.assertEqual(c['descriptors']['restart/time.dat'],a['descriptors']['restart/time.dat'])
        self.assertNotEqual(c['descriptors']['restart/lnD.dat'],a['descriptors']['restart/lnD.dat'])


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


    def test_01_fixed_five_program_matrix(self):
        s=D.read_spec();design=s['selected_design'];res=design['resource']
        self.assertEqual(D.case_names(),['compatibility','uniform','real_nyquist','raw_projection','mature'])
        self.assertEqual([s['runtime_source_count'],s['previous_runtime_source_count'],len(s['previous_runtime_sources'])],[388,384,384])
        self.assertEqual([res['native_programs'],res['native_advanced_steps'],res['component_rhs_budget_evaluations'],res['nondefault_advanced_steps']],[5,128,12,0])
        self.assertEqual([x['name'] for x in design['fixtures']],D.case_names()[1:])
        self.assertEqual([x['N'] for x in design['fixtures']],[16,16,16,64])
        self.assertEqual(design['alphas'],[1.0,0.5,0.0])

    def test_03_compiled_runtime_and_two_helper_authorities(self):
        s=D.read_spec();self.assertEqual(s['compiled_authority']['source_count'],332)
        self.assertEqual(len(s['new_exact_paths']),4)
        self.assertFalse(set(s['new_exact_paths']) & set(s['previous_runtime_sources']))
        self.assertEqual(s['helper']['sha256'],'77f47dc854ff3da2de93a8a442e1df38975b6d5a44617d16b0d03940359191a2')
        self.assertEqual(s['source_helper']['sha256'],'ffa559f6309e4112d2e205fc550f48f6dd7327033c34cb7482fe521ae7defbf2')
        self.assertEqual(s['inline_source_contract']['Q_source_contract_sha256'],s['source_contract_sha256'])
        self.assertFalse(s['production_adoption']);self.assertEqual(s['scientific_verdict'],'not_assessed')

    def test_05_guard_and_pins_before_helper_import(self):
        with patch.object(D,'compute_guard',side_effect=ValueError('allocation refused')):
            self.rejected(D.load_helpers)
        a=self.root/'H.py';b=self.root/'G.py';a.write_text('marker=1\n');b.write_text('marker=2\n')
        spec=dict(helper=dict(path=a.name,sha256=hashlib.sha256(a.read_bytes()).hexdigest()),
                  source_helper=dict(path=b.name,sha256=hashlib.sha256(b.read_bytes()).hexdigest()))
        with patch.object(D,'ROOT',self.root),patch.object(D,'read_spec',return_value=spec),patch.object(D,'compute_guard'):
            H,G=D.load_helpers();self.assertEqual((H.marker,G.marker),(1,2))
            b.write_text('raise AssertionError("tampered module must not import")\n')
            self.rejected(D.load_helpers)
        self.assertEqual(SCIENTIFIC_IMPORT_ATTEMPTS,[])

    def source_inputs(self):
        spec=D.read_spec();repo=HERE.parents[2]
        origin=repo/'tests/SRMHD_COMP_ISOTH/runs/density_split_native_20261213_archive'
        pins=spec['source_contract']['original_sources'];self.assertEqual(len(pins),332)
        mapping={n:(origin/n).read_bytes() for n in pins}
        self.assertEqual({n:hashlib.sha256(x).hexdigest() for n,x in mapping.items()},pins)
        modules=[]
        for name,key in [('H','helper'),('G','source_helper')]:
            path=repo/spec[key]['path'];self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(),spec[key]['sha256'])
            loader=importlib.util.spec_from_file_location('_inline_text_'+name,path)
            module=importlib.util.module_from_spec(loader);loader.loader.exec_module(module);modules.append(module)
        return spec,modules[0],modules[1],mapping

    def test_09_actual_helper_opaque_seed_and_input_copies(self):
        spec,H,G,mapping=self.source_inputs();before={k:id(v) for k,v in H.__dict__.items()}
        donor=self.root/'donor';(donor/'case/ic').mkdir(parents=True)
        (donor/'case/calliope.in').write_bytes(b'original max_wall_time and physical input\n')
        (donor/'case/case.json').write_text('{}')
        for name in spec['fields']:(donor/'case/ic'/name).write_bytes(b'opaque '+name.encode())
        rule=dict(case_prefix='case',calliope_in=digest_bytes((donor/'case/calliope.in').read_bytes()),
            case_json=digest_bytes((donor/'case/case.json').read_bytes()),ic_descriptors={name:digest_bytes((donor/'case/ic'/name).read_bytes()) for name in spec['fields']})
        out=self.root/'out';out.mkdir()
        for i,name in enumerate(D.case_names()):
            run=H._dipp_prepare_run(out,name,(donor,rule),None if i==0 else i,spec)
            self.assertEqual((run/'calliope_run.in').read_bytes(),(donor/'case/calliope.in').read_bytes())
            for leaf in spec['fields']:self.assertEqual((run/'ic'/leaf).read_bytes(),(run/'restart'/leaf).read_bytes())
            mode=run/spec['selected_design']['mode_file']
            if i==0:self.assertFalse(mode.exists())
            else:self.assertEqual(mode.read_bytes(),(str(i)+'\n').encode())
        for mode in (0,5,True):self.rejected(H._dipp_prepare_run,out,'bad'+str(mode),(donor,rule),mode,spec)
        self.assertEqual({k:id(v) for k,v in H.__dict__.items()},before)

    def test_16_fixed_reserves_and_strict_admission_edges(self):
        s=D.read_spec()['selected_design']['resource']
        self.assertEqual([s[k] for k in ('h_rt_s','workflow_s','build_cap_s','compat_cap_s','probe_cap_s','final_tail_s')],[600,540,120,60,30,200])
        self.assertEqual([s['build_copy_admission_s'],s['build_admission_required_s'],s['compat_admission_s']],[500,500,380])
        self.assertEqual(s['probe_admissions_s'],[320,290,260,230]);self.assertEqual(s['probe_reserves_s'],[290,260,230,200])
        with patch.object(D,'time',SimpleNamespace(monotonic=lambda:100.)):
            for required in (500,380,320,290,260,230):
                self.rejected(D.admission,100.+required,required);D.admission(101.+required,required)

    def test_17_real_original_Q_inline_full_map_and_immutable_helpers(self):
        spec,H,G,original=self.source_inputs();old=dict(original)
        before=[{k:id(v) for k,v in m.__dict__.items()} for m in (H,G)]
        mutable_before=[{k:copy.deepcopy(v) for k,v in m.__dict__.items()
                         if k!='__builtins__' and type(v) in (dict,list,set)} for m in (H,G)]
        inline=D.make_inline_sources(original,H,G,spec)
        self.assertEqual({n:hashlib.sha256(b).hexdigest() for n,b in inline.items()},spec['inline_source_contract']['inline_sources'])
        Q=G.make_candidate_sources(original,H,spec)
        self.assertEqual({n for n in inline if inline[n]!=Q[n]},{'src/model/SRMHD_COMP_ISOTH/advance.F90'})
        self.assertEqual(inline['src/calliope.F90'],Q['src/calliope.F90'])
        self.assertEqual(sum(inline[n]==original[n] for n in inline),330)
        self.assertEqual(original,old)
        self.assertEqual([{k:id(v) for k,v in m.__dict__.items()} for m in (H,G)],before)
        self.assertEqual([{k:copy.deepcopy(v) for k,v in m.__dict__.items()
                          if k!='__builtins__' and type(v) in (dict,list,set)} for m in (H,G)],mutable_before)

    def test_18_seven_solve_and_one_component_inverse_is_exact_Q(self):
        spec,H,G,original=self.source_inputs();inline=D.make_inline_sources(original,H,G,spec);Q=G.make_candidate_sources(original,H,spec)
        key='src/model/SRMHD_COMP_ISOTH/advance.F90';text=inline[key].decode('utf-8');contract=spec['inline_source_contract']
        self.assertEqual(text.count('call get_imp_terms_tintg(imp'),7)
        self.assertEqual(text.count('call ifp_get_imp('),0)
        self.assertEqual(contract['inline_solve_count'],7);self.assertEqual(contract['inline_component_count'],1)
        for item in contract['inline_solve_sites']:
            self.assertIn(item['original_call']+item['addition'],text)
            self.assertIn('if(n == ilnD .and. ifp_alpha /= 1.d0)',item['addition'])
            text=text.replace(item['addition'],'',1)
        comp=contract['component_replacement'];self.assertEqual(text.count(comp['new']+comp['inline']),1)
        text=text.replace(comp['new']+comp['inline'],comp['old'],1)
        self.assertEqual(text.encode(),Q[key])

    def test_19_original_and_Q_source_tamper_rejected(self):
        spec,H,G,original=self.source_inputs();key='src/model/SRMHD_COMP_ISOTH/advance.F90'
        wrong=dict(original);wrong[key]+=b'! unauthorized original\n';self.rejected(D.make_inline_sources,wrong,H,G,spec)
        proxy=SimpleNamespace(**G.__dict__)
        def bad_Q(mapping,helper,s):
            out=G.make_candidate_sources(mapping,helper,s);out[key]+=b'! unauthorized Q\n';return out
        proxy.make_candidate_sources=bad_Q;self.rejected(D.make_inline_sources,original,H,proxy,spec)

    def test_20_inline_hash_or_scaling_contract_tamper_rejected(self):
        spec,H,G,original=self.source_inputs();key='src/model/SRMHD_COMP_ISOTH/advance.F90'
        wrong=copy.deepcopy(spec);wrong['inline_source_contract']['inline_sources'][key]='0'*64
        self.rejected(D.make_inline_sources,original,H,G,wrong)
        wrong=copy.deepcopy(spec);wrong['inline_source_contract']['inline_solve_sites'][0]['addition']=''
        self.rejected(D.make_inline_sources,original,H,G,wrong)

    def test_21_actual_frozen_C_three_records_and_rich_projection(self):
        spec,H,G,original=self.source_inputs();rule=spec['failed_probe_reference'];repo=HERE.parents[2]
        donor=repo/'tests/SRMHD_COMP_ISOTH/runs/density_if_partition_probe_20261215_archive';records=[]
        for name in ('source_before','source_after','transform_receipt'):
            raw=(donor/rule[name]).read_bytes();self.assertEqual(digest_bytes(raw),rule['selected_records'][rule[name]]);records.append(json.loads(raw))
        before,after,phase=records;raw=(donor/rule['manifest']).read_bytes();self.assertEqual(hashlib.sha256(raw).hexdigest(),rule['manifest_sha256']);mf=json.loads(raw)
        compiled=spec['source_contract']['original_sources'];self.assertIsNone(G.validate_C_source_records(compiled,before,after,phase,mf,spec))
        wrong=copy.deepcopy(phase);wrong['paths']['src/model/SRMHD_COMP_ISOTH/advance.F90']['after']='0'*64
        self.rejected(G.validate_C_source_records,compiled,before,after,wrong,mf,spec)

    def failed_default_workflow(self,raises):
        tree,out,spec,args,helper=self.workflow_fixture();seen=[];binary=tree/'fake_binary';binary.write_bytes(b'opaque exe fixture')
        def state_arg(args):return next(x for x in args if isinstance(x,dict) and 'native_attempts' in x)
        def build(*args):
            state=state_arg(args);state['build_attempts']=1;state['new_binary']=binary;state['new_binary_descriptor']=D.descriptor(binary)
            return binary
        def compatibility(*args):
            state=state_arg(args);seen.append('compatibility');state['native_attempts'].append(dict(name='compatibility',mode=None,advanced_steps_max=128))
            post=dict(case='compatibility',pass_=False,program_complete=not raises,primary={'pass_':False})
            state['postchecks']['compatibility']=post
            if raises:raise ValueError('synthetic default native failure')
            return post
        marker=self.root/'origin';marker.write_bytes(b'opaque origin');snapshot={str(marker):digest_bytes(marker.read_bytes())}
        with ExitStack() as stack:
            for name,value in [('ROOT',tree),('time',SimpleNamespace(monotonic=lambda:100.,time=lambda:1000.)),('shutil',SimpleNamespace(disk_usage=lambda *a:SimpleNamespace(free=2**31)))]:stack.enter_context(patch.object(D,name,value))
            stack.enter_context(patch.dict(D.os.environ,{'JOB_ID':'123','NSLOTS':'4','NHOSTS':'1'},clear=True))
            stack.enter_context(patch.object(D,'read_spec',return_value=spec));stack.enter_context(patch.object(D,'compute_guard',return_value=tree));stack.enter_context(patch.object(D,'source_authority',return_value={}))
            stack.enter_context(patch.object(D,'load_helpers',return_value=(helper,SimpleNamespace())))
            stack.enter_context(patch.object(D,'authenticate_origins',return_value=({}, {}, {}, snapshot)))
            stack.enter_context(patch.object(D,'_build',side_effect=build));stack.enter_context(patch.object(D,'compatibility_run',side_effect=compatibility))
            components=stack.enter_context(patch.object(D,'component_run',side_effect=AssertionError('component must not execute after defaultfalse')))
            terminal=D.workflow(args);components.assert_not_called()
        self.assertEqual(seen,['compatibility']);self.assertEqual(terminal['status'],1);self.assertEqual(terminal['build_attempts'],1);self.assertEqual(terminal['native_programs'],1)
        self.assertFalse(D.strict_json(out/D.SUMMARY)['pass_'])
        return terminal

    def test_22_default_mismatch_stops_all_components(self):
        self.failed_default_workflow(False)

    def test_23_default_exception_preserves_failure_and_stops(self):
        terminal=self.failed_default_workflow(True);self.assertIn('synthetic default native failure',terminal['error']['message'])

    def test_24_fresh_output_rejects_before_helpers(self):
        tree,out,spec,args,helper=self.workflow_fixture();out.mkdir();(out/'preserve').write_bytes(b'original')
        with patch.object(D,'read_spec',return_value=spec),patch.object(D,'compute_guard',return_value=tree),patch.object(D,'time',SimpleNamespace(monotonic=lambda:100.)),patch.object(D,'source_authority',side_effect=AssertionError('must not authenticate')),patch.object(D,'load_helpers',side_effect=AssertionError('must not import')):
            self.rejected(D.workflow,args)
        self.assertEqual((out/'preserve').read_bytes(),b'original');self.assertFalse((tree/'audit/job_started.json').exists())

    def test_25_no_frozen_helper_global_patch_or_highlevel_workflow(self):
        t=ast.parse((HERE/'density_if_inline_probe.py').read_bytes(),feature_version=(3,9));calls={ast.unparse(n.func) for n in ast.walk(t) if isinstance(n,ast.Call)}
        self.assertFalse(calls & {'H.workflow','H._dipp_guard','H._dipp_sources','G.workflow','G.compute_guard','G.load_helper','G.source_authority'})
        for node in ast.walk(t):
            if isinstance(node,(ast.Assign,ast.AnnAssign,ast.AugAssign)):
                targets=node.targets if isinstance(node,ast.Assign) else [node.target]
                self.assertFalse(any(isinstance(x,ast.Attribute) and isinstance(x.value,ast.Name)
                                     and x.value.id in ('H','G') for target in targets for x in ast.walk(target)))
        self.assertEqual(SCIENTIFIC_IMPORT_ATTEMPTS,[])

    def test_26_unmodified_component_criteria_and_zero_advance_scope(self):
        spec,H,G,original=self.source_inputs();inline=D.make_inline_sources(original,H,G,spec);Q=G.make_candidate_sources(original,H,spec)
        key='src/model/SRMHD_COMP_ISOTH/advance.F90';comp=spec['inline_source_contract']['component_replacement']
        def probe(b):return b.split(b'  subroutine if_partition_probe\n',1)[1].split(b'  end subroutine if_partition_probe',1)[0]
        self.assertEqual(probe(inline[key]).replace((comp['new']+comp['inline']).encode(),comp['old'].encode(),1),probe(Q[key]))
        self.assertEqual(spec['selected_design']['resource']['nondefault_advanced_steps'],0)
        # The scientific nativeproof parser is frozen but is not executed here.
        self.assertEqual(hashlib.sha256((HERE.parents[2]/spec['helper']['path']).read_bytes()).hexdigest(),spec['helper']['sha256'])


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--stdlib-only',action='store_true',required=True)
    p.add_argument('--report',type=Path,required=True)
    args=p.parse_args(argv)
    files=[HERE/n for n in ('density_if_inline_probe.py','density_if_inline_probe_spec.json',
                           'test_density_if_inline_probe.py','job-density-if-inline-probe.sh')]
    before={str(q):hashlib.sha256(q.read_bytes()).hexdigest() for q in files}
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(MetadataTests)
    expected=suite.countTestCases()
    result=unittest.TextTestRunner(verbosity=2).run(suite)
    after={str(q):hashlib.sha256(q.read_bytes()).hexdigest() for q in files}
    success=result.wasSuccessful() and result.testsRun==expected==26 and not result.skipped and before==after and not SCIENTIFIC_IMPORT_ATTEMPTS
    D.write_json(args.report,dict(schema='srmhd-density-if-inline-probe-metadata-v1',pass_=success,
        tests=result.testsRun,expected_tests=expected,errors=len(result.errors),
        failures=len(result.failures),skips=len(result.skipped),source_unchanged=before==after,
        source_sha256=before,scientific_import_attempts=len(SCIENTIFIC_IMPORT_ATTEMPTS),
        scientific_tests_executed=0,science=0,native_solver_runs=0,qsub_calls=0,
        python_version=list(sys.version_info[:3])))
    return 0 if success else 1


if __name__=='__main__':raise SystemExit(main())
