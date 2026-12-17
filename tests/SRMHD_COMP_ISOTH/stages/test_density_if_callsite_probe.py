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
_sp = importlib.util.spec_from_file_location('_if_callsite_metadata_under_test', HERE/'density_if_callsite_probe.py')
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
        for name in D.read_spec()['selected_design']['reference_leaves']:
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
        auth=dict(approved=True,mode='density_if_callsite_probe',max_jobs=1,resource='cpu_4',slots=4,
            hosts=1,h_rt_s=600,workflow_timeout_s=540,points_upper=.002,core_h_upper='2/3',
            build_attempts_max=1,native_solver_runs_max=2,native_advanced_steps_max=256,
            component_rhs_budget_evaluations_max=0,nondefault_advanced_steps_max=0,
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

    def test_01_fixed_matrix_and_counts(self):
        s=D.read_spec(); selected=s['selected_design']
        self.assertEqual(D.case_names(),['old_binary_replay','direct_if_replay'])
        self.assertEqual(s['runtime_source_count'],384)
        self.assertEqual(s['previous_runtime_source_count'],380)
        self.assertEqual(len(s['previous_runtime_sources']),380)
        self.assertEqual(selected['source_transformations'],2)
        self.assertEqual(selected['max_counts']['programs'],2)
        self.assertEqual(selected['max_counts']['advanced_steps'],256)
        self.assertEqual(selected['max_counts']['component_evaluations'],0)
        self.assertEqual(selected['max_counts']['nondefault_alpha_steps'],0)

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

    def test_03_compiled_and_runtime_authority_distinct(self):
        s=D.read_spec()
        self.assertEqual(s['compiled_authority']['source_count'],332)
        self.assertEqual(s['compiled_authority']['source_manifest_sha256'],
                         '161153ea513b7800b4c4436ea455ab6e18b0fa1358bebbf1905429767e28e395')
        self.assertEqual(s['helper']['sha256'],
                         '77f47dc854ff3da2de93a8a442e1df38975b6d5a44617d16b0d03940359191a2')
        self.assertEqual(set(s['new_exact_paths']) & set(s['previous_runtime_sources']),set())
        self.assertEqual(len(s['new_exact_paths']),4)
        self.assertFalse(s['production_adoption'])
        self.assertEqual(s['scientific_verdict'],'not_assessed')

    def test_04_own_compute_guard(self):
        r=Path(D.read_spec()['remote_root'])
        kwargs=dict(environ={'JOB_ID':'123','NSLOTS':'4','NHOSTS':'1'},system='Linux',
                    isolated=1,no_bytecode=True,root=r,cwd=r)
        D.compute_guard(**kwargs)
        for k,v in [('system','Darwin'),('isolated',0),('no_bytecode',False),('root',self.root),('cwd',self.root)]:
            bad=dict(kwargs); bad[k]=v; self.rejected(D.compute_guard,**bad)
        for k,v in [('JOB_ID','0'),('NSLOTS','8'),('NHOSTS','2')]:
            bad=copy.deepcopy(kwargs);bad['environ'][k]=v;self.rejected(D.compute_guard,**bad)

    def test_05_guard_before_helper_import(self):
        with patch.object(D,'compute_guard',side_effect=ValueError('allocation refused')):
            self.rejected(D.load_helper)
        path=self.root/'pure_helper.py';path.write_text('marker=7\n')
        spec={'helper':{'path':path.name,'sha256':hashlib.sha256(path.read_bytes()).hexdigest()}}
        with patch.object(D,'ROOT',self.root),patch.object(D,'read_spec',return_value=spec),patch.object(D,'compute_guard'):
            helper=D.load_helper();self.assertEqual(helper.marker,7)
            path.write_text('raise AssertionError("tampered helper must not execute")\n')
            self.rejected(D.load_helper)
        self.assertEqual(SCIENTIFIC_IMPORT_ATTEMPTS,[])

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

    def test_09_opaque_copy_preserves_and_refuses_overwrite(self):
        a=self.root/'a';a.write_bytes(b'old input\x00unchanged');b=self.root/'b';D.copy_new(a,b)
        self.assertEqual(b.read_bytes(),a.read_bytes())
        self.rejected(D.copy_new,a,b);self.assertEqual(b.read_bytes(),a.read_bytes())
        alias=self.root/'alias';alias.symlink_to(a);self.rejected(D.copy_new,alias,self.root/'c')
        # Actual pinned low-level copy path; opaque fixture bytes only. No old
        # runtime globals, source authority, guard or workflow is overridden.
        spec=D.read_spec();helper_path=HERE/Path(spec['helper']['path']).name
        self.assertEqual(hashlib.sha256(helper_path.read_bytes()).hexdigest(),spec['helper']['sha256'])
        sp=importlib.util.spec_from_file_location('_byte_only_if_callsite_helper',helper_path)
        H=importlib.util.module_from_spec(sp);sp.loader.exec_module(H)
        globals_before={k:id(v) for k,v in H.__dict__.items()}
        donor=self.root/'donor';(donor/'case/ic').mkdir(parents=True)
        (donor/'case/calliope.in').write_bytes(b'max_wall_time = .45\nrec_tol = 1d-14\n')
        (donor/'case/case.json').write_text('{}')
        for leaf in spec['fields']:(donor/'case/ic'/leaf).write_bytes(b'opaque IC fixture '+leaf.encode())
        rule=dict(case_prefix='case',calliope_in=digest_bytes((donor/'case/calliope.in').read_bytes()),
            case_json=digest_bytes((donor/'case/case.json').read_bytes()),
            ic_descriptors={leaf:digest_bytes((donor/'case/ic'/leaf).read_bytes()) for leaf in spec['fields']})
        out=self.root/'newruns';out.mkdir()
        for name in D.case_names():
            run=H._dipp_prepare_run(out,name,(donor,rule),None,spec)
            self.assertEqual((run/'calliope.in').read_bytes(),(run/'calliope_run.in').read_bytes())
            self.assertEqual((run/'calliope_run.in').read_bytes(),(donor/'case/calliope.in').read_bytes())
            self.assertFalse((run/'partition_probe.mode').exists())
            for leaf in spec['fields']:
                self.assertEqual((run/'ic'/leaf).read_bytes(),(run/'restart'/leaf).read_bytes())
        files=[q for q in out.rglob('*') if q.is_file()]
        size=sum(q.stat().st_size for q in files)
        self.assertEqual(H._dipp_inventory(out,{'hard_file_count':len(files),'hard_payload_bytes':size}),
                         dict(files=len(files),bytes=size))
        self.rejected(H._dipp_inventory,out,{'hard_file_count':len(files)-1,'hard_payload_bytes':size})
        self.rejected(H._dipp_inventory,out,{'hard_file_count':len(files),'hard_payload_bytes':size-1})
        self.assertEqual({k:id(v) for k,v in H.__dict__.items()},globals_before)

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

    def test_13_reference_failure_cannot_be_rescued(self):
        for primary,secondary in ((None,None),(True,True),(False,True)):
            self.assertEqual(D.classify_relations(False,primary,secondary),'reference_replay_unresolved')

    def test_14_new_if_callsite_reproduces_old(self):
        self.assertEqual(D.classify_relations(True,True,False),'restored_if_calls_reproduce_old_reference')

    def test_15_failed_probe_match_is_not_primary_rescue(self):
        self.assertEqual(D.classify_relations(True,False,True),'restored_if_calls_match_failed_probe')
        run,rule_a=self.replay();leaf=run/'restart/lnD.dat';original=leaf.read_bytes()
        leaf.write_bytes(b'X'+original[1:]);primary=D.compare_descriptors(run,rule_a)
        rule_c=dict(descriptors=copy.deepcopy(primary['observed']),manifest_sha256='2'*64)
        with patch.object(D,'descriptor',side_effect=AssertionError('secondary must reuse one observed vector')):
            secondary=D.compare_descriptors(run,rule_c,observed=primary['observed'])
        self.assertFalse(primary['pass_']);self.assertTrue(secondary['pass_'])
        self.assertEqual(primary['observed'],secondary['observed'])
        self.assertEqual(D.classify_relations(True,primary['pass_'],secondary['pass_']),
                         'restored_if_calls_match_failed_probe')
        self.rejected(D.compare_descriptors,run,rule_c,observed={})

    def test_16_neither_reference_retains_failure(self):
        self.assertEqual(D.classify_relations(True,False,False),'restored_if_calls_match_neither')
        self.assertEqual(D.classify_relations(True,None,None),'failure_or_incomplete')
        for values in ((1,None,None),(True,1,False),(True,False,0)):
            self.rejected(D.classify_relations,*values)

    def test_17_temporary_runtime_authority_exact_count(self):
        tree,spec,sources,manifest=self.source_fixture()
        with patch.object(D,'ROOT',tree),patch.object(D,'read_spec',return_value=spec):
            self.assertEqual(D.source_authority(manifest,hashlib.sha256(manifest.read_bytes()).hexdigest()),sources)
            fewer=dict(sources);fewer.pop(next(iter(fewer)));manifest.write_text(json.dumps(fewer))
            self.rejected(D.source_authority,manifest,hashlib.sha256(manifest.read_bytes()).hexdigest())

    def test_18_unsafe_and_dot_source_paths(self):
        tree,spec,sources,manifest=self.source_fixture();new=spec['new_exact_paths'][0]
        for bad in ('.','../outside','/absolute','a//b','a/../b','a\\b'):
            altered=copy.deepcopy(spec);altered['new_exact_paths']=[bad if n==new else n for n in altered['new_exact_paths']]
            replaced=dict(sources);replaced[bad]=replaced.pop(new);manifest.write_text(json.dumps(replaced))
            with patch.object(D,'ROOT',tree),patch.object(D,'read_spec',return_value=altered):
                self.rejected(D.source_authority,manifest,hashlib.sha256(manifest.read_bytes()).hexdigest())

    def test_19_repin_cannot_authorize_old_source_mutation(self):
        tree,spec,sources,manifest=self.source_fixture();old=next(iter(spec['previous_runtime_sources']))
        (tree/old).write_bytes(b'changed prior committed blob')
        sources[old]=hashlib.sha256((tree/old).read_bytes()).hexdigest();manifest.write_text(json.dumps(sources))
        with patch.object(D,'ROOT',tree),patch.object(D,'read_spec',return_value=spec):
            self.rejected(D.source_authority,manifest,hashlib.sha256(manifest.read_bytes()).hexdigest())

    def test_20_fixed_resource_and_admission_edges(self):
        s=D.read_spec()['selected_design']['resource']
        self.assertEqual([s[k] for k in ('h_rt_s','workflow_s','old_replay_cap_s','build_cap_s','new_replay_cap_s')],
                         [600,540,60,120,60])
        required=[s[k] for k in ('old_replay_admission_s','build_admission_s','new_replay_admission_s')]
        self.assertEqual(required,[460,380,260])
        with patch.object(D,'time',SimpleNamespace(monotonic=lambda:100.)):
            for threshold in required:
                self.rejected(D.admission,100.+threshold,threshold)
                D.admission(101.+threshold,threshold)

    def failed_reference_workflow(self, native_raises):
        tree,out,spec,args,helper=self.workflow_fixture();seen=[]
        def native(H,s,state,root,output,name,binary,binary_desc,deadline):
            seen.append(name);state['native_attempts'].append(dict(name=name,advanced_steps_max=128))
            post=dict(case=name,pass_=False,program_complete=not native_raises,primary={'pass_':False})
            state['postchecks'][name]=post
            if native_raises:raise ValueError('synthetic native failure')
            return post
        marker=self.root/'origin';marker.write_bytes(b'opaque original metadata')
        snapshot={str(marker):digest_bytes(marker.read_bytes())}
        with ExitStack() as stack:
            for name,replacement in [('ROOT',tree),('time',SimpleNamespace(monotonic=lambda:100.,time=lambda:1000.)),
                                     ('shutil',SimpleNamespace(disk_usage=lambda *a:SimpleNamespace(free=2**31)))]:
                stack.enter_context(patch.object(D,name,replacement))
            stack.enter_context(patch.dict(D.os.environ,{'JOB_ID':'123','NSLOTS':'4','NHOSTS':'1'},clear=True))
            stack.enter_context(patch.object(D,'read_spec',return_value=spec))
            stack.enter_context(patch.object(D,'compute_guard',return_value=tree))
            stack.enter_context(patch.object(D,'source_authority',return_value={}))
            stack.enter_context(patch.object(D,'load_helper',return_value=helper))
            stack.enter_context(patch.object(D,'authenticate_origins',return_value=({}, {}, {}, snapshot)))
            stack.enter_context(patch.object(D,'_native_run',side_effect=native))
            build=stack.enter_context(patch.object(D,'_build',side_effect=AssertionError('build must not be attempted')))
            terminal=D.workflow(args);build.assert_not_called()
        self.assertEqual(seen,['old_binary_replay']);self.assertEqual(terminal['status'],1)
        self.assertEqual(terminal['build_attempts'],0);self.assertEqual(terminal['native_programs'],1)
        self.assertEqual(terminal['native_attempted_cases'],['old_binary_replay'])
        self.assertFalse((out/'direct_if_replay').exists())
        saved=D.strict_json(out/D.SUMMARY);self.assertFalse(saved['pass_'])
        self.assertFalse(saved['postchecks']['old_binary_replay']['pass_'])
        self.assertEqual(SCIENTIFIC_IMPORT_ATTEMPTS,[])
        return terminal

    def test_21_reference_gate_stops_before_build(self):
        terminal=self.failed_reference_workflow(False)
        self.assertEqual(terminal['outcome'],'reference_replay_unresolved')

    def test_22_first_native_failure_preserves_partial(self):
        terminal=self.failed_reference_workflow(True)
        self.assertEqual(terminal['outcome'],'failure_or_incomplete')
        self.assertIn('synthetic native failure',terminal['error']['message'])

    def test_23_fresh_output_rejection_precedes_helper(self):
        tree,out,spec,args,helper=self.workflow_fixture();out.mkdir();(out/'preserve').write_bytes(b'original')
        with patch.object(D,'read_spec',return_value=spec),patch.object(D,'compute_guard',return_value=tree),\
             patch.object(D,'time',SimpleNamespace(monotonic=lambda:100.)),\
             patch.object(D,'source_authority',side_effect=AssertionError('authority must not be reached')),\
             patch.object(D,'load_helper',side_effect=AssertionError('helper must not be reached')):
            self.rejected(D.workflow,args)
        self.assertEqual((out/'preserve').read_bytes(),b'original')
        self.assertFalse((tree/'audit/job_started.json').exists())

    def test_24_old_helper_globals_and_forbidden_paths_untouched(self):
        tree=ast.parse((HERE/'density_if_callsite_probe.py').read_text(),feature_version=(3,9))
        calls={ast.unparse(n.func) for n in ast.walk(tree) if isinstance(n,ast.Call)}
        self.assertFalse(calls & {'H.workflow','H.compute_guard','H._dipp_guard','H._dipp_sources',
                                 'H._dipp_parse_probe','H._dipp_validate_probe'})
        assignments=[t for n in ast.walk(tree) if isinstance(n,(ast.Assign,ast.AnnAssign,ast.AugAssign))
                     for t in (n.targets if isinstance(n,ast.Assign) else [n.target])]
        self.assertFalse(any(isinstance(t,ast.Attribute) and isinstance(t.value,ast.Name)
                             and t.value.id=='H' for t in assignments))
        self.assertFalse(any(isinstance(n,ast.Import) and any(x.name.split('.')[0] in FORBIDDEN
                             for x in n.names) for n in tree.body))
        self.assertEqual(SCIENTIFIC_IMPORT_ATTEMPTS,[])


    def test_25_default_only_contract_and_component_refusal(self):
        s=D.read_spec();self.assertTrue(s['source_contract']['preserved_default_only'])
        self.assertEqual(s['selected_design']['max_counts']['component_evaluations'],0)
        for forbidden in ('partition_probe.mode','dt_adjust'):
            root=self.root/forbidden.replace('.','_');root.mkdir()
            out=root/s['output'];out.mkdir(parents=True)
            run=out/D.case_names()[1];run.mkdir();(run/forbidden).write_bytes(b'1\n')
            state=dict(providers={'compatibility':None},native_attempts=[],postchecks={})
            helper=SimpleNamespace(_dipp_prepare_run=lambda *a:run,
                _dipp_run=lambda *a:(_ for _ in ()).throw(AssertionError('forbidden component must not run')))
            self.rejected(D._native_run,helper,s,state,root,out,D.case_names()[1],
                          root/'not_executed',dict(size_bytes=0,sha256='0'*64,md5='0'*32),999999.)
            self.assertEqual(state['native_attempts'],[])
            self.assertFalse(D.strict_json(run/D.POSTCHECK)['pass_'])



    def candidate_inputs(self):
        """Only authenticated source text/JSON bytes, never scientific arrays."""
        spec=D.read_spec();repo=HERE.parents[2]
        donor=repo/'tests/SRMHD_COMP_ISOTH/runs/density_split_native_20261213_archive'
        pins=spec['source_contract']['original_sources']
        self.assertEqual(len(pins),332)
        mapping={n:(donor/n).read_bytes() for n in pins}
        self.assertEqual({n:hashlib.sha256(b).hexdigest() for n,b in mapping.items()},pins)
        helper_path=repo/spec['helper']['path']
        self.assertEqual(hashlib.sha256(helper_path.read_bytes()).hexdigest(),spec['helper']['sha256'])
        loader=importlib.util.spec_from_file_location('_callsite_text_helper',helper_path)
        helper=importlib.util.module_from_spec(loader);loader.loader.exec_module(helper)
        return spec,helper,mapping

    def test_26_actual_original_to_C_and_Q_source_maps(self):
        spec,H,original=self.candidate_inputs();before=dict(original)
        globals_before={k:id(v) for k,v in H.__dict__.items()}
        full_C=H.transform_sources(original)
        self.assertEqual({n:hashlib.sha256(b).hexdigest() for n,b in full_C.items()},
                         spec['source_contract']['full_C_sources'])
        candidate=D.make_candidate_sources(original,H,spec)
        self.assertEqual({n:hashlib.sha256(b).hexdigest() for n,b in candidate.items()},
                         spec['source_contract']['candidate_Q_sources'])
        advance='src/model/SRMHD_COMP_ISOTH/advance.F90';main='src/calliope.F90'
        self.assertEqual(hashlib.sha256(candidate[advance]).hexdigest(),
                         '051318dae8c54e3f54c17ad9c6e2a370a0e6ea9c4fbfd1af135ed92ae533ddee')
        self.assertEqual(candidate[main],full_C[main])
        self.assertEqual([n for n in original if candidate[n]!=full_C[n]],[advance])
        self.assertEqual(sum(candidate[n]==original[n] for n in original),330)
        self.assertEqual(original,before)
        self.assertEqual({k:id(v) for k,v in H.__dict__.items()},globals_before)

    def test_27_seven_call_inverse_restores_exact_C(self):
        spec,H,original=self.candidate_inputs()
        candidate=D.make_candidate_sources(original,H,spec);full_C=H.transform_sources(original)
        key='src/model/SRMHD_COMP_ISOTH/advance.F90'
        text=candidate[key].decode('utf-8')
        # Inverse is independent literal text bookkeeping; no Fortran execution.
        self.assertEqual(text.count('call get_imp_terms_tintg(imp'),7)
        self.assertEqual(text.count('dcoef(n), dcoef_h(n), dcoef_exp(n))'),7)
        inverse=text.replace('call get_imp_terms_tintg(imp','call ifp_get_imp(imp')
        inverse=inverse.replace('dcoef(n), dcoef_h(n), dcoef_exp(n))',
                                'dcoef(n), dcoef_h(n), dcoef_exp(n), n)')
        self.assertEqual(inverse.encode('utf-8'),full_C[key])
        changed=sum(a!=b for a,b in zip(text.splitlines(),full_C[key].decode('utf-8').splitlines()))
        self.assertEqual(changed,14)
        self.assertEqual(len(text.splitlines()),len(full_C[key].splitlines()))

    def test_28_original_C_and_Q_tamper_rejected(self):
        spec,H,original=self.candidate_inputs();key='src/model/SRMHD_COMP_ISOTH/advance.F90'
        altered=dict(original);altered[key]+=b'! unauthorized original change\n'
        self.rejected(D.make_candidate_sources,altered,H,spec)
        def bad_C(mapping):
            transformed=H.transform_sources(mapping)
            transformed[key]+=b'! unauthorized C change\n'
            return transformed
        proxy=SimpleNamespace(**H.__dict__);proxy.transform_sources=bad_C
        self.rejected(D.make_candidate_sources,original,proxy,spec)
        wrong_Q=copy.deepcopy(spec)
        wrong_Q['source_contract']['candidate_Q_sources'][key]='0'*64
        self.rejected(D.make_candidate_sources,original,H,wrong_Q)
        self.assertEqual(SCIENTIFIC_IMPORT_ATTEMPTS,[])



    def test_29_actual_C_three_records_and_rich_MF_projection(self):
        spec=D.read_spec();rule=spec['failed_probe_reference'];repo=HERE.parents[2]
        donor=repo/'tests/SRMHD_COMP_ISOTH/runs/density_if_partition_probe_20261215_archive'
        records=[]
        for name in ('source_before','source_after','transform_receipt'):
            leaf=rule[name];raw=(donor/leaf).read_bytes()
            self.assertEqual(digest_bytes(raw),rule['selected_records'][leaf])
            records.append(json.loads(raw))
        before,after,phase=records
        raw=(donor/rule['manifest']).read_bytes()
        self.assertEqual(hashlib.sha256(raw).hexdigest(),rule['manifest_sha256'])
        mf=json.loads(raw);compiled=spec['source_contract']['original_sources']
        self.assertIsNone(D.validate_C_source_records(compiled,before,after,phase,mf,spec))
        key='src/model/SRMHD_COMP_ISOTH/advance.F90'
        self.assertIsInstance(phase['paths'][key],dict)
        self.assertIn('before',phase['paths'][key]);self.assertIn('after',phase['paths'][key])
        mfkey=rule['generated_source_prefix']+'/'+key
        self.assertEqual(mf['files'][mfkey]['sha256'],after[key])
        for which in ('before','after','phase','manifest'):
            b,a,p,m=copy.deepcopy((before,after,phase,mf))
            if which=='before':b[key]='0'*64
            elif which=='after':a[key]='0'*64
            elif which=='phase':p['paths'][key]['after']='0'*64
            else:m['files'][mfkey]['sha256']='0'*64
            self.rejected(D.validate_C_source_records,compiled,b,a,p,m,spec)
        self.assertEqual(SCIENTIFIC_IMPORT_ATTEMPTS,[])



def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--stdlib-only',action='store_true',required=True)
    p.add_argument('--report',type=Path,required=True)
    args=p.parse_args(argv)
    files=[HERE/n for n in ('density_if_callsite_probe.py','density_if_callsite_probe_spec.json',
                           'test_density_if_callsite_probe.py','job-density-if-callsite-probe.sh')]
    before={str(q):hashlib.sha256(q.read_bytes()).hexdigest() for q in files}
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(MetadataTests)
    expected=suite.countTestCases()
    result=unittest.TextTestRunner(verbosity=2).run(suite)
    after={str(q):hashlib.sha256(q.read_bytes()).hexdigest() for q in files}
    success=result.wasSuccessful() and result.testsRun==expected==29 and not result.skipped and before==after and not SCIENTIFIC_IMPORT_ATTEMPTS
    D.write_json(args.report,dict(schema='srmhd-density-if-callsite-probe-metadata-v1',pass_=success,
        tests=result.testsRun,expected_tests=expected,errors=len(result.errors),
        failures=len(result.failures),skips=len(result.skipped),source_unchanged=before==after,
        source_sha256=before,scientific_import_attempts=len(SCIENTIFIC_IMPORT_ATTEMPTS),
        scientific_tests_executed=0,science=0,native_solver_runs=0,qsub_calls=0,
        python_version=list(sys.version_info[:3])))
    return 0 if success else 1


if __name__=='__main__':raise SystemExit(main())
