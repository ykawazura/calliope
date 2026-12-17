"""Fixed-state component diagnostic using the unchanged, authenticated saved Q binary.

No source transformation, compiler query or build is performed. All
processes are confined to an independently guarded, approved compute allocation.
"""
import argparse
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path, PurePosixPath
import platform
import re
import shutil
import signal
import sys
import time

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
SPEC=HERE/'density_if_qcomponent_probe_spec.json'
SPEC_SHA256='14c798e4d31494e14d09a5a8e0cbb167978e6d9b8cfe5d5676129f7f21958ce8'
SUMMARY='summary_density_if_qcomponent_probe.json'
POSTCHECK='postcheck_density_if_qcomponent_probe.json'
NAMES=('compatibility','uniform','real_nyquist','raw_projection','mature')


def need(ok,message):
    if not ok:raise ValueError(message)


def plain(path):
    p=Path(os.path.abspath(path));need(not any(q.is_symlink() for q in (p,*p.parents)),'aliased artifact path');return p


def relative(name):
    need(type(name) is str and '\\' not in name,'invalid relative path');p=PurePosixPath(name)
    need(bool(p.parts) and p.as_posix()==name and not p.is_absolute() and '..' not in p.parts,'unsafe relative path');return p


def descriptor(path):
    p=plain(path);need(p.is_file(),'regular file required');a=hashlib.sha256();b=hashlib.md5();size=0
    with p.open('rb') as f:
        for chunk in iter(lambda:f.read(1<<20),b''):a.update(chunk);b.update(chunk);size+=len(chunk)
    return dict(size_bytes=size,sha256=a.hexdigest(),md5=b.hexdigest())


def normalized(d):return dict(size_bytes=d.get('size_bytes',d.get('size')),sha256=d['sha256'],md5=d['md5'])


def finite(value):
    if type(value) is float:need(math.isfinite(value),'nonfinite JSON value')
    elif type(value) is dict:
        for v in value.values():finite(v)
    elif type(value) in (list,tuple):
        for v in value:finite(v)
    return value


def strict_json(path,pin=None):
    p=plain(path)
    if pin is not None:need(re.fullmatch('[0-9a-f]{64}',pin) is not None and descriptor(p)['sha256']==pin,'external JSON pin differs')
    def pairs(items):
        out={}
        for k,v in items:need(k not in out,'duplicate JSON key');out[k]=v
        return out
    data=json.loads(p.read_text(),object_pairs_hook=pairs,parse_constant=lambda x:(_ for _ in ()).throw(ValueError('nonfinite JSON')))
    need(type(data) is dict,'JSON object required');return finite(data)


def write_json(path,value):
    finite(value)
    with plain(path).open('x') as out:out.write(json.dumps(value,indent=2,sort_keys=True,allow_nan=False)+'\n')


def copy_new(source,target):
    source,target=plain(source),plain(target);need(source.is_file() and not target.exists(),'exclusive regular copy required')
    with source.open('rb') as a,target.open('xb') as b:shutil.copyfileobj(a,b)
    need(descriptor(source)==descriptor(target),'copied artifact differs')


def read_spec():return strict_json(SPEC,SPEC_SHA256)
def case_names():return list(NAMES)


def compute_guard(environ=None,system=None,isolated=None,no_bytecode=None,root=None,cwd=None):
    e=os.environ if environ is None else environ;r=plain(ROOT if root is None else root)
    need((sys.flags.isolated if isolated is None else isolated)==1 and bool(sys.dont_write_bytecode if no_bytecode is None else no_bytecode),'compute requires -I -B')
    need((platform.system() if system is None else system)=='Linux' and str(r)==read_spec()['remote_root'] and plain(Path.cwd() if cwd is None else cwd)==r,'dedicated allocated Linux root/cwd required')
    need(e.get('NSLOTS')=='4' and e.get('NHOSTS')=='1' and re.fullmatch('[1-9][0-9]*',e.get('JOB_ID','')),'allocated4slots/1host required')
    return r


def source_authority(path,pin):
    s=read_spec();sources=strict_json(path,pin);previous=s['previous_runtime_sources']
    need(len(previous)==388 and s['previous_runtime_source_count']==388 and s['runtime_source_count']==392 and len(sources)==392,'fixed388+4 runtime392 required')
    need(not set(previous)&set(s['new_exact_paths']) and set(sources)==set(previous)|set(s['new_exact_paths']),'source partition differs')
    need(all(sources[n]==h for n,h in previous.items()),'frozen previous388 changed')
    for n,h in sources.items():
        relative(n);need(type(h) is str and re.fullmatch('[0-9a-f]{64}',h) and Path(n).suffix.lower() not in ('.o','.mod','.a') and Path(n).name!='calliope','invalid runtime source leaf')
        need(descriptor(ROOT/n)['sha256']==h,'runtime source bytes changed')
    return sources



def load_helper():
    compute_guard();s=read_spec();rule=s['helper'];path=plain(ROOT/relative(rule['path']))
    need(descriptor(path)['sha256']==rule['sha256'],'immutable helper changed')
    sp=importlib.util.spec_from_file_location('_qcomponent_frozen_H',path);module=importlib.util.module_from_spec(sp);sp.loader.exec_module(module)
    return module


def authenticate_Q(s,H):
    """Read-only authority for old Q; its past default-only scope is retained."""
    snapshot={};a=s['q_authority'];origin,mf=H._dipp_origin(a,snapshot);records={}
    for name,d in a['selected_records'].items():
        path=H._dipp_bound_leaf(origin,mf,name,snapshot,d);records[name]=strict_json(path)
    sources=a['source_map'];need(len(sources)==332,'saved Q source332 required')
    for name in ('audit/copied_source_before.json','audit/copied_source_after_build.json','audit/copied_source_after.json'):
        need(records[name]==sources,'historical copied Q map differs')
    for name,pin in sources.items():
        path=H._dipp_bound_leaf(origin,mf,str(relative(a['source_prefix'])/relative(name)),snapshot)
        need(descriptor(path)['sha256']==pin,'saved Q source bytes differ')
    transform=records['audit/source_transform_receipt.json']
    need(transform['candidate_Q_sources']==sources and transform['pass_'] is True and transform['source_files']==332
        and transform['source_transformations']==2 and transform['restored_if_calls']==7
        and transform['source_contract_sha256']==a['source_contract_sha256'],'historical Q recipe differs')
    built=records[a['build_receipt']]
    need(built['pass_'] is True and built['default_only'] is True and built['source_files']==332
        and built['source_transformations']==2 and built['restored_if_calls']==7
        and built['source_contract_sha256']==a['source_contract_sha256']
        and built['compile_flags']==a['compile_flags'] and built['result']['status']==0
        and built['result']['timed_out'] is False,'historical Q build/scope differs')
    binary=H._dipp_bound_leaf(origin,mf,a['binary'],snapshot,a['binary_descriptor'])
    need(built['binary']['path']==str(binary) and normalized(built['binary'])==descriptor(binary)
        and os.access(binary,os.X_OK),'saved Q binary path/descriptor/permission differs')
    workflow=records[a['workflow']];summary=records[a['summary']];post=records[a['compatibility_post']]
    need(workflow['status']==0 and workflow['default_only'] is True and workflow['native_programs']==2
        and workflow['component_evaluations']==0 and summary['pass_'] is True
        and summary['old_failed_probe_verdict_preserved'] is True and summary['default_only'] is True
        and post['pass_'] is True and post['program_complete'] is True and post['normal_native_steps']==128
        and post['primary']['pass_'] is True,'historical Q default-only result differs')
    need(all(workflow[k] is True for k in ('runtime_sources_unchanged','copied_sources_unchanged',
        'copied_dependencies_unchanged','origin_selected_leaves_unchanged','new_binary_unchanged',
        'external_controls_unchanged','within_workflow_deadline')),'historical Q integrity differs')
    need(all(workflow.get(k)==mf[k] and summary.get(k)==mf[k] for k in ('source_commit','source_manifest_sha256')),'historical Q identity differs')
    need(set(post['primary']['observed'])==set(s['compatibility']['descriptors']) and all(
        normalized(d)==normalized(s['compatibility']['descriptors'][name]) for name,d in post['primary']['observed'].items()),'historical Q A11 differs')
    providers={}
    for name,rule in dict(compatibility=s['compatibility'],**s['fixture_authorities']).items():
        old,oldmf=H._dipp_origin(rule,snapshot);prefix=str(relative(rule['case_prefix']))
        H._dipp_bound_leaf(old,oldmf,prefix+'/calliope.in',snapshot,rule['calliope_in'])
        H._dipp_bound_leaf(old,oldmf,prefix+'/case.json',snapshot,rule['case_json'])
        need(len(s['fields'])==8 and set(rule['ic_descriptors'])==set(s['fields']),'exact IC8 required')
        for leaf,d in rule['ic_descriptors'].items():H._dipp_bound_leaf(old,oldmf,prefix+'/ic/'+leaf,snapshot,d)
        if name=='compatibility':
            need(len(rule['descriptors'])==11,'exact A11 required')
            for leaf,d in rule['descriptors'].items():need(normalized(oldmf['files'][prefix+'/'+leaf])==normalized(d),'A reference descriptor differs')
        providers[name]=(old,rule)
    for name,expected in s['dependencies'].items():
        resolved=Path(expected['reported_path']).resolve(strict=True)
        need(str(resolved)==expected['resolved_path'] and descriptor(resolved)==normalized(expected),'installed dependency differs')
        snapshot[str(resolved)]=descriptor(resolved)
    return binary,descriptor(binary),providers,snapshot


def compare_descriptors(run,rule,observed=None):
    if observed is None:observed={leaf:descriptor(plain(run)/relative(leaf)) for leaf in rule['descriptors']}
    need(type(observed) is dict and set(observed)==set(rule['descriptors']),'exact observed reference leaves required')
    mismatched=[leaf for leaf,d in observed.items() if d!=normalized(rule['descriptors'][leaf])]
    return dict(pass_=not mismatched,observed=observed,mismatched=mismatched,original_manifest_sha256=rule['manifest_sha256'],original_raw_outputs_reread=False,table_headers_included=True)

def admission(deadline,required):
    need(type(deadline) in (int,float) and math.isfinite(deadline) and type(required) is int and required>0,'invalid admission clock')
    need(deadline-time.monotonic()>required,'insufficient full remaining-matrix reservation')


def prepare_case(H,s,state,root,out,name,mode=None):
    need(name in NAMES and out==root/relative(s['output']),'fixed canonical case required')
    run=H._dipp_prepare_run(out,name,state['providers'][name],mode,s);rule=s['compatibility'] if mode is None else s['fixture_authorities'][name]
    need({p.name for p in (run/'ic').iterdir()}==set(s['fields']),'exact IC8 required');immutable={}
    for leaf,d in rule['ic_descriptors'].items():need(descriptor(run/'ic'/leaf)==normalized(d) and descriptor(run/'restart'/leaf)==normalized(d),'fresh opaque seed differs')
    leaves=['calliope.in','calliope_run.in','original_case.json']+['ic/'+n for n in s['fields']]
    need(not (run/'dt_adjust').exists() and not (run/'dt_adjust').is_symlink(),'dt adjustment forbidden')
    modefile=run/s['selected_design']['mode_file']
    if mode is None:need(not modefile.exists() and not modefile.is_symlink(),'component mode in compatibility case')
    else:
        need(type(mode) is int and 1<=mode<=4 and modefile.read_bytes()==(str(mode)+'\n').encode(),'exact fixed fixture mode required')
        leaves.append(s['selected_design']['mode_file']);leaves+=['restart/'+n for n in s['fields']]
    for leaf in leaves:immutable[leaf]=descriptor(run/relative(leaf))
    need(immutable['calliope.in']==immutable['calliope_run.in']==normalized(rule['calliope_in']),'original executed input differs')
    case=strict_json(run/'original_case.json');N=64 if mode is None else s['selected_design']['fixtures'][mode-1]['N']
    need(case['N']==N and case['reg_on'] is False and case['forcing'] is False and case['density_diffusion_form']=='split_D','fixed physical case differs')
    if mode is None:need(case['nstep']==128,'fixed compatibility128 required')
    # Component donor nstep (1 or512) stays in the original NML; exact mode exits
    # before solve. The native scalar contract proves zero accepted steps.
    return run,immutable


def _attempt(state,run,name,binary,binary_desc,mode):
    need(descriptor(binary)==binary_desc and os.access(binary,os.X_OK),'candidate binary changed/not executable')
    attempt=dict(ordinal=len(state['native_attempts'])+1,name=name,mode=mode,advanced_steps_max=128 if mode is None else 0,component_evaluations_max=0 if mode is None else 3,binary=dict(path=str(binary),**binary_desc),retry=False)
    write_json(run/'attempt.json',attempt);state['native_attempts'].append(attempt)


def compatibility_run(H,s,state,root,out,binary,binary_desc,deadline):
    name=NAMES[0];run,immutable=prepare_case(H,s,state,root,out,name)
    post=dict(schema=s['result_schema'],case=name,pass_=False,program_complete=False,primary=None,notes=[],scientific_verdict='not_assessed',production_adoption=False)
    try:
        admission(deadline,380);_attempt(state,run,name,binary,binary_desc,None)
        post['process']=H._dipp_run(H._dipp_native(binary),run,run/'calliope.out.std',60,320,deadline,root,s['selected_design']['resource'])
        text=(run/'calliope.out.std').read_text(errors='replace');need(re.findall(r'^\s*# of steps advanced\s+(\d+)\s*$',text,re.M)==['128'],'normal native128 not established')
        need(all(descriptor(run/n)==d for n,d in immutable.items()),'compatibility input changed')
        primary=compare_descriptors(run,s['compatibility']);post.update(primary=primary,normal_native_steps=128,immutable_input=immutable,observed_sha256={n:d['sha256'] for n,d in primary['observed'].items()})
        need(primary['observed']['restart/time.dat']==normalized(s['compatibility']['descriptors']['restart/time.dat']),'compatibility clock differs')
        post.update(program_complete=True,pass_=primary['pass_'])
    except (Exception,SystemExit,KeyboardInterrupt) as error:
        post['notes'].append(dict(type=type(error).__name__,message=str(error)[:240]));path=run/'calliope.out.std.process.json'
        if path.is_file():post['process']=strict_json(path)
        write_json(run/POSTCHECK,post);state['postchecks'][name]=post;raise
    write_json(run/POSTCHECK,post);state['postchecks'][name]=post;return post


def component_run(H,s,state,root,out,binary,binary_desc,deadline,enum,fixture):
    need(type(enum) is int and 1<=enum<=4 and fixture==s['selected_design']['fixtures'][enum-1] and fixture['name']==NAMES[enum],'fixed fixture order required')
    name=fixture['name'];run,immutable=prepare_case(H,s,state,root,out,name,enum)
    post=dict(schema=s['result_schema'],case=name,fixture_enum=enum,pass_=False,program_complete=False,accepted_steps_established=None,component_evaluations_established=None,component_evaluations_max=3,proof=None,notes=[],scientific_verdict='not_assessed',production_adoption=False)
    try:
        admission(deadline,s['selected_design']['resource']['probe_admissions_s'][enum-1]);_attempt(state,run,name,binary,binary_desc,enum)
        post['process']=H._dipp_run(H._dipp_native(binary),run,run/'calliope.out.std',30,s['selected_design']['resource']['probe_reserves_s'][enum-1],deadline,root,s['selected_design']['resource'])
        need(all(descriptor(run/n)==d for n,d in immutable.items()),'component input/seed/mode changed')
        proof=H._dipp_parse_probe(run/'partition_probe.txt',enum,fixture);post.update(proof=proof,immutable_input=immutable)
        need(proof['pass_'] is True and proof['alpha_evaluations']==3 and proof['accepted_steps']==0,'component native validity failed or inconclusive')
        post.update(pass_=True,program_complete=True,accepted_steps_established=0,component_evaluations_established=3,observed_sha256={'partition_probe.txt':descriptor(run/'partition_probe.txt')['sha256']})
    except (Exception,SystemExit,KeyboardInterrupt) as error:
        post['notes'].append(dict(type=type(error).__name__,message=str(error)[:240]));path=run/'calliope.out.std.process.json'
        if path.is_file():post['process']=strict_json(path)
        write_json(run/POSTCHECK,post);state['postchecks'][name]=post;raise
    write_json(run/POSTCHECK,post);state['postchecks'][name]=post;state['completed_fixtures'].append(name);return post


def workflow(args):
    s=read_spec();root=compute_guard();resource=s['selected_design']['resource'];start=args.started_monotonic;deadline=args.deadline_monotonic
    need(type(start) in (int,float) and type(deadline) in (int,float) and math.isfinite(start) and math.isfinite(deadline) and deadline-start==540 and 0<=time.monotonic()-start<540,'external workflow clock invalid')
    audit=plain(root/'audit');out=plain(root/relative(s['output']));need(audit.is_dir() and not out.exists(),'fresh canonical output required')
    for a,w in ((args.source_manifest,audit/'source_sha256.json'),(args.approval,audit/'authorization.json'),(args.policy,audit/'official_policy.json')):need(plain(a)==w,'canonical authority path required')
    sources=source_authority(args.source_manifest,args.source_sha256);auth=strict_json(args.approval,args.approval_sha256);policy=strict_json(args.policy,args.policy_sha256)
    expected=dict(approved=True,mode='density_if_qcomponent_probe',max_jobs=1,resource='cpu_4',slots=4,hosts=1,h_rt_s=600,workflow_timeout_s=540,points_upper=.002,core_h_upper='2/3',build_attempts_max=0,native_solver_runs_max=5,native_advanced_steps_max=128,component_rhs_budget_evaluations_max=12,nondefault_advanced_steps_max=0,retry=False,resume=False,resource_increase=False,source_commit=args.commit,source_manifest_sha256=args.source_sha256)
    need(re.fullmatch('[0-9a-f]{40}',args.commit) and set(auth)==set(expected) and all(type(auth[k]) is type(v) and auth[k]==v for k,v in expected.items()),'exact matching approval required')
    need(all(policy.get(k) is True for k in ('pass_','single_actor','serialized_scheduler')) and policy['source_manifest_sha256']==args.source_sha256,'serialized matching policy required')
    need(all(type(policy.get(k)) is type(expected[k]) and policy[k]==expected[k] for k in ('resource','slots','hosts','h_rt_s','points_upper','core_h_upper')) and type(policy['checked_unix']) in (int,float) and 0<=time.time()-policy['checked_unix']<86400,'policy resource/age differs')
    controls={str(plain(path)):pin for path,pin in ((args.source_manifest,args.source_sha256),(args.approval,args.approval_sha256),(args.policy,args.policy_sha256))}
    out.mkdir();state=dict(native_attempts=[],postchecks={},completed_fixtures=[]);snapshot={};H=None;binary=None;binary_desc=None;status=1;error=None;outcome='failure_or_incomplete';phase='authenticate';compatibility=None
    write_json(audit/'job_started.json',dict(job_id=int(os.environ['JOB_ID']),source_commit=args.commit,source_manifest_sha256=args.source_sha256,approval_sha256=args.approval_sha256,policy_sha256=args.policy_sha256,started_monotonic=start,deadline_monotonic=deadline,native_programs_max=5,native_advanced_steps_max=128,component_evaluations_max=12,build_attempts_max=0,current_original_replay=False,frozen_Q_binary_reuse=True,nondefault_integrator_supported=False))
    handlers={sig:signal.getsignal(sig) for sig in (signal.SIGTERM,signal.SIGINT)}
    def interrupted(signum,frame):raise SystemExit(128+signum)
    for sig in handlers:signal.signal(sig,interrupted)
    try:
        H=load_helper();H._dipp_inventory(root,resource);binary,binary_desc,providers,snapshot=authenticate_Q(s,H);state['providers']=providers
        write_json(audit/'origin_before.json',snapshot);write_json(audit/'runtime_source_before.json',sources)
        write_json(audit/'native_binding.json',dict(pass_=True,binary=dict(path=str(binary),**binary_desc),manifest_sha256=s['q_authority']['manifest_sha256'],historical_Q_default_only_preserved=True,new_build_attempts=0,new_source_transformations=0,compiler_queries=0,nondefault_integrator_supported=False))
        need(shutil.disk_usage(root).free>=resource['fresh_free_bytes'],'fresh1GiB required')
        phase='compatibility';compatibility=compatibility_run(H,s,state,root,out,binary,binary_desc,deadline)
        if not compatibility['pass_']:outcome='default_compatibility_unresolved'
        need(compatibility['pass_'] is True,'default A11 compatibility unresolved; components NOT_ATTEMPTED')
        phase='component'
        for enum,fixture in enumerate(s['selected_design']['fixtures'],1):component_run(H,s,state,root,out,binary,binary_desc,deadline,enum,fixture)
        need(len(state['completed_fixtures'])==4,'all four fixed fixtures required');outcome='frozen_Q_component_gates_passed';status=0
    except (Exception,SystemExit,KeyboardInterrupt) as exc:
        error=dict(type=type(exc).__name__,message=str(exc)[:240])
        if phase=='component':outcome='component_failure_or_inconclusive'
    finally:
        for sig,handler in handlers.items():signal.signal(sig,handler)
    origin_after=H._dipp_snapshot_ok(snapshot) if H is not None and snapshot else dict(pass_=False,reason='authentication incomplete');write_json(audit/'origin_after.json',origin_after)
    runtime_after={};changed=[]
    for n,pin in sources.items():
        try:value=descriptor(root/relative(n))['sha256']
        except (OSError,ValueError):value=None
        runtime_after[n]=value
        if value!=pin:changed.append(n)
    control_changed=[]
    for path,pin in controls.items():
        try:same=descriptor(path)['sha256']==pin
        except (OSError,ValueError):same=False
        if not same:control_changed.append(path)
    binary_same=None
    if binary is not None:
        try:binary_same=descriptor(binary)==binary_desc
        except (OSError,ValueError):binary_same=False
    write_json(audit/'runtime_source_after.json',runtime_after)
    try:inventory=H._dipp_inventory(root,resource) if H is not None else dict(pass_=False)
    except (OSError,ValueError) as exc:inventory=dict(pass_=False,error=str(exc)[:180]);status=1
    decision=time.monotonic();within=decision<deadline-1.
    protection=dict(runtime_sources_unchanged=not changed,external_controls_unchanged=not control_changed,origin_selected_leaves_unchanged=origin_after['pass_'],frozen_Q_binary_unchanged=binary_same)
    status=status if all(v is True for v in protection.values()) and within else 1
    if status!=0 and outcome=='frozen_Q_component_gates_passed':
        outcome='integrity_or_deadline_failure'
        if error is None:error=dict(type='PostconditionFailure',message='Final source/control/binary/inventory/deadline verification did not pass')
    attempts=state['native_attempts'];component_attempts=sum(x['mode'] is not None for x in attempts);attempted=[x['name'] for x in attempts]
    common=dict(pass_=status==0,outcome=outcome,source_commit=args.commit,source_manifest_sha256=args.source_sha256,native_programs=len(attempts),native_attempted_cases=attempted,unattempted_cases=[n for n in NAMES if n not in attempted],native_advanced_steps_max=sum(x['advanced_steps_max'] for x in attempts),nondefault_advanced_steps=0,component_programs_attempted=component_attempts,component_probes_completed=len(state['completed_fixtures']),component_evaluations_established=3*len(state['completed_fixtures']),component_evaluations_max=3*component_attempts,unvalidated_component_evaluations='NOT_ESTABLISHED' if component_attempts!=len(state['completed_fixtures']) else None,build_attempts=0,source_transformations=0,compiler_queries=0,frozen_Q_binary_reuse=True,historical_Q_default_only_preserved=True,nondefault_integrator_supported=False,current_original_replay=False,within_workflow_deadline=within,scientific_verdict='not_assessed',production_adoption=False,**protection)
    summary=dict(schema=s['result_schema'],compatibility=compatibility,postchecks=state['postchecks'],native_attempts=attempts,completed_fixtures=state['completed_fixtures'],notes=[] if error is None else [error],retained_history=s['retained_history'],**common)
    terminal=dict(status=status,error=error,phase=phase,native_solver_runs=len(attempts),changed_runtime_sources=changed,changed_external_controls=control_changed,workflow_elapsed_s=decision-start,inventory=inventory,final_publication_margin_s=1.,deadline_scope='Decision sample before final two JSON writes; not a filesystem write-latency bound',retry=False,resume=False,resource_increase=False,qsub_calls=0,**common)
    write_json(out/SUMMARY,summary);write_json(audit/'workflow_exit.json',terminal);return terminal


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True);w=sub.add_parser('workflow')
    for key in ('source-manifest','approval','policy'):w.add_argument('--'+key,type=Path,required=True)
    for key in ('source-sha256','approval-sha256','policy-sha256','commit'):w.add_argument('--'+key,required=True)
    for key in ('started-monotonic','deadline-monotonic'):w.add_argument('--'+key,type=float,required=True)
    args=p.parse_args(argv);result=workflow(args);print(json.dumps({k:result[k] for k in ('status','outcome','native_programs','component_evaluations_max','scientific_verdict')},allow_nan=False));return result['status']
if __name__=='__main__':raise SystemExit(main())
