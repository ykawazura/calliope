"""Fixed unchanged-source rebuild control; byte/metadata comparisons only.

No numerical Python, source transformation or scientific decoder is used. All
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
import shlex
import shutil
import signal
import sys
import time

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
SPEC=HERE/'density_rebuild_control_spec.json'
SPEC_SHA256='ecebfc3213af82a9834cc3e115192c61c1cc37ba198aa7a48337ed39ead1561e'
SUMMARY='summary_density_rebuild_control.json'
POSTCHECK='postcheck_density_rebuild_control.json'
NAMES=('old_binary_replay','unchanged_rebuild')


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
    need(len(previous)==376 and s['previous_runtime_source_count']==376 and s['runtime_source_count']==380 and len(sources)==380,'fixed376+4 runtime380 required')
    need(not set(previous)&set(s['new_exact_paths']) and set(sources)==set(previous)|set(s['new_exact_paths']),'source partition differs')
    need(all(sources[n]==h for n,h in previous.items()),'frozen previous376 changed')
    for n,h in sources.items():
        relative(n);need(type(h) is str and re.fullmatch('[0-9a-f]{64}',h) and Path(n).suffix.lower() not in ('.o','.mod','.a') and Path(n).name!='calliope','invalid runtime source leaf')
        need(descriptor(ROOT/n)['sha256']==h,'runtime source bytes changed')
    return sources


def load_helper():
    compute_guard();s=read_spec();path=plain(ROOT/relative(s['helper']['path']))
    need(descriptor(path)['sha256']==s['helper']['sha256'],'committed helper changed')
    sp=importlib.util.spec_from_file_location('_immutable_rebuild_lowlevel',path);helper=importlib.util.module_from_spec(sp);sp.loader.exec_module(helper)
    return helper


def authenticate_origins(s,H):
    """Explicit new spec argument; no frozen module/global override."""
    need(s['fixture_authorities']=={},'rebuild authenticates no component fixtures')
    compiled,built,providers,snapshot=H._dipp_authenticate(s)
    c=s['failed_probe_reference'];origin,mf=H._dipp_origin(c,snapshot);prefix=str(relative(c['case_prefix']))
    selected={}
    for leaf,d in c['selected_records'].items():selected[leaf]=H._dipp_bound_leaf(origin,mf,leaf,snapshot,d)
    wf=strict_json(selected['audit/workflow_exit.json']);start=strict_json(selected['audit/job_started.json'])
    oldsummary=strict_json(selected[str(PurePosixPath(prefix).parent/'summary_density_if_partition_probe.json')])
    compat=strict_json(selected[prefix+'/compatibility.json']);proc=strict_json(selected[prefix+'/calliope.out.std.process.json'])
    need(wf['status']==c['expected_workflow_status']==1 and wf['native_programs']==1 and wf['native_attempted_cases']==['compatibility'] and wf['component_probes_completed']==0,'failed generated-probe scope differs')
    need(wf['source_commit']==start['source_commit']==mf['source_commit'] and wf['source_manifest_sha256']==start['source_manifest_sha256']==mf['source_manifest_sha256'],'failed reference source authority differs')
    need(oldsummary['pass_'] is False and oldsummary['fixtures']==[] and oldsummary['scientific_verdict']=='not_assessed' and oldsummary['production_adoption'] is False,'failed original summary changed')
    need(compat['pass_']==c['expected_compatibility_pass']==False and proc['status']==c['expected_native_status']==0 and proc['timed_out'] is False and compat['native_advanced_steps']==c['expected_native_steps']==128,'failed reference native/compatibility verdict differs')
    text=selected[prefix+'/calliope.out.std'].read_text(errors='replace')
    need(re.findall(r'^\s*# of steps advanced\s+(\d+)\s*$',text,re.M)==['128'],'failed reference normal128 completion differs')
    need(set(c['descriptors'])==set(s['compatibility']['descriptors']) and len(c['descriptors'])==11,'reference11 set differs')
    for leaf,d in c['descriptors'].items():need(normalized(mf['files'][prefix+'/'+leaf])==normalized(d) and normalized(compat['observed'][leaf])==normalized(d),'failed reference descriptors differ')
    # C raw outputs are never opened: its copied IC8 must match A through MF descriptors.
    for leaf,d in s['compatibility']['ic_descriptors'].items():need(normalized(mf['files'][prefix+'/ic/'+leaf])==normalized(d),'failed reference IC differs from primary A')
    return compiled,built,providers,snapshot


def compare_descriptors(run,rule,observed=None):
    if observed is None:observed={leaf:descriptor(plain(run)/relative(leaf)) for leaf in rule['descriptors']}
    need(type(observed) is dict and set(observed)==set(rule['descriptors']),'exact observed reference leaves required')
    mismatched=[leaf for leaf,d in observed.items() if d!=normalized(rule['descriptors'][leaf])]
    return dict(pass_=not mismatched,observed=observed,mismatched=mismatched,original_manifest_sha256=rule['manifest_sha256'],original_raw_outputs_reread=False,table_headers_included=True)


def classify_relations(reference_pass,primary_pass=None,secondary_pass=None):
    need(type(reference_pass) is bool and (primary_pass is None or type(primary_pass) is bool) and (secondary_pass is None or type(secondary_pass) is bool),'invalid relation verdict')
    if not reference_pass:return 'reference_replay_unresolved'
    if primary_pass is None:return 'failure_or_incomplete'
    if primary_pass:return 'unchanged_rebuild_reproduces_old_reference'
    return 'unchanged_rebuild_matches_failed_probe' if secondary_pass else 'unchanged_rebuild_matches_neither'


def admission(deadline,required):
    need(type(deadline) in (int,float) and math.isfinite(deadline) and type(required) is int and required>0,'invalid admission clock')
    need(deadline-time.monotonic()>required,'insufficient shared reservation')


def _native_run(H,s,state,root,out,name,binary,binary_desc,deadline):
    need(name in NAMES and out==root/relative(s['output']),'fixed canonical replay case required')
    run=H._dipp_prepare_run(out,name,state['providers']['compatibility'],None,s)
    post=dict(schema=s['result_schema'],case=name,pass_=False,program_complete=False,notes=[],primary=None,secondary=None,scientific_verdict='not_assessed',production_adoption=False)
    try:
        mode=run/'partition_probe.mode';need(not mode.exists() and not mode.is_symlink() and not (run/'dt_adjust').exists() and not (run/'dt_adjust').is_symlink(),'test mode/dt adjustment forbidden')
        rule=s['compatibility'];immutable={}
        need({p.name for p in (run/'ic').iterdir()}==set(s['fields']),'exact IC8 required')
        for leaf,d in rule['ic_descriptors'].items():need(descriptor(run/'ic'/leaf)==normalized(d) and descriptor(run/'restart'/leaf)==normalized(d),'fresh seed differs')
        for leaf in ['calliope.in','calliope_run.in','original_case.json']+[str(PurePosixPath('ic')/f) for f in s['fields']]:immutable[leaf]=descriptor(run/leaf)
        cj=strict_json(run/'original_case.json')
        need(cj['N']==64 and cj['nstep']==128 and cj['reg_on'] is False and cj['forcing'] is False and cj['density_diffusion_form']=='split_D','fixed original replay case differs')
        need(immutable['calliope.in']==normalized(rule['calliope_in']) and immutable['calliope_run.in']==immutable['calliope.in'],'original executed input differs')
        need(descriptor(binary)==binary_desc and os.access(binary,os.X_OK),'selected executable changed/not executable')
        admission(deadline,460 if name==NAMES[0] else 260)
        attempt=dict(ordinal=len(state['native_attempts'])+1,name=name,advanced_steps_max=128,binary=dict(path=str(binary),**binary_desc),retry=False)
        write_json(run/'attempt.json',attempt);state['native_attempts'].append(attempt)
        result=H._dipp_run(H._dipp_native(binary),run,run/'calliope.out.std',60,200,deadline,root,s['selected_design']['resource'])
        post['process']=result
        text=(run/'calliope.out.std').read_text(errors='replace');need(re.findall(r'^\s*# of steps advanced\s+(\d+)\s*$',text,re.M)==['128'],'normal exact128 steps not established')
        need(all(descriptor(run/leaf)==d for leaf,d in immutable.items()),'immutable native input changed')
        primary=compare_descriptors(run,rule);secondary=compare_descriptors(run,s['failed_probe_reference'],primary['observed']) if name==NAMES[1] else None
        observed_sha={leaf:d['sha256'] for leaf,d in primary['observed'].items()}
        observed_sha.update({leaf:descriptor(run/relative(leaf))['sha256'] for leaf in ['calliope.out.std','calliope.out.std.process.json','attempt.json','calliope_run.in']})
        post.update(normal_native_steps=128,primary=primary,secondary=secondary,immutable_input=immutable,observed_sha256=observed_sha)
        # One observed vector serves both references and the clock gate; no raw decoding.
        need(primary['observed']['restart/time.dat']==normalized(rule['descriptors']['restart/time.dat']),'native terminal clock descriptor differs')
        post.update(program_complete=True,pass_=primary['pass_'])
    except (Exception,SystemExit,KeyboardInterrupt) as error:
        post['notes'].append(dict(type=type(error).__name__,message=str(error)[:240]));post['pass_']=False
        process_path=run/'calliope.out.std.process.json'
        if process_path.is_file():
            try:post['process']=strict_json(process_path)
            except (ValueError,OSError) as detail_error:post['notes'].append(dict(type=type(detail_error).__name__,message='process metadata unavailable'))
        write_json(run/POSTCHECK,post);state['postchecks'][name]=post;raise
    write_json(run/POSTCHECK,post);state['postchecks'][name]=post
    return post


def _build(H,s,state,root,audit,deadline):
    admission(deadline,380)
    work=root/'build_density_rebuild_control';need(not work.exists(),'fresh exclusive build directory required');work.mkdir();state['work']=work
    compiled=state['compiled'];origin=plain(s['compiled_authority']['root'])
    for leaf,pin in compiled.items():
        target=work/relative(leaf);target.parent.mkdir(parents=True,exist_ok=True);copy_new(origin/relative(leaf),target);need(descriptor(target)['sha256']==pin,'untransformed source copy differs');state['copied'][leaf]=pin
    state['copied']=dict(compiled);write_json(audit/'copied_source_before.json',compiled)
    need(len(compiled)==332 and all(descriptor(work/relative(n))['sha256']==pin for n,pin in compiled.items()),'exact unchanged332 required')
    (work/'arch').mkdir(exist_ok=True);copy_new(s['dependencies']['arch']['resolved_path'],work/'arch/tsubame.in');need(descriptor(work/'arch/tsubame.in')==normalized(s['dependencies']['arch']),'separately copied architecture differs')
    state['copied_dependencies']={'arch/tsubame.in':normalized(s['dependencies']['arch'])}
    write_json(audit/'copied_dependencies.json',state['copied_dependencies'])
    for option in ('--version','--showme','--showme:command'):
        log=audit/('compiler_'+option.replace('-','').replace(':','_')+'.log')
        H._dipp_run([s['compiler']['mpif90'],option],work,log,15,200,deadline,root,s['selected_design']['resource'])
        original=next(x['stdout'] for x in state['built']['compiler'] if x['argv'][-1]==option)
        need(log.read_text()==original,'compiler identity differs')
    variables=s['compiler']['make_argv'][2:];need(s['compiler']['make_argv'][:2]==['/usr/bin/make','-j1'],'serial fixed make argv required')
    shown=audit/'make_variables.log';H._dipp_run(['/usr/bin/make','-s','--no-print-directory','-C','src',*variables,'print'],work,shown,15,200,deadline,root,s['selected_design']['resource'])
    values=dict(line.split(' = ',1) for line in shown.read_text().splitlines() if ' = ' in line);old=dict(line.split(' = ',1) for line in state['built']['effective_make_variables']['stdout'].splitlines() if ' = ' in line)
    need(values==old and shlex.split(values['F90FLAGS'])==s['compiler']['flags'],'effective make/link/flags differ')
    admission(deadline,380)
    state['build_attempts']=1;write_json(audit/'build_attempt.json',dict(ordinal=1,retry=False,source_transformations=0,source_files=332))
    result=H._dipp_run(s['compiler']['make_argv'],work,audit/'build.log',120,200,deadline,root,s['selected_design']['resource'])
    binary=plain(work/'calliope');need(os.access(binary,os.X_OK),'rebuilt binary not executable');binary_desc=descriptor(binary)
    need(all(descriptor(work/relative(n))['sha256']==pin for n,pin in compiled.items()),'source changed during unchanged build')
    write_json(audit/'copied_source_after_build.json',compiled)
    receipt=dict(pass_=True,source_transformations=0,source_files=332,source_manifest_sha256=s['compiled_authority']['source_manifest_sha256'],compile_flags=s['compiler']['flags'],serial=True,result=result,binary=dict(path=str(binary),**binary_desc),original_binary=s['compiled_authority']['binary'],binary_descriptor_equal=binary_desc==normalized(s['compiled_authority']['binary']))
    write_json(audit/'build_receipt.json',receipt);state['new_binary']=binary;state['new_binary_descriptor']=binary_desc;state['binary_descriptor_equal']=receipt['binary_descriptor_equal']
    return binary


def workflow(args):
    s=read_spec();root=compute_guard();resource=s['selected_design']['resource'];start=args.started_monotonic;deadline=args.deadline_monotonic
    need(type(start) in (int,float) and type(deadline) in (int,float) and math.isfinite(start) and math.isfinite(deadline) and deadline-start==540 and 0<=time.monotonic()-start<540,'external workflow clock invalid')
    audit=plain(root/'audit');out=plain(root/relative(s['output']));need(audit.is_dir() and not out.exists(),'fresh canonical output required')
    for actual,wanted in ((args.source_manifest,audit/'source_sha256.json'),(args.approval,audit/'authorization.json'),(args.policy,audit/'official_policy.json')):need(plain(actual)==wanted,'canonical external control path required')
    sources=source_authority(args.source_manifest,args.source_sha256)
    auth=strict_json(args.approval,args.approval_sha256);policy=strict_json(args.policy,args.policy_sha256)
    expected=dict(approved=True,mode='density_rebuild_control',max_jobs=1,resource='cpu_4',slots=4,hosts=1,h_rt_s=600,workflow_timeout_s=540,points_upper=.002,core_h_upper='2/3',build_attempts_max=1,native_solver_runs_max=2,native_advanced_steps_max=256,component_rhs_budget_evaluations_max=0,nondefault_advanced_steps_max=0,retry=False,resume=False,resource_increase=False,source_commit=args.commit,source_manifest_sha256=args.source_sha256)
    need(re.fullmatch('[0-9a-f]{40}',args.commit) and set(auth)==set(expected) and all(type(auth[k]) is type(v) and auth[k]==v for k,v in expected.items()),'explicit authorization differs')
    need(all(policy.get(k) is True for k in ('pass_','single_actor','serialized_scheduler')) and policy['source_manifest_sha256']==args.source_sha256,'serialized policy binding differs')
    need(all(type(policy.get(k)) is type(expected[k]) and policy[k]==expected[k] for k in ('resource','slots','hosts','h_rt_s','core_h_upper','points_upper')),'policy resource differs')
    need(type(policy['checked_unix']) in (int,float) and 0<=time.time()-policy['checked_unix']<86400,'policy check expired')
    controls={str(plain(p)):pin for p,pin in ((args.source_manifest,args.source_sha256),(args.approval,args.approval_sha256),(args.policy,args.policy_sha256))}
    out.mkdir();state=dict(native_attempts=[],postchecks={},build_attempts=0,copied={},copied_dependencies={});snapshot={};H=None;status=1;error=None;outcome='failure_or_incomplete'
    summary=dict(schema=s['result_schema'],pass_=False,notes=[],reference_replay=None,unchanged_replay=None,source_commit=args.commit,source_manifest_sha256=args.source_sha256,scientific_verdict='not_assessed',production_adoption=False,source_transformations=0,component_evaluations=0,nondefault_alpha_steps=0,primary_A_manifest_sha256=s['compatibility']['manifest_sha256'],secondary_C_manifest_sha256=s['failed_probe_reference']['manifest_sha256'],old_failed_probe_verdict_preserved=True)
    write_json(audit/'job_started.json',dict(job_id=int(os.environ['JOB_ID']),source_commit=args.commit,source_manifest_sha256=args.source_sha256,approval_sha256=args.approval_sha256,policy_sha256=args.policy_sha256,started_monotonic=start,deadline_monotonic=deadline,native_programs_max=2,native_advanced_steps_max=256,build_attempts_max=1))
    old_signals={sig:signal.getsignal(sig) for sig in (signal.SIGTERM,signal.SIGINT)}
    def interrupted(signum,frame):raise SystemExit(128+signum)
    for sig in old_signals:signal.signal(sig,interrupted)
    try:
        H=load_helper();H._dipp_inventory(root,resource)
        compiled,built,providers,snapshot=authenticate_origins(s,H);state.update(compiled=compiled,built=built,providers=providers)
        write_json(audit/'origin_before.json',snapshot);write_json(audit/'runtime_source_before.json',sources)
        need(shutil.disk_usage(root).free>=resource['fresh_free_bytes'],'fresh1GiB required')
        oldbinary=plain(s['compiled_authority']['root'])/relative(s['compiled_authority']['binary']['path']);old_desc=normalized(s['compiled_authority']['binary'])
        reference=_native_run(H,s,state,root,out,NAMES[0],oldbinary,old_desc,deadline)
        summary['reference_replay']=reference;outcome=classify_relations(reference['pass_'])
        need(reference['pass_'] is True,'reference_replay_unresolved; build/new replay not attempted')
        binary=_build(H,s,state,root,audit,deadline)
        primary=_native_run(H,s,state,root,out,NAMES[1],binary,state['new_binary_descriptor'],deadline)
        summary['unchanged_replay']=primary;outcome=classify_relations(True,primary['primary']['pass_'],primary['secondary']['pass_'])
        need(primary['pass_'] is True,'primary rebuild replay failed; secondary cannot rescue')
        status=0
    except (Exception,SystemExit,KeyboardInterrupt) as exc:
        error=dict(type=type(exc).__name__,message=str(exc)[:240]);summary['notes'].append(error)
    finally:
        for sig,handler in old_signals.items():signal.signal(sig,handler)
    origin_after=H._dipp_snapshot_ok(snapshot) if H is not None and snapshot else dict(pass_=False,reason='authentication not completed')
    changed=[];runtime_after={}
    for n,pin in sources.items():
        try:current=descriptor(root/relative(n))['sha256']
        except (OSError,ValueError):current=None
        runtime_after[n]=current
        if current!=pin:changed.append(n)
    copied_after={};copied_changed=[]
    for n,pin in state['copied'].items():
        try:current=descriptor(state['work']/relative(n))['sha256']
        except (OSError,ValueError):current=None
        copied_after[n]=current
        if current!=pin:copied_changed.append(n)
    dep_changed=[]
    for n,d in state['copied_dependencies'].items():
        try:same=descriptor(state['work']/relative(n))==d
        except (OSError,ValueError):same=False
        if not same:dep_changed.append(n)
    control_changed=[]
    for n,pin in controls.items():
        try:same=descriptor(n)['sha256']==pin
        except (OSError,ValueError):same=False
        if not same:control_changed.append(n)
    new_binary_unchanged=None
    if 'new_binary' in state:
        try:new_binary_unchanged=descriptor(state['new_binary'])==state['new_binary_descriptor']
        except (OSError,ValueError):new_binary_unchanged=False
    write_json(audit/'runtime_source_after.json',runtime_after)
    if state['copied']:write_json(audit/'copied_source_after.json',copied_after)
    write_json(audit/'origin_after.json',origin_after)
    try:inventory=H._dipp_inventory(root,resource) if H is not None else dict(pass_=False)
    except (OSError,ValueError) as exc:inventory=dict(pass_=False,error=str(exc)[:180]);status=1
    decision=time.monotonic();within=decision<deadline-1.
    protection=dict(runtime_sources_unchanged=not changed,copied_sources_unchanged=not copied_changed,copied_dependencies_unchanged=not dep_changed,external_controls_unchanged=not control_changed,origin_selected_leaves_unchanged=origin_after['pass_'],new_binary_unchanged=new_binary_unchanged)
    status=status if all(v is True for k,v in protection.items() if k!='new_binary_unchanged') and new_binary_unchanged is not False and within else 1
    summary.update(pass_=status==0,outcome=outcome,postchecks=state['postchecks'],native_attempts=state['native_attempts'],build_attempts=state['build_attempts'],copied_source_count=len(state['copied']),source_copy_completed=len(state['copied'])==332,native_programs=len(state['native_attempts']),unattempted_cases=list(NAMES[len(state['native_attempts']):]),native_advanced_steps_max=128*len(state['native_attempts']),binary_descriptor_equal=state.get('binary_descriptor_equal'),within_workflow_deadline=within,**protection)
    terminal=dict(status=status,error=error,outcome=outcome,source_commit=args.commit,source_manifest_sha256=args.source_sha256,native_programs=len(state['native_attempts']),native_solver_runs=len(state['native_attempts']),native_attempted_cases=[x['name'] for x in state['native_attempts']],unattempted_cases=list(NAMES[len(state['native_attempts']):]),native_advanced_steps_max=128*len(state['native_attempts']),build_attempts=state['build_attempts'],copied_source_count=len(state['copied']),source_copy_completed=len(state['copied'])==332,source_transformations=0,component_evaluations=0,nondefault_alpha_steps=0,changed_runtime_sources=changed,changed_copied_sources=copied_changed,changed_copied_dependencies=dep_changed,changed_external_controls=control_changed,within_workflow_deadline=within,final_publication_margin_s=1.,deadline_scope='Decision sample before final two JSON writes; not a filesystem write-latency bound',workflow_elapsed_s=decision-start,inventory=inventory,qsub_calls=0,retry=False,resume=False,resource_increase=False,scientific_verdict='not_assessed',production_adoption=False,**protection)
    write_json(out/SUMMARY,summary);write_json(audit/'workflow_exit.json',terminal)
    return terminal


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True);w=sub.add_parser('workflow')
    for key in ('source-manifest','approval','policy'):w.add_argument('--'+key,type=Path,required=True)
    for key in ('source-sha256','approval-sha256','policy-sha256','commit'):w.add_argument('--'+key,required=True)
    for key in ('started-monotonic','deadline-monotonic'):w.add_argument('--'+key,type=float,required=True)
    args=p.parse_args(argv);result=workflow(args);print(json.dumps(dict(status=result['status'],outcome=result['outcome'],scientific_verdict='not_assessed'),allow_nan=False));return result['status']
if __name__=='__main__':raise SystemExit(main())
