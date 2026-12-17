"""Fixed inline IF partition component pilot; byte/metadata comparisons only.

Only authenticated source-text transformations are used; no numerical Python or scientific decoder. All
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
SPEC=HERE/'density_if_inline_probe_spec.json'
SPEC_SHA256='7eac07a0bbdc446f217e656fcadd52d54adb578cc3a0b760d5bc9532b950a54c'
SUMMARY='summary_density_if_inline_probe.json'
POSTCHECK='postcheck_density_if_inline_probe.json'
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
    need(len(previous)==384 and s['previous_runtime_source_count']==384 and s['runtime_source_count']==388 and len(sources)==388,'fixed384+4 runtime388 required')
    need(not set(previous)&set(s['new_exact_paths']) and set(sources)==set(previous)|set(s['new_exact_paths']),'source partition differs')
    need(all(sources[n]==h for n,h in previous.items()),'frozen previous384 changed')
    for n,h in sources.items():
        relative(n);need(type(h) is str and re.fullmatch('[0-9a-f]{64}',h) and Path(n).suffix.lower() not in ('.o','.mod','.a') and Path(n).name!='calliope','invalid runtime source leaf')
        need(descriptor(ROOT/n)['sha256']==h,'runtime source bytes changed')
    return sources



def load_helpers():
    compute_guard();s=read_spec();modules=[]
    for key,name in (('helper','_inline_frozen_H'),('source_helper','_inline_frozen_G')):
        path=plain(ROOT/relative(s[key]['path']));need(descriptor(path)['sha256']==s[key]['sha256'],'immutable helper changed')
        sp=importlib.util.spec_from_file_location(name,path);module=importlib.util.module_from_spec(sp);sp.loader.exec_module(module);modules.append(module)
    return tuple(modules)


def authenticate_origins(s,H,G):
    """Explicit new spec argument; no frozen module/global override."""
    need(set(s['fixture_authorities'])==set(NAMES[1:]),'exact four component authorities required')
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
    need(len(c['selected_records'])==9,'exact nine C metadata/log records required')
    G.validate_C_source_records(compiled,strict_json(selected[c['source_before']]),strict_json(selected[c['source_after']]),strict_json(selected[c['transform_receipt']]),mf,s)
    return compiled,built,providers,snapshot

def compare_descriptors(run,rule,observed=None):
    if observed is None:observed={leaf:descriptor(plain(run)/relative(leaf)) for leaf in rule['descriptors']}
    need(type(observed) is dict and set(observed)==set(rule['descriptors']),'exact observed reference leaves required')
    mismatched=[leaf for leaf,d in observed.items() if d!=normalized(rule['descriptors'][leaf])]
    return dict(pass_=not mismatched,observed=observed,mismatched=mismatched,original_manifest_sha256=rule['manifest_sha256'],original_raw_outputs_reread=False,table_headers_included=True)

def make_inline_sources(mapping,H,G,s):
    """Pure source composition: frozen C/Q, then7 solve+1 probe inline sites."""
    Q=G.make_candidate_sources(mapping,H,s);c=s['inline_source_contract'];advance='src/model/SRMHD_COMP_ISOTH/advance.F90'
    need({n:hashlib.sha256(b).hexdigest() for n,b in Q.items()}==s['source_contract']['candidate_Q_sources'],'intermediate Q332 differs')
    q=Q[advance];begin=b'  subroutine solve\n';end=b'  end subroutine solve\n'
    need(q.count(begin)==q.count(end)==1,'unique Q solve boundary required');a=q.index(begin);z=q.index(end)+len(end);solve=q[a:z]
    pattern=re.compile(rb'(?m)^( {12})call get_imp_terms_tintg\((imp[0-3]\(n\)),[^\n]*\n +dcoef\(n\), dcoef_h\(n\), dcoef_exp\(n\)\)\n')
    hits=[]
    def insert(m):
        call=m.group(0);scale=m.group(1)+b'if(n == ilnD .and. ifp_alpha /= 1.d0) '+m.group(2)+b' = ifp_alpha*'+m.group(2)+b'\n'
        hits.append(dict(target=m.group(2).decode(),original_call=call.decode(),addition=scale.decode()));return call+scale
    inline=pattern.sub(insert,solve);need(hits==c['inline_solve_sites'] and len(hits)==7,'exact seven solve inline sites required')
    payload=q[:a]+inline+q[z:];replace=c['component_replacement'];oldcall=replace['old'].encode();newcall=replace['new'].encode();scale=replace['inline'].encode()
    need(payload.count(oldcall)==1,'exact component actualIF site required');payload=payload.replace(oldcall,newcall+scale,1)
    need(b'call ifp_get_imp(' not in payload,'active wrapper IF call remains')
    inverse=payload.replace(newcall+scale,oldcall)
    for hit in hits:inverse=inverse.replace((hit['original_call']+hit['addition']).encode(),hit['original_call'].encode())
    need(inverse==q,'inline inverse did not restore complete Q advance')
    result=dict(Q);result[advance]=payload
    need({n for n in result if result[n]!=Q[n]}=={advance} and len(result)==332,'inline changed other Q source leaves')
    need({n:hashlib.sha256(b).hexdigest() for n,b in result.items()}==c['inline_sources'],'inline332 source contract differs')
    return result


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


def _build(H,G,s,state,root,audit,deadline):
    admission(deadline,500);work=root/'build_density_if_inline_probe';need(not work.exists(),'fresh exclusive build required');work.mkdir();state['work']=work
    compiled=state['compiled'];origin=plain(s['compiled_authority']['root']);original={n:plain(origin/relative(n)).read_bytes() for n in compiled}
    candidate=make_inline_sources(original,H,G,s);expected=s['inline_source_contract']['inline_sources']
    state['source_transformations']=2;state['inline_scaling_sites']=8
    for name,mapping in [('original_source_before.json',compiled),('full_C_source_map.json',s['source_contract']['full_C_sources']),('Q_source_map.json',s['source_contract']['candidate_Q_sources'])]:write_json(audit/name,mapping)
    for n,pin in expected.items():
        target=plain(work/relative(n));target.parent.mkdir(parents=True,exist_ok=True)
        with target.open('xb') as f:f.write(candidate[n])
        need(descriptor(target)['sha256']==pin,'inline source copy differs');state['copied'][n]=pin
    write_json(audit/'copied_source_before.json',expected)
    write_json(audit/'source_transform_receipt.json',dict(pass_=True,source_files=332,source_transformations=2,inline_solve_sites=7,inline_component_sites=1,active_adapter_calls=0,source_changes_vs_Q=1,source_contract_sha256=s['source_contract_sha256'],inline_source_contract_sha256=s['inline_source_contract_sha256'],original_sources=compiled,full_C_sources=s['source_contract']['full_C_sources'],Q_sources=s['source_contract']['candidate_Q_sources'],inline_sources=expected,helpers=dict(H=s['helper']['sha256'],G=s['source_helper']['sha256'])))
    (work/'arch').mkdir(exist_ok=True);copy_new(s['dependencies']['arch']['resolved_path'],work/'arch/tsubame.in');need(descriptor(work/'arch/tsubame.in')==normalized(s['dependencies']['arch']),'copied architecture differs')
    state['copied_dependencies']={'arch/tsubame.in':normalized(s['dependencies']['arch'])};write_json(audit/'copied_dependencies.json',state['copied_dependencies'])
    for option in ('--version','--showme','--showme:command'):
        log=audit/('compiler_'+option.replace('-','').replace(':','_')+'.log');H._dipp_run([s['compiler']['mpif90'],option],work,log,15,200,deadline,root,s['selected_design']['resource'])
        need(log.read_text()==next(x['stdout'] for x in state['built']['compiler'] if x['argv'][-1]==option),'compiler identity differs')
    variables=s['compiler']['make_argv'][2:];need(s['compiler']['make_argv'][:2]==['/usr/bin/make','-j1'],'serial fixed make required')
    shown=audit/'make_variables.log';H._dipp_run(['/usr/bin/make','-s','--no-print-directory','-C','src',*variables,'print'],work,shown,15,200,deadline,root,s['selected_design']['resource'])
    vals=lambda t:dict(line.split(' = ',1) for line in t.splitlines() if ' = ' in line)
    need(vals(shown.read_text())==vals(state['built']['effective_make_variables']['stdout']) and shlex.split(vals(shown.read_text())['F90FLAGS'])==s['compiler']['flags'],'effective make/flags/link variables differ')
    admission(deadline,500);state['build_attempts']=1;write_json(audit/'build_attempt.json',dict(ordinal=1,retry=False,source_files=332,source_transformations=2,inline_scaling_sites=8))
    result=H._dipp_run(s['compiler']['make_argv'],work,audit/'build.log',120,380,deadline,root,s['selected_design']['resource']);binary=plain(work/'calliope');need(os.access(binary,os.X_OK),'inline binary not executable');desc=descriptor(binary)
    need(all(descriptor(work/relative(n))['sha256']==pin for n,pin in expected.items()),'inline source changed during build');write_json(audit/'copied_source_after_build.json',expected)
    receipt=dict(pass_=True,source_files=332,source_transformations=2,inline_scaling_sites=8,source_manifest_sha256=s['compiled_authority']['source_manifest_sha256'],source_manifest_role='Original332 input authority; copied inline332 separately authenticated',inline_source_contract_sha256=s['inline_source_contract_sha256'],copied_source_manifest='audit/copied_source_before.json',compile_flags=s['compiler']['flags'],serial=True,result=result,binary=dict(path=str(binary),**desc),binary_descriptor_equal=desc==normalized(s['compiled_authority']['binary']))
    write_json(audit/'build_receipt.json',receipt);state.update(new_binary=binary,new_binary_descriptor=desc,binary_descriptor_equal=receipt['binary_descriptor_equal']);return binary


def workflow(args):
    s=read_spec();root=compute_guard();resource=s['selected_design']['resource'];start=args.started_monotonic;deadline=args.deadline_monotonic
    need(type(start) in (int,float) and type(deadline) in (int,float) and math.isfinite(start) and math.isfinite(deadline) and deadline-start==540 and 0<=time.monotonic()-start<540,'external workflow clock invalid')
    audit=plain(root/'audit');out=plain(root/relative(s['output']));need(audit.is_dir() and not out.exists(),'fresh canonical output required')
    for a,w in ((args.source_manifest,audit/'source_sha256.json'),(args.approval,audit/'authorization.json'),(args.policy,audit/'official_policy.json')):need(plain(a)==w,'canonical authority path required')
    sources=source_authority(args.source_manifest,args.source_sha256);auth=strict_json(args.approval,args.approval_sha256);policy=strict_json(args.policy,args.policy_sha256)
    expected=dict(approved=True,mode='density_if_inline_probe',max_jobs=1,resource='cpu_4',slots=4,hosts=1,h_rt_s=600,workflow_timeout_s=540,points_upper=.002,core_h_upper='2/3',build_attempts_max=1,native_solver_runs_max=5,native_advanced_steps_max=128,component_rhs_budget_evaluations_max=12,nondefault_advanced_steps_max=0,retry=False,resume=False,resource_increase=False,source_commit=args.commit,source_manifest_sha256=args.source_sha256)
    need(re.fullmatch('[0-9a-f]{40}',args.commit) and set(auth)==set(expected) and all(type(auth[k]) is type(v) and auth[k]==v for k,v in expected.items()),'exact matching approval required')
    need(all(policy.get(k) is True for k in ('pass_','single_actor','serialized_scheduler')) and policy['source_manifest_sha256']==args.source_sha256,'serialized matching policy required')
    need(all(type(policy.get(k)) is type(expected[k]) and policy[k]==expected[k] for k in ('resource','slots','hosts','h_rt_s','points_upper','core_h_upper')) and type(policy['checked_unix']) in (int,float) and 0<=time.time()-policy['checked_unix']<86400,'policy resource/age differs')
    controls={str(plain(path)):pin for path,pin in ((args.source_manifest,args.source_sha256),(args.approval,args.approval_sha256),(args.policy,args.policy_sha256))}
    out.mkdir();state=dict(native_attempts=[],postchecks={},completed_fixtures=[],build_attempts=0,copied={},copied_dependencies={},source_transformations=0,inline_scaling_sites=0);snapshot={};H=G=None;status=1;error=None;outcome='failure_or_incomplete';phase='authenticate'
    write_json(audit/'job_started.json',dict(job_id=int(os.environ['JOB_ID']),source_commit=args.commit,source_manifest_sha256=args.source_sha256,approval_sha256=args.approval_sha256,policy_sha256=args.policy_sha256,started_monotonic=start,deadline_monotonic=deadline,native_programs_max=5,native_advanced_steps_max=128,component_evaluations_max=12,build_attempts_max=1,current_original_replay=False))
    handlers={sig:signal.getsignal(sig) for sig in (signal.SIGTERM,signal.SIGINT)}
    def interrupted(signum,frame):raise SystemExit(128+signum)
    for sig in handlers:signal.signal(sig,interrupted)
    compatibility=None
    try:
        H,G=load_helpers();H._dipp_inventory(root,resource);compiled,built,providers,snapshot=authenticate_origins(s,H,G);state.update(compiled=compiled,built=built,providers=providers)
        write_json(audit/'origin_before.json',snapshot);write_json(audit/'runtime_source_before.json',sources);need(shutil.disk_usage(root).free>=resource['fresh_free_bytes'],'fresh1GiB required')
        phase='build';binary=_build(H,G,s,state,root,audit,deadline)
        phase='compatibility';compatibility=compatibility_run(H,s,state,root,out,binary,state['new_binary_descriptor'],deadline)
        if not compatibility['pass_']:outcome='default_compatibility_unresolved'
        need(compatibility['pass_'] is True,'default A11 compatibility unresolved; components NOT_ATTEMPTED')
        phase='component'
        for enum,fixture in enumerate(s['selected_design']['fixtures'],1):component_run(H,s,state,root,out,binary,state['new_binary_descriptor'],deadline,enum,fixture)
        need(len(state['completed_fixtures'])==4,'all four fixed fixtures required');outcome='inline_component_gates_passed';status=0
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
    copied_after={};copy_changed=[]
    for n,pin in state['copied'].items():
        try:value=descriptor(state['work']/relative(n))['sha256']
        except (OSError,ValueError):value=None
        copied_after[n]=value
        if value!=pin:copy_changed.append(n)
    dependency_changed=[]
    for n,d in state['copied_dependencies'].items():
        try:same=descriptor(state['work']/relative(n))==d
        except (OSError,ValueError):same=False
        if not same:dependency_changed.append(n)
    control_changed=[]
    for path,pin in controls.items():
        try:same=descriptor(path)['sha256']==pin
        except (OSError,ValueError):same=False
        if not same:control_changed.append(path)
    binary_same=None
    if 'new_binary' in state:
        try:binary_same=descriptor(state['new_binary'])==state['new_binary_descriptor']
        except (OSError,ValueError):binary_same=False
    write_json(audit/'runtime_source_after.json',runtime_after)
    if state['copied']:write_json(audit/'copied_source_after.json',copied_after)
    try:inventory=H._dipp_inventory(root,resource) if H is not None else dict(pass_=False)
    except (OSError,ValueError) as exc:inventory=dict(pass_=False,error=str(exc)[:180]);status=1
    decision=time.monotonic();within=decision<deadline-1.
    protection=dict(runtime_sources_unchanged=not changed,copied_sources_unchanged=not copy_changed,copied_dependencies_unchanged=not dependency_changed,external_controls_unchanged=not control_changed,origin_selected_leaves_unchanged=origin_after['pass_'],new_binary_unchanged=binary_same)
    status=status if all(x is True for k,x in protection.items() if k!='new_binary_unchanged') and binary_same is not False and within else 1
    if status!=0 and outcome=='inline_component_gates_passed':
        outcome='integrity_or_deadline_failure'
        if error is None:error=dict(type='PostconditionFailure',message='Final source/dependency/control/binary/inventory/deadline verification did not pass')
    attempts=state['native_attempts'];component_attempts=sum(x['mode'] is not None for x in attempts);attempted=[x['name'] for x in attempts]
    common=dict(pass_=status==0,outcome=outcome,source_commit=args.commit,source_manifest_sha256=args.source_sha256,native_programs=len(attempts),native_attempted_cases=attempted,unattempted_cases=[n for n in NAMES if n not in attempted],native_advanced_steps_max=sum(x['advanced_steps_max'] for x in attempts),nondefault_advanced_steps=0,component_programs_attempted=component_attempts,component_probes_completed=len(state['completed_fixtures']),component_evaluations_established=3*len(state['completed_fixtures']),component_evaluations_max=3*component_attempts,unvalidated_component_evaluations='NOT_ESTABLISHED' if component_attempts!=len(state['completed_fixtures']) else None,build_attempts=state['build_attempts'],source_transformations=state['source_transformations'],inline_scaling_sites=state['inline_scaling_sites'],planned_source_transformations=2,inline_scaling_sites_max=8,copied_source_count=len(state['copied']),source_copy_completed=len(state['copied'])==332,current_original_replay=False,within_workflow_deadline=within,scientific_verdict='not_assessed',production_adoption=False,**protection)
    summary=dict(schema=s['result_schema'],compatibility=compatibility,postchecks=state['postchecks'],native_attempts=attempts,completed_fixtures=state['completed_fixtures'],binary_descriptor_equal=state.get('binary_descriptor_equal'),notes=[] if error is None else [error],old_failed_C_verdict_preserved=True,**common)
    terminal=dict(status=status,error=error,phase=phase,native_solver_runs=len(attempts),changed_runtime_sources=changed,changed_copied_sources=copy_changed,changed_copied_dependencies=dependency_changed,changed_external_controls=control_changed,workflow_elapsed_s=decision-start,inventory=inventory,final_publication_margin_s=1.,deadline_scope='Decision sample before final two JSON writes; not a filesystem write-latency bound',retry=False,resume=False,resource_increase=False,qsub_calls=0,**common)
    write_json(out/SUMMARY,summary);write_json(audit/'workflow_exit.json',terminal);return terminal


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True);w=sub.add_parser('workflow')
    for key in ('source-manifest','approval','policy'):w.add_argument('--'+key,type=Path,required=True)
    for key in ('source-sha256','approval-sha256','policy-sha256','commit'):w.add_argument('--'+key,required=True)
    for key in ('started-monotonic','deadline-monotonic'):w.add_argument('--'+key,type=float,required=True)
    args=p.parse_args(argv);result=workflow(args);print(json.dumps({k:result[k] for k in ('status','outcome','native_programs','component_evaluations_max','scientific_verdict')},allow_nan=False));return result['status']
if __name__=='__main__':raise SystemExit(main())
