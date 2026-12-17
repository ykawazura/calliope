#!/usr/bin/env python3
"""Supplemental, provenance-bound review; no solver/compiler/scheduler launch.

Original failed decisions and files remain immutable. A frozen original driver
authenticates its original inputs. The current read-only output checker sees
only a dt_reg metadata correction. New native work is limited to three copied
rejection inputs, launched by the separately authorized job wrapper.
"""
import argparse
import copy
import functools
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path, PurePosixPath
import platform
import shutil
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
SPEC=HERE/'density_split_review_spec.json'
SPEC_SHA256='1b586250c77a78fadc420d3c1c03eb948d5da61c985ee8dd83cf5052c3732224'
SCHEMA='srmhd-density-split-review-input-v1'
RUN_SCHEMA='srmhd-density-split-review-result-v1'
CASEFILE='cases_density_split_review.txt'
CONTEXT='review_context.json'
POSTCHECK='postcheck_density_split_review.json'
SUMMARY='summary_density_split_review.json'
FIELDS=('lnD','sx','sy','sz','bx','by','bz')
INPUTS={'case.json','calliope.in','nproc','exe','ic/time.dat'}|{'ic/'+n+'.dat' for n in FIELDS}
ROOT_FILES={'runtime_source_manifest.json','origin_manifest.json','original_RJD_postcheck.json',
            'original20_passes.json','correction_receipts.json','rjd_revalidation.json',CASEFILE}


def need(ok,message):
    if not ok:
        raise ValueError(message)


def plain(path):
    p=Path(os.path.abspath(path))
    need(not any(q.is_symlink() for q in (p,*p.parents)),'aliased path')
    return p


def relative(name):
    need(type(name) is str and bool(name),'relative path required')
    p=PurePosixPath(name)
    need(bool(p.parts) and not p.is_absolute() and p.as_posix()==name and '..' not in p.parts and '\\' not in name,'unsafe relative path')
    return p


def safe(root,name):
    p=plain(plain(root)/relative(name));need(p.is_file(),'missing regular artifact')
    return p


def descriptor(path):
    p=plain(path);need(p.is_file(),'regular file required')
    b=p.read_bytes()
    return dict(size_bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),md5=hashlib.md5(b).hexdigest())


def strict_json(path):
    def pairs(items):
        result={}
        for k,v in items:
            need(k not in result,'duplicate JSON key');result[k]=v
        return result
    def bad(value):
        raise ValueError('nonfinite JSON')
    return json.loads(plain(path).read_text(),object_pairs_hook=pairs,parse_constant=bad)


def is_sha(value):
    return type(value) is str and len(value)==64 and all(c in '0123456789abcdef' for c in value)


def pinned(path,pin):
    need(is_sha(pin),'invalid external SHA256')
    need(descriptor(path)['sha256']==pin,'external SHA256 differs')
    return strict_json(path)


def write_new(path,text):
    with plain(path).open('x') as handle:handle.write(text)


def write_json(path,data):
    write_new(path,json.dumps(data,indent=2,sort_keys=True,allow_nan=False)+'\n')


def read_spec():
    return pinned(SPEC,SPEC_SHA256)


def case_names():
    return list(read_spec()['case_names'])


def locations(runs=None,run=None,context=None,origin_manifest=None):
    s=read_spec();wanted=plain(ROOT/s['output'])
    if runs is not None:need(plain(runs)==wanted,'noncanonical supplemental output root')
    if run is not None:
        p=plain(run);need(p.parent==wanted and p.name in case_names(),'noncanonical supplemental case output')
    if context is not None:need(plain(context)==wanted/CONTEXT,'noncanonical supplemental context')
    if origin_manifest is not None:
        need(plain(origin_manifest)==Path(s['origin_root'])/s['origin_manifest'],'wrong origin manifest location')
    return wanted


def compute_guard(environ=None,system=None,isolated=None,no_bytecode=None,root=None,cwd=None):
    e=os.environ if environ is None else environ;s=read_spec()
    need((sys.flags.isolated if isolated is None else isolated)==1 and
         bool(sys.dont_write_bytecode if no_bytecode is None else no_bytecode),'compute requires -I -B')
    actual=plain(ROOT if root is None else root)
    need((platform.system() if system is None else system)=='Linux' and str(actual)==s['remote_root'] and
         plain(Path.cwd() if cwd is None else cwd)==actual,'exact dedicated review compute root required')
    need(e.get('NSLOTS')=='4' and e.get('NHOSTS')=='1' and
         bool(e.get('JOB_ID','')) and e['JOB_ID'].isascii() and e['JOB_ID'].isdigit() and
         not e['JOB_ID'].startswith('0'),'allocated four slots and one host required')


def verify_payload(root,files):
    """Only listed leaves are read; later audit artifacts are deliberately ignored."""
    need(type(files) is dict and bool(files),'payload map required')
    for n,wanted in files.items():
        relative(n);need(type(wanted) is dict and set(wanted)=={'size_bytes','md5','sha256'},'payload descriptor differs')
        need(descriptor(safe(root,n))==wanted,'origin listed bytes differ')


def authenticate_origin(path,pin):
    s=read_spec();locations(origin_manifest=path)
    need(pin==s['origin_manifest_sha256'],'fixed origin external pin required')
    d=pinned(path,pin);root=plain(path).parent.parent
    need(d['schema']=='srmhd-density-split-transfer-v1' and d['job_id']==s['origin_job_id'] and
         d['source_manifest_sha256']==s['origin_source_sha256'] and len(d['files'])==1041,'origin manifest authority differs')
    verify_payload(root,d['files'])
    sources=pinned(safe(root,'audit/source_sha256.json'),s['origin_source_sha256'])
    need(type(sources) is dict and len(sources)==332,'origin source authority differs')
    for n,h in sources.items():need(d['files'][n]['sha256']==h,'origin source pool does not match transfer manifest')
    old_false=safe(root,s['origin_false_postcheck'])
    need(descriptor(old_false)['sha256']==s['origin_false_sha256'] and strict_json(old_false)['pass_'] is False,'original false must be retained')
    exit_record=strict_json(safe(root,'audit/workflow_exit.json'))
    need(exit_record['status']==1 and exit_record['sources_unchanged'] is True and
         exit_record['source_commit']==s['origin_commit'],'original failed workflow authority differs')
    need(descriptor(safe(root,s['origin_binary']))['sha256']==s['origin_binary_sha256'],'pinned original new binary differs')
    return root,d,sources


def runtime_authority(path,pin,origin_sources):
    s=read_spec();sources=pinned(path,pin)
    need(type(sources) is dict and set(sources)==set(s['runtime_source_paths']) and len(sources)==336,'exact336 runtime source pool required')
    for n,h in sources.items():
        relative(n);need(is_sha(h) and descriptor(safe(ROOT,n))['sha256']==h,'runtime source bytes differ')
    for n,h in origin_sources.items():
        if n not in s['mutable_prior_paths']:need(sources.get(n)==h,'unapproved prior source change')
    Q=shared();Q.source_authority(path,pin)
    return sources,Q


@functools.lru_cache(maxsize=1)
def shared():
    # This module itself has stdlib-only imports; its scientific imports remain guarded.
    path=HERE/'density_split_native.py'
    spec=importlib.util.spec_from_file_location('_density_split_review_shared',path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module


def frozen_original(root,origin):
    compute_guard();s=read_spec();path=safe(root,s['origin_driver'])
    need(descriptor(path)['sha256']==s['origin_driver_sha256']==origin['files'][s['origin_driver']]['sha256'],'frozen driver differs')
    spec=importlib.util.spec_from_file_location('_density_split_original_88304170',path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module


def only_dt_reg(old,new):
    need(type(old) is dict and type(new) is dict and set(old)==set(new),'canonical metadata key set differs')
    changed={k for k in old if old[k]!=new[k]}
    need(changed=={'dt_reg'},'metadata correction must change dt_reg only')
    need(all(type(d['dt_reg']) in (float,int) and math.isfinite(d['dt_reg']) and d['dt_reg']>0 for d in (old,new)),'invalid corrected bound')


def effective_case(original,expected):
    result=copy.deepcopy(original);result['dt_reg']=expected['dt_reg']
    only_dt_reg(original,result)
    return result


def copy_new(source,target):
    with plain(source).open('rb') as src,plain(target).open('xb') as dst:shutil.copyfileobj(src,dst)
    need(descriptor(source)==descriptor(target),'copied bytes differ')


def prepare(source_manifest,source_sha256,origin_manifest,origin_sha256,out_dir):
    compute_guard();out=locations(runs=out_dir,origin_manifest=origin_manifest)
    need(not out.exists() and out.parent.is_dir(),'new supplemental tree required')
    root,origin,old_sources=authenticate_origin(origin_manifest,origin_sha256)
    sources,Q=runtime_authority(source_manifest,source_sha256,old_sources);Q.compute_guard()
    F=frozen_original(root,origin);s=read_spec();runs=root/s['origin_run_root'];ref=root/s['origin_reference']
    origin_ref_pin=origin['files'][s['origin_reference']]['sha256']
    # This authenticates original metadata, source and binaries with the frozen
    # old verifier; no old globals are changed to make a new root acceptable.
    F.verify_inputs(runs,ref,origin_ref_pin,fresh=False)
    fd,_,_=F.read_manifest(ref,origin_ref_pin)
    names=F.case_names();need(len(names)==24 and names[-3:]==case_names(),'original case order differs')
    corrections=[];effective={};reused=[]
    for name in names:
        only_dt_reg(F.expected_case(name),Q.expected_case(name))
        old=strict_json(safe(runs,name+'/case.json'));new=effective_case(old,Q.expected_case(name));effective[name]=new
        corrections.append(dict(case=name,original_case_sha256=descriptor(safe(runs,name+'/case.json'))['sha256'],
            old_dt_reg=old['dt_reg'],new_dt_reg=new['dt_reg'],only_changed_key='dt_reg',
            definition=s['metadata_correction']['definition'],physical_input_changed=False,tolerances_changed=False))
    for name in names[:20]:
        rel=s['origin_run_root']+'/'+name+'/postcheck_density_split_native.json';post=strict_json(safe(root,rel))
        need(post['case']==name and post['pass_'] is True and post['classification']=='operational_and_implementation_check_only','original20 pass evidence differs')
        reused.append(dict(case=name,origin_path=rel,descriptor=origin['files'][rel],classification=post['classification']))
    active=s['active_case'];original_cj=strict_json(safe(runs,active+'/case.json'));corrected=effective[active]
    C=Q.packages().C
    need(C.render(Q.namelist(original_cj))==C.render(Q.namelist(corrected)),'metadata correction changed physical namelist')
    Q.executed_input(runs/active,original_cj,C);Q.executed_input(runs/active,corrected,C)
    g,u0=F.load_reference(runs/active,original_cj,fd,ref.parent)
    out.mkdir()
    try:
        copy_new(source_manifest,out/'runtime_source_manifest.json');copy_new(origin_manifest,out/'origin_manifest.json')
        copy_new(safe(root,s['origin_false_postcheck']),out/'original_RJD_postcheck.json')
        write_json(out/'original20_passes.json',reused);write_json(out/'correction_receipts.json',corrections)
        actual=Q.check_outputs(runs/active,corrected,g,u0)
        revalidated=dict(schema=RUN_SCHEMA,case=active,pass_=actual['pass_'],classification='corrected_read_only_revalidation',
            original_false_preserved=True,original_case_sha256=descriptor(safe(runs,active+'/case.json'))['sha256'],
            original_postcheck_sha256=s['origin_false_sha256'],metadata_correction=next(c for c in corrections if c['case']==active),
            source_manifest_sha256=source_sha256,helper_result=actual,production_adoption=False)
        write_json(out/'rjd_revalidation.json',revalidated)
        authenticate_origin(origin_manifest,origin_sha256)
        need(actual['pass_'] is True,'corrected read-only RJD revalidation failed; no new native invocation allowed')
        for name in case_names():
            run=out/name;run.mkdir();(run/'ic').mkdir()
            for n in INPUTS:copy_new(safe(runs,name+'/'+n),run/n)
            write_json(run/'effective_case.json',effective[name])
        write_new(out/CASEFILE,'\n'.join(case_names())+'\n')
        snapshot={n:descriptor(safe(out,n)) for n in ROOT_FILES}
        for name in case_names():
            for leaf in INPUTS|{'effective_case.json'}:snapshot[name+'/'+leaf]=descriptor(safe(out,name+'/'+leaf))
        context=dict(schema=SCHEMA,pass_=True,runtime_source_sha256=source_sha256,
            origin_manifest_sha256=origin_sha256,origin_root=str(root),origin_source_sha256=s['origin_source_sha256'],
            origin_commit=s['origin_commit'],origin_reference_sha256=origin_ref_pin,spec_sha256=SPEC_SHA256,
            case_names=case_names(),input_snapshot=snapshot,rjd_revalidation=dict(file='rjd_revalidation.json',
                sha256=descriptor(out/'rjd_revalidation.json')['sha256'],pass_=True),original20_passes=reused,
            frozen_original_inputs_verified=True,frozen_original_driver_sha256=s['origin_driver_sha256'],
            original_workflow_pass=False,production_adoption=False,native_executions=0,build_executions=0)
        write_json(out/CONTEXT,context);pin=descriptor(out/CONTEXT)['sha256']
        verify(out,out/CONTEXT,pin,fresh=True)
        authenticate_origin(origin_manifest,origin_sha256)
        return dict(pass_=True,runs=str(out),context=str(out/CONTEXT),sha256=pin,native_executions=0,build_executions=0,production_adoption=False)
    except Exception as error:
        write_json(out/'prepare_failure.json',dict(pass_=False,error_type=type(error).__name__,
            message=str(error)[:180],partial_outputs_preserved=True,original_workflow_pass=False,production_adoption=False,native_executions=0))
        raise


def read_context(runs,context,pin,fresh=False):
    compute_guard();locations(runs=runs,context=context);runs=plain(runs);d=pinned(context,pin);s=read_spec()
    need(d['schema']==SCHEMA and d['pass_'] is True and d['spec_sha256']==SPEC_SHA256 and d['case_names']==case_names()
         and d['original_workflow_pass'] is False and d['production_adoption'] is False,'supplemental context scope differs')
    need(d['origin_root']==s['origin_root'] and d['origin_manifest_sha256']==s['origin_manifest_sha256'] and
         d['origin_source_sha256']==s['origin_source_sha256'] and d['origin_commit']==s['origin_commit'],'origin context authority differs')
    root,origin,old_sources=authenticate_origin(Path(s['origin_root'])/s['origin_manifest'],d['origin_manifest_sha256'])
    sources,Q=runtime_authority(safe(runs,'runtime_source_manifest.json'),d['runtime_source_sha256'],old_sources);Q.compute_guard()
    need(descriptor(safe(runs,'origin_manifest.json'))['sha256']==s['origin_manifest_sha256'] and
         d['origin_reference_sha256']==origin['files'][s['origin_reference']]['sha256'] and
         d['frozen_original_inputs_verified'] is True and d['frozen_original_driver_sha256']==s['origin_driver_sha256'],'frozen input authentication differs')
    expected=ROOT_FILES|{name+'/'+leaf for name in case_names() for leaf in INPUTS|{'effective_case.json'}}
    need(set(d['input_snapshot'])==expected,'supplemental immutable leaf set differs')
    verify_payload(runs,d['input_snapshot'])
    need((runs/CASEFILE).read_text().splitlines()==case_names(),'supplemental case order differs')
    need({p.name for p in runs.iterdir() if p.is_dir()}==set(case_names()),'supplemental case directory set differs')
    if fresh:need({p.name for p in runs.iterdir()}==ROOT_FILES|{CONTEXT}|set(case_names()),'supplemental root is not fresh')
    revalidated=strict_json(safe(runs,d['rjd_revalidation']['file']))
    need(d['rjd_revalidation']['file']=='rjd_revalidation.json' and d['rjd_revalidation']['pass_'] is True and
         descriptor(runs/'rjd_revalidation.json')['sha256']==d['rjd_revalidation']['sha256'] and
         revalidated['pass_'] is True and revalidated['helper_result']['pass_'] is True and
         revalidated['classification']=='corrected_read_only_revalidation' and revalidated['original_false_preserved'] is True,
         'corrected RJD revalidation evidence differs')
    need(revalidated['case']==s['active_case'] and revalidated['helper_result']['case']==s['active_case'] and
         revalidated['original_postcheck_sha256']==s['origin_false_sha256'] and
         revalidated['source_manifest_sha256']==d['runtime_source_sha256'] and
         revalidated['production_adoption'] is False,'RJD result provenance differs')
    need(descriptor(safe(runs,'original_RJD_postcheck.json'))['sha256']==s['origin_false_sha256'],'preserved original false bytes differ')
    reused=strict_json(safe(runs,'original20_passes.json'))
    original_names=safe(root,s['origin_run_root']+'/cases_density_split_native.txt').read_text().splitlines()
    need(reused==d['original20_passes'] and len(reused)==20 and
         [r['case'] for r in reused]==original_names[:20],'reused pass evidence differs')
    for item in reused:
        need(origin['files'][item['origin_path']]==item['descriptor'],'reused pass source descriptor differs')
        post=strict_json(safe(root,item['origin_path']));need(post['pass_'] is True and post['case']==item['case'] and
             post['classification']=='operational_and_implementation_check_only','original reused pass changed')
    corrections=strict_json(safe(runs,'correction_receipts.json'))
    need([r['case'] for r in corrections]==original_names,'correction receipt order differs')
    for item in corrections:
        name=item['case'];p=safe(root,s['origin_run_root']+'/'+name+'/case.json');old=strict_json(p)
        wanted=dict(case=name,original_case_sha256=descriptor(p)['sha256'],old_dt_reg=old['dt_reg'],
            new_dt_reg=Q.expected_case(name)['dt_reg'],only_changed_key='dt_reg',
            definition=s['metadata_correction']['definition'],physical_input_changed=False,tolerances_changed=False)
        need(item==wanted,'dt_reg-only correction receipt differs')
    need(revalidated['metadata_correction']==next(r for r in corrections if r['case']==s['active_case']),
         'RJD correction receipt differs')
    for name in case_names():
        run=runs/name;original=strict_json(safe(run,'case.json'));effective=strict_json(safe(run,'effective_case.json'))
        only_dt_reg(original,effective)
        need(effective==effective_case(original,Q.expected_case(name)) and effective['case']==name and
             effective['expected_rejection']==name,'effective rejection metadata differs')
        for leaf in INPUTS:
            origin_name=s['origin_run_root']+'/'+name+'/'+leaf
            need(descriptor(safe(run,leaf))==origin['files'][origin_name],'copied original input bytes differ')
        if fresh:need({p.name for p in run.iterdir()}=={'ic','case.json','calliope.in','nproc','exe','effective_case.json'},'rejection case is not fresh')
        need({p.name for p in (run/'ic').iterdir()}=={f+'.dat' for f in FIELDS}|{'time.dat'},'exact eight IC leaves required')
    return d,Q,root,origin


def verify(runs,context,pin,fresh=False):
    read_context(runs,context,pin,fresh)
    return dict(pass_=True,cases=3,fresh=bool(fresh),native_executions=0,original_workflow_pass=False,production_adoption=False)


def execution_evidence(run,cj):
    """Bind the one native attempt and a completed, non-timeout rejection."""
    s=read_spec();attempt=strict_json(safe(run,'attempt.json'));process=strict_json(safe(run,'process_exit.json'))
    expected=Path(s['origin_root'])/s['origin_binary']
    need(cj['exe']==s['origin_binary'] and cj['exe_sha256']==s['origin_binary_sha256'] and
         safe(run,'exe').read_text()==cj['exe']+'\n' and safe(run,'nproc').read_text()=='4\n','declared native executable differs')
    need(attempt['ordinal']==case_names().index(run.name)+1 and attempt['native_runs']==1 and
         attempt['retry'] is False and attempt['expected_rejection'] is True and
         attempt['declared_exe']==cj['exe'] and attempt['resolved_origin_exe']==str(expected) and
         attempt['exe_sha256']==s['origin_binary_sha256'] and
         attempt['input_sha256']==descriptor(safe(run,'calliope.in'))['sha256'],'single original-binary attempt evidence differs')
    status=process['status']
    need(type(status) is int and status!=0 and process['timed_out'] is False and
         type(process['elapsed_s']) in (float,int) and math.isfinite(process['elapsed_s']) and
         process['elapsed_s']>=0,'completed non-timeout rejection process required')
    code=status if status>=0 else 128-status
    need(safe(run,'exit_status').read_text().strip()=='exit '+str(code),'process and native exit status disagree')
    return dict(pass_=True,attempt_sha256=descriptor(run/'attempt.json')['sha256'],
        process_exit_sha256=descriptor(run/'process_exit.json')['sha256'],status=status,
        timed_out=False,resolved_origin_exe=str(expected),exe_sha256=s['origin_binary_sha256'])


def check(run,context,pin):
    compute_guard();locations(run=run,context=context);run=plain(run)
    d,Q,root,origin=read_context(run.parent,context,pin)
    cj=strict_json(safe(run,'effective_case.json'));need(cj['expected_rejection']==run.name,'only rejection output can be checked')
    execution=execution_evidence(run,cj)
    Q.executed_input(run,cj,Q.packages().C)
    actual=Q.check_outputs(run,cj,None,None)
    authenticate_origin(Path(read_spec()['origin_root'])/read_spec()['origin_manifest'],d['origin_manifest_sha256'])
    return dict(schema=RUN_SCHEMA,case=run.name,pass_=actual['pass_'],classification='new_expected_input_rejection',
        helper_result=actual,execution_evidence=execution,context_sha256=pin,origin_manifest_sha256=d['origin_manifest_sha256'],
        original_workflow_pass=False,production_adoption=False,scientific_verdict='not_assessed')


def analyze(runs,context,pin):
    compute_guard();locations(runs=runs,context=context);runs=plain(runs)
    d,Q,root,origin=read_context(runs,context,pin);results=[]
    for name in case_names():
        result=check(runs/name,context,pin);results.append(result)
        if result['pass_'] is not True:
            return dict(schema=RUN_SCHEMA,pass_=False,new_rejections=results,self_convergence_created=False,
                original_workflow_pass=False,production_adoption=False,scientific_verdict='not_assessed')
    rows=Q.self_convergence(root/read_spec()['origin_run_root'])
    need(len(rows)==2 and all(r['classification']=='reported_only' and r['accuracy_gate'] is False for r in rows),'report-only self-convergence scope differs')
    authenticate_origin(Path(read_spec()['origin_root'])/read_spec()['origin_manifest'],d['origin_manifest_sha256'])
    return dict(schema=RUN_SCHEMA,pass_=True,classification='supplemental_only',context_sha256=pin,
        origin_manifest_sha256=d['origin_manifest_sha256'],original20_reused_passes=d['original20_passes'],
        corrected_RJD_revalidation=strict_json(runs/'rjd_revalidation.json'),new_rejections=results,
        self_convergence=rows,self_convergence_created=True,original_workflow_pass=False,
        normal_native_executions=0,new_rejection_native_executions=3,build_executions=0,
        production_adoption=False,scientific_verdict='not_assessed')


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__);sub=parser.add_subparsers(dest='command',required=True)
    prep=sub.add_parser('prepare')
    for n in ('source-manifest','origin-manifest','out-dir'):prep.add_argument('--'+n,type=Path,required=True)
    for n in ('source-sha256','origin-sha256'):prep.add_argument('--'+n,required=True)
    ver=sub.add_parser('verify');ver.add_argument('--runs',type=Path,required=True);ver.add_argument('--fresh',action='store_true')
    chk=sub.add_parser('check');chk.add_argument('run',type=Path)
    agg=sub.add_parser('analyze');agg.add_argument('--runs',type=Path,required=True)
    for p in (ver,chk,agg):p.add_argument('--context',type=Path,required=True);p.add_argument('--sha256',required=True)
    a=parser.parse_args(argv)
    # Canonical locations are enforced before a failure or success file can be written.
    if a.command=='prepare':locations(runs=a.out_dir,origin_manifest=a.origin_manifest)
    elif a.command=='check':locations(run=a.run,context=a.context)
    else:locations(runs=a.runs,context=a.context)
    if a.command=='prepare':result=prepare(a.source_manifest,a.source_sha256,a.origin_manifest,a.origin_sha256,a.out_dir)
    elif a.command=='verify':result=verify(a.runs,a.context,a.sha256,a.fresh)
    elif a.command=='check':result=check(a.run,a.context,a.sha256);write_json(a.run/POSTCHECK,result)
    else:result=analyze(a.runs,a.context,a.sha256);write_json(a.runs/SUMMARY,result)
    print(json.dumps(result if a.command=='prepare' else dict(pass_=result['pass_'],command=a.command,original_workflow_pass=False,production_adoption=False),sort_keys=True,allow_nan=False))
    return 0 if result['pass_'] is True else 1


if __name__=='__main__':
    raise SystemExit(main())
