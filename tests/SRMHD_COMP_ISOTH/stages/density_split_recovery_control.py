#!/usr/bin/env python3
"""Fixed-step native recovery-tolerance sensitivity; no order calculation."""
import argparse
import copy
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import platform
import re
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
SPEC=HERE/'density_split_recovery_control_spec.json'
SPEC_SHA256='9b6f4211313ecc3b957ff155dcac89866bbd1b027d7d2237693620dd9bd87a2e'
SCHEMA='srmhd-density-split-recovery-control-input-v1'
RUN_SCHEMA='srmhd-density-split-recovery-control-result-v1'
CASEFILE='cases_density_split_recovery_control.txt'
CONTEXT='recovery_control_context.json'
POSTCHECK='postcheck_density_split_recovery_control.json'
SUMMARY='summary_density_split_recovery_control.json'
sp=importlib.util.spec_from_file_location('_off_stdlib_metadata',HERE/'density_split_dt.py')
D=importlib.util.module_from_spec(sp);sp.loader.exec_module(D)
E=D.E
need,plain,relative,safe=E.need,E.plain,E.relative,E.safe
descriptor,strict_json,pinned=E.descriptor,E.strict_json,E.pinned
write_json,write_new,copy_new=E.write_json,E.write_new,E.copy_new
FIELDS,INPUTS=E.FIELDS,E.INPUTS


def read_spec():return pinned(SPEC,SPEC_SHA256)
def case_names():return list(read_spec()['case_names'])
def column_contract():return copy.deepcopy(read_spec()['budget'])
def verify_origin_snapshot(snapshot):return E.verify_origin_snapshot(snapshot)


def locations(runs=None,run=None,context=None):
    wanted=plain(ROOT/read_spec()['output'])
    if runs is not None:need(plain(runs)==wanted,'noncanonical off output root')
    if run is not None:
        p=plain(run);need(p.parent==wanted and p.name in case_names(),'noncanonical off case')
    if context is not None:need(plain(context)==wanted/CONTEXT,'noncanonical off context')
    return wanted


def compute_guard(environ=None,system=None,isolated=None,no_bytecode=None,root=None,cwd=None):
    e=os.environ if environ is None else environ;r=plain(ROOT if root is None else root)
    need((sys.flags.isolated if isolated is None else isolated)==1 and bool(sys.dont_write_bytecode if no_bytecode is None else no_bytecode),'compute requires -I -B')
    need((platform.system() if system is None else system)=='Linux' and str(r)==read_spec()['remote_root'] and plain(Path.cwd() if cwd is None else cwd)==r,'exact dedicated off compute root/cwd required')
    need(e.get('NSLOTS')=='4' and e.get('NHOSTS')=='1' and re.fullmatch('[1-9][0-9]*',e.get('JOB_ID','')),'allocated4slots/1host required')


def source_authority(path,pin):
    s=read_spec();sources=pinned(path,pin)
    previous=s['previous_runtime_sources']
    need(type(previous) is dict and len(previous)==368 and s['previous_runtime_source_count']==368
        and s['runtime_source_count']==372 and not set(previous)&set(s['new_exact_paths'])
        and set(s['runtime_source_paths'])==set(previous)|set(s['new_exact_paths']),'frozen368/new4 source partition differs')
    need(type(sources) is dict and len(sources)==372 and set(sources)==set(s['runtime_source_paths']),'exact372 source pool required')
    for n,h in sources.items():
        relative(n);need(type(h) is str and re.fullmatch('[0-9a-f]{64}',h) and descriptor(safe(ROOT,n))['sha256']==h,'runtime source changed')
    need(all(sources.get(n)==h for n,h in s['baseline_sources'].items()),'frozen baseline348 changed')
    need(all(sources.get(n)==h for n,h in previous.items()),'frozen previous runtime368 changed')
    return sources


def on_origin_data():
    rule=read_spec()['on_authority'];root=plain(rule['root']);mf=safe(root,rule['manifest']);data=pinned(mf,rule['manifest_sha256'])
    need(all(data.get(k)==v for k,v in rule['identity'].items()) and data['operational_success'] is True,'on manifest identity/success differs')
    sources=pinned(safe(root,rule['source_manifest']),rule['source_manifest_sha256'])
    need(len(sources)==344 and set(rule['helper_source_paths'])=={n for n in sources if Path(n).suffix in ('.py','.json')},'old project helper source set differs')
    snapshot={str(mf):dict(path=str(mf),**descriptor(mf))}
    for leaf in rule['selected_leaves']:
        p=safe(root,leaf);h=descriptor(p);need(h==E.normalized_descriptor(data['files'][leaf]),'selected on artifact changed')
        if leaf in rule['helper_source_paths']:need(h['sha256']==sources[leaf],'on source leaf differs from source map')
        snapshot[str(p)]=dict(path=str(p),**h)
    need(descriptor(safe(root,rule['checker_path']))['sha256']==rule['checker_sha256'],'frozen on checker differs')
    summary_path=safe(root,rule['on_runs']+'/summary_density_split_dt.json');summary=pinned(summary_path,rule['on_summary_sha256'])
    need(summary['pass_'] is True and summary['scientific_verdict']=='not_assessed' and summary['production_adoption'] is False,'original on summary verdict differs')
    return dict(root=root,rule=rule,sources=sources,manifest=data,summary=summary),[snapshot[k] for k in sorted(snapshot)]


def off_origin_data():
    rule=read_spec()['off_authority'];root=plain(rule['root']);mf=safe(root,rule['manifest']);data=pinned(mf,rule['manifest_sha256'])
    need(all(data.get(k)==v for k,v in rule['identity'].items()) and data['control_files']==rule['control_files'],'old off identity/control differs')
    sources=pinned(safe(root,rule['source_manifest']),rule['source_manifest_sha256'])
    need(len(sources)==348 and sources==read_spec()['baseline_sources'],'old off source348 differs')
    snapshot={str(mf):dict(path=str(mf),**descriptor(mf))}
    for leaf in rule['selected_leaves']:
        p=safe(root,leaf);h=descriptor(p);need(h==E.normalized_descriptor(data['files'][leaf]),'selected old off artifact changed')
        snapshot[str(p)]=dict(path=str(p),**h)
    for name,pin in rule['control_files'].items():
        p=safe(root,'audit/'+name);need(str(p) in snapshot and descriptor(p)['sha256']==pin,'old off control pin differs')
    summary=pinned(safe(root,rule['off_runs']+'/summary_density_split_rjd_off_dt.json'),rule['off_summary_sha256'])
    need(summary['pass_'] is True and summary['scientific_verdict']=='not_assessed' and summary['production_adoption'] is False and summary['RJD_disabled'] is True and summary['forcing'] is False,'old off summary verdict differs')
    context=strict_json(safe(root,rule['off_runs']+'/rjd_off_dt_context.json'))
    need(context['source_manifest_sha256']==rule['source_manifest_sha256'] and context['checker_sha256']==read_spec()['on_authority']['checker_sha256'],'old off context/source checker differs')
    workflow=strict_json(safe(root,'audit/workflow_exit.json'))
    need(workflow['status']==0 and workflow['source_commit']==rule['identity']['source_commit'] and workflow['source_manifest_sha256']==rule['source_manifest_sha256'] and all(workflow[k] is True for k in ('runtime_sources_unchanged','original_binary_unchanged','origin_selected_leaves_unchanged')),'old off terminal program proof differs')
    cases={}
    for name in rule['endpoint_cases']:
        need(name in ('off_n256','off_n512'),'unknown old off endpoint')
        cj=strict_json(safe(root,rule['off_runs']+'/'+name+'/case.json'));n=int(name.split('_n')[1]);physics=read_spec()['physics']
        need(cj['case']==name and cj['nstep']==n and cj['dt']==physics['dt']/(n//128) and cj['t_end']==128*physics['dt'] and cj['reg_on'] is False and cj['forcing'] is False and cj['density_diffusion_form']=='split_D' and cj['budget_columns']==22,'old off endpoint controls differ')
        need(all(cj[k]==v for k,v in physics.items() if k!='dt') and cj['exe_sha256']==read_spec()['binary']['sha256'] and cj['initial']==context['initials'][name],'old off endpoint physical annotation differs')
        post=strict_json(safe(root,rule['off_runs']+'/'+name+'/postcheck_density_split_rjd_off_dt.json'))
        need(post['pass_'] is True and post['case']==name and post['scientific_verdict']=='not_assessed' and post['production_adoption'] is False,'old off endpoint pass differs')
        for leaf,h in post['observed_sha256'].items():need(data['files'][rule['off_runs']+'/'+name+'/'+leaf]['sha256']==h,'old off postcheck observed pin differs')
        cases[name]=cj
    need(rule['anchor_case']=='off_n512' and rule['anchor_case'] in cases,'old512 anchor required')
    return dict(root=root,rule=rule,sources=sources,manifest=data,summary=summary,context=context,cases=cases),[snapshot[k] for k in sorted(snapshot)]


def reference_origins():
    """Authenticate scalar-only old mid and replay descriptors; never decode fields."""
    references={};snapshot=[]
    for rule in read_spec()['scalar_reference_authorities']:
        root=plain(rule['root']);mf=safe(root,rule['manifest']);data=pinned(mf,rule['manifest_sha256'])
        need(rule['role']=='mid' and data['schema']==rule['schema'] and data['job_id']==rule['job_id']
             and data['source_commit']==rule['source_commit'] and data['source_manifest_sha256']==rule['source_manifest_sha256']
             and data['control_files']==rule['control_files'],'scalar reference MF identity differs')
        sources=pinned(safe(root,rule['source_manifest']),rule['source_manifest_sha256'])
        need(len(sources)==rule['source_count'],'scalar reference source count differs')
        expected={'audit/'+n for n in rule['control_files']}|{'audit/workflow_exit.json','audit/job_started.json','audit/qsub_ack.json',rule['summary'],rule['context']}
        need(set(rule['selected_leaves'])==expected and len(expected)==12,'scalar-only reference selection differs')
        snapshot.append(dict(path=str(mf),**descriptor(mf)))
        for leaf in rule['selected_leaves']:
            p=safe(root,leaf);d=descriptor(p);need(d==E.normalized_descriptor(data['files'][leaf]),'scalar reference selected bytes differ')
            snapshot.append(dict(path=str(p),**d))
        for name,pin in rule['control_files'].items():need(descriptor(safe(root,'audit/'+name))['sha256']==pin,'scalar reference control differs')
        summary=pinned(safe(root,rule['summary']),rule['summary_sha256']);context=strict_json(safe(root,rule['context']))
        need(summary['pass_'] is True and summary['scientific_verdict']=='not_assessed' and summary['production_adoption'] is False
             and summary['RJD_disabled'] is True and summary['forcing'] is False,'scalar reference verdict differs')
        need(summary['context_sha256']==descriptor(safe(root,rule['context']))['sha256'] and context['source_manifest_sha256']==rule['source_manifest_sha256']
             and context['checker_sha256']==read_spec()['on_authority']['checker_sha256'],'scalar reference context/source differs')
        workflow=strict_json(safe(root,'audit/workflow_exit.json'))
        need(workflow['status']==0 and workflow['source_commit']==rule['source_commit'] and workflow['source_manifest_sha256']==rule['source_manifest_sha256']
             and all(workflow[k] is True for k in ('runtime_sources_unchanged','original_binary_unchanged','origin_selected_leaves_unchanged')),'scalar reference program proof differs')
        references[rule['role']]=dict(rule=rule,summary=summary,manifest=data)
    need(set(references)=={'mid'},'old mid scalar/replay authority required')
    return references,snapshot


def authenticate_origins():
    on,on_snapshot=on_origin_data();off,off_snapshot=off_origin_data();references,reference_snapshot=reference_origins()
    rows=E.authenticate_origins()+on_snapshot+off_snapshot+reference_snapshot
    by_path={r['path']:r for r in rows};return [by_path[k] for k in sorted(by_path)]


def verify_project_imports(on,modules=None):
    """Validate canonical project imports; never alter sys.modules or module globals."""
    available=set(on['rule']['helper_source_paths']);basenames={Path(n).stem for n in available if n.endswith('.py')}
    seen={}
    for name,module in (dict(sys.modules) if modules is None else modules).items():
        if name not in basenames:continue
        file=getattr(module,'__file__',None);need(file is not None,'project import has no source path')
        p=plain(file);need(on['root'] in p.parents,'project import is outside frozen on root')
        leaf=p.relative_to(on['root']).as_posix();need(leaf in available and descriptor(safe(on['root'],leaf))['sha256']==on['sources'][leaf],'transitive project import bytes differ')
        seen[name]=dict(path=str(p),sha256=on['sources'][leaf])
    return seen


def packages():
    compute_guard();on,_=on_origin_data();path=safe(on['root'],on['rule']['checker_path'])
    sp=importlib.util.spec_from_file_location('_read_only_frozen_on_Q',path);Q=importlib.util.module_from_spec(sp);sp.loader.exec_module(Q)
    need(plain(Q.ROOT)==on['root'] and plain(Q.HERE)==path.parent and hasattr(Q,'check_outputs'),'old checker ROOT/API differs')
    q=Q.packages()
    for key,name in dict(G='gen_ic',C='srmhd_case',S3='srmhd_rhs3d',R='srmhd_reg',K='check_driven_perf').items():
        expected=path.parent/(name+'.py');need(plain(getattr(q,key).__file__)==expected,'core scientific import path differs')
    imports=verify_project_imports(on)
    need(all(name in imports for name in ('gen_ic','srmhd_case','srmhd_rhs3d','srmhd_reg','check_driven_perf')),'missing canonical core project imports')
    return Q,q,on,dict(project_imports=imports,python_version=list(sys.version_info[:3]),numpy_version=str(q.np.__version__),numpy_file=str(q.np.__file__),environment_scope='External NumPy/stdlib are environment dependencies,not old source344 files')


def expected_case(name):
    s=read_spec();row=next((r for r in s['matrix'] if r['case']==name),None);need(row is not None,'unknown recovery control case')
    cj=copy.deepcopy(s['physics']);cj.update(row)
    cj.update(schema=SCHEMA,N=64,grid=[64]*3,nproc=4,dims=[2,2],dt=s['physics']['dt']/16,t_end=8*s['physics']['dt'],
        profile='mature',diffusion='hyper',variant='split',density_diffusion_form='split_D',budget_columns=22,
        dissip=copy.deepcopy(s['physics']['hyper']),reg_on=False,forcing=False,expected_rejection=False,rejection_marker=None,
        exe=str(Path(s['authorities']['binary']['root'])/s['binary']['path']),exe_sha256=s['binary']['sha256'],spec_sha256=SPEC_SHA256,
        scientific_verdict='not_assessed',production_adoption=False)
    need(cj['nstep']==128 and cj['dt_div']==16 and cj['rec_maxit']==100 and cj['dt']*cj['nstep']==cj['t_end'],'fixed recovery-control matrix differs');return cj



def namelist(cj,C):
    need(D.read_spec()['fixed_forcing']==read_spec()['fixed_forcing'],'shared pure renderer forcing controls differ')
    return D.namelist(cj,C)


def executed_input(run,cj,C):
    wanted=C.render(namelist(cj,C)).splitlines();actual=safe(run,'calliope_run.in').read_text().splitlines();need(len(actual)==len(wanted),'executed input shape differs');count=0
    for a,b in zip(actual,wanted):
        if re.fullmatch(r'\s*max_wall_time\s*=.*',b):
            m=re.fullmatch(r'\s*max_wall_time\s*=\s*([+0-9.eEdD-]+)\s*',a);need(m is not None and math.isfinite(float(m[1].lower().replace('d','e'))) and float(m[1].lower().replace('d','e'))>0,'invalid executed wall allowance');count+=1
        else:need(a==b,'executed physical input differs')
    need(count==1,'one executed wall allowance required')


def anchor_off_case(off):
    name=off['rule']['anchor_case'];need(name=='off_n512' and name in off['cases'],'old512 initial anchor required')
    cj=off['cases'][name];need(cj['case']==name and cj['nstep']==512,'anchor case identity differs')
    return copy.deepcopy(cj)


def reference_initial_row(off,newdt):
    need(type(newdt) in (int,float) and math.isfinite(newdt) and newdt>0,'positive finite new dt required')
    row=copy.deepcopy(anchor_off_case(off)['initial']['initial_cons'])
    need(type(row) is list and len(row)==27 and all(type(x) in (int,float) and math.isfinite(x) for x in row) and row[0]==0 and row[1]>0,'old512 initial row invalid')
    row[1]=newdt
    return row


def verify_off_ic_descriptors(off,newrun):
    """Bind new IC8 to the authenticated old512 manifest, without an old check."""
    E.ic_leaves(newrun)
    prefix=off['rule']['off_runs']+'/'+off['rule']['anchor_case']+'/ic/'
    for field in FIELDS+('time',):
        leaf=field+'.dat';old=E.normalized_descriptor(off['manifest']['files'][prefix+leaf])
        need(descriptor(safe(newrun,'ic/'+leaf))==old,'old512/new IC descriptor differs')


def prepare(source_manifest,source_sha256,out_dir):
    compute_guard();out=locations(runs=out_dir);need(not out.exists() and out.parent.is_dir(),'fresh canonical output required')
    source_authority(source_manifest,source_sha256);snapshot=authenticate_origins();origins,_=E.origin_data();binary=E.binary_authority(origins);s=read_spec()
    need(s['authorities']==E.read_spec()['authorities'] and s['binary']==E.read_spec()['binary'],'fixed binary/donor authority differs')
    donor=origins['donor']['root'];original_physics=D.read_spec()['physics'];donor_case=strict_json(safe(donor,s['donor_case']+'/case.json'))
    need(all(donor_case[k]==v for k,v in original_physics.items()),'immutable original donor physical controls differ')
    Q,q,on,environment=packages();off,_=off_origin_data();anchor=anchor_off_case(off)
    source=off['root']/off['rule']['off_runs']/off['rule']['anchor_case']/'ic';zero=safe(source,'time.dat');need(E.read_time(zero)==[0.,0.],'old512 zero clock differs')
    out.mkdir()
    try:
        copy_new(source_manifest,out/'runtime_source_manifest.json');write_json(out/'origin_snapshot.json',snapshot)
        initials={}
        for name in case_names():
            cj=expected_case(name);run=out/name;run.mkdir();(run/'ic').mkdir()
            for f in FIELDS:copy_new(safe(source,f+'.dat'),run/'ic'/(f+'.dat'))
            copy_new(zero,run/'ic/time.dat');verify_off_ic_descriptors(off,run)
            g,u=E.read_ic(run,cj,q);m=candidate_map(Q,cj,g);filtered=m.filter_state(u);p=m.prim(filtered);mon=m.monitors(p)
            filter_report=dict(conserved_fourier_max_abs_by_field={f:float(q.np.abs(filtered[i]-u[i]).max()) for i,f in enumerate(FIELDS)},classification='reported_only')
            try:
                raw=m.prim(u);filter_report['primitive']=dict(available=True,max_abs={k:float(q.np.abs(p[k]-raw[k]).max()) for k in ('D','rho','W','v','B','S')})
            except (ValueError,q.S3.MapError,FloatingPointError) as error:filter_report['primitive']=dict(available=False,reason=type(error).__name__)
            physical=dict(M0=mon['M'],E0=mon['E'],filter_report=filter_report)
            initial=dict(physical,initial_cons=m.cons_row(0.,cj['dt'],mon,mon['M']),candidate_rec_tol=cj['rec_tol'],candidate_rec_maxit=cj['rec_maxit'])
            initial['anchor_off512_physical_max_abs']=q.K.physical_rows(q.np.asarray([initial['initial_cons']]),q.np.asarray([reference_initial_row(off,cj['dt'])]),max(abs(mon['M']),abs(mon['E']),1.)) if name=='rectol_default' else None
            cj['initial']=initial;initials[name]=initial
            write_json(run/'case.json',cj);write_new(run/'nproc','4\n');write_new(run/'exe',binary['path']+'\n');write_new(run/'calliope.in',q.C.render(namelist(cj,q.C)))
        write_new(out/CASEFILE,'\n'.join(case_names())+'\n')
        write_json(out/'input_provenance.json',dict(fields={f:dict(path=str(source/(f+'.dat')),**descriptor(source/(f+'.dat'))) for f in FIELDS},original_mature_time=dict(path=str(donor/s['donor_case']/'restart/time.dat'),**descriptor(safe(donor,s['donor_case']+'/restart/time.dat'))),copied_zero_time=dict(path=str(zero),**descriptor(zero)),off_manifest_sha256=s['off_authority']['manifest_sha256'],anchor_case=off['rule']['anchor_case'],old_on_raw_fields_reanalyzed=False,original_trajectory_continuation=False))
        names={'runtime_source_manifest.json','origin_snapshot.json','input_provenance.json',CASEFILE}|{n+'/'+leaf for n in case_names() for leaf in INPUTS}
        context=dict(schema=SCHEMA,pass_=True,spec_sha256=SPEC_SHA256,source_manifest_sha256=source_sha256,case_names=case_names(),binary=binary,origin_snapshot=snapshot,input_snapshot={n:descriptor(safe(out,n)) for n in names},initials=initials,anchor_off_case_metadata=anchor,off_manifest_sha256=s['off_authority']['manifest_sha256'],off_summary_sha256=s['off_authority']['off_summary_sha256'],on_manifest_sha256=s['on_authority']['manifest_sha256'],on_summary_sha256=s['on_authority']['on_summary_sha256'],checker_sha256=s['on_authority']['checker_sha256'],environment=environment,RJD_disabled=True,forcing=False,old_off_reference_reused=True,common_terminal_time=expected_case(case_names()[0])['t_end'],native_executions=0,build_executions=0,production_adoption=False)
        write_json(out/CONTEXT,context);pin=descriptor(out/CONTEXT)['sha256'];verify(out,out/CONTEXT,pin,True);need(verify_origin_snapshot(snapshot)['pass_'],'origin changed during prepare')
        return dict(pass_=True,runs=str(out),context=str(out/CONTEXT),sha256=pin,cases=3,native_executions=0,build_executions=0)
    except Exception as error:
        write_json(out/'prepare_failure.json',dict(pass_=False,error_type=type(error).__name__,message=str(error)[:180],partial_outputs_preserved=True,production_adoption=False));raise


def read_context(runs,context,pin,fresh=False):
    compute_guard();locations(runs=runs,context=context);runs=plain(runs);d=pinned(context,pin);s=read_spec()
    need(d['schema']==SCHEMA and d['pass_'] is True and d['spec_sha256']==SPEC_SHA256 and d['case_names']==case_names() and d['RJD_disabled'] is True and d['forcing'] is False and d['old_off_reference_reused'] is True and d['production_adoption'] is False,'mid context scope differs')
    need(d['on_manifest_sha256']==s['on_authority']['manifest_sha256'] and d['on_summary_sha256']==s['on_authority']['on_summary_sha256'] and d['checker_sha256']==s['on_authority']['checker_sha256'],'on reference pins differ')
    need(d['off_manifest_sha256']==s['off_authority']['manifest_sha256'] and d['off_summary_sha256']==s['off_authority']['off_summary_sha256'],'old off reference pins differ')
    source_authority(safe(runs,'runtime_source_manifest.json'),d['source_manifest_sha256']);snapshot=authenticate_origins();need(snapshot==d['origin_snapshot'],'origin authority changed')
    origins,_=E.origin_data();need(E.binary_authority(origins)==d['binary'],'compiled binary authority changed')
    expected={'runtime_source_manifest.json','origin_snapshot.json','input_provenance.json',CASEFILE}|{n+'/'+leaf for n in case_names() for leaf in INPUTS};need(set(d['input_snapshot'])==expected,'immutable off input set differs')
    for n,h in d['input_snapshot'].items():need(descriptor(safe(runs,n))==h,'immutable off input changed')
    need(strict_json(runs/'origin_snapshot.json')==snapshot and (runs/CASEFILE).read_text().splitlines()==case_names(),'snapshot/case order differs')
    need({p.name for p in runs.iterdir() if p.is_dir()}==set(case_names()),'exact off case directories required')
    if fresh:need({p.name for p in runs.iterdir()}=={CONTEXT,'runtime_source_manifest.json','origin_snapshot.json','input_provenance.json',CASEFILE}|set(case_names()),'off output root is not fresh')
    Q,q,on,environment=packages();off,_=off_origin_data();donor=origins['donor']['root'];source=donor/s['donor_case']/'restart';zero=safe(donor,s['donor_case']+'/ic/time.dat')
    need(set(d['initials'])==set(case_names()) and d['anchor_off_case_metadata']==anchor_off_case(off) and d['common_terminal_time']==expected_case(case_names()[0])['t_end'],'initial/terminal anchor metadata differs')
    for name in case_names():
        run=runs/name;cj=strict_json(safe(run,'case.json'));wanted=expected_case(name);initial=d['initials'][name]
        need(set(cj)==set(wanted)|{'initial'} and all(cj[k]==v for k,v in wanted.items()) and cj['initial']==initial,'canonical mid case metadata differs')
        row=initial['initial_cons'];need(type(row) is list and len(row)==27 and all(type(x) in (int,float) and math.isfinite(x) for x in row) and row[0]==0 and row[1]==cj['dt'] and initial['candidate_rec_tol']==cj['rec_tol'] and initial['candidate_rec_maxit']==cj['rec_maxit'],'candidate-specific initial annotation differs')
        need((run/'nproc').read_text()=='4\n' and (run/'exe').read_text()==d['binary']['path']+'\n' and (run/'calliope.in').read_text()==q.C.render(namelist(cj,q.C)),'canonical off physical/exe input differs')
        verify_off_ic_descriptors(off,run)
        for f in FIELDS:need(descriptor(safe(run,'ic/'+f+'.dat'))==descriptor(safe(source,f+'.dat')),'same raw mature donor fields required')
        need(descriptor(safe(run,'ic/time.dat'))==descriptor(zero),'same derived zero clock required')
        if fresh:need({p.name for p in run.iterdir()}=={'ic','case.json','calliope.in','nproc','exe'},'off case is not fresh')
    return d,Q,q,off,environment


def verify(runs,context,pin,fresh=False):
    read_context(runs,context,pin,fresh);return dict(pass_=True,cases=3,fresh=bool(fresh),native_executions=0,production_adoption=False)


def process_metadata(run,cj,status):
    a,p=strict_json(safe(run,'attempt.json')),strict_json(safe(run,'process_exit.json'))
    need(a==dict(ordinal=case_names().index(run.name)+1,native_runs=1,resolved_origin_exe=cj['exe'],exe_sha256=cj['exe_sha256'],nstep=cj['nstep'],input_sha256=descriptor(safe(run,'calliope.in'))['sha256'],retry=False,independent_zero_origin=True),'off native attempt authority differs')
    need(set(p)=={'status','timed_out','elapsed_s'} and type(p['status']) is int and p['status']==0 and p['timed_out'] is False and type(p['elapsed_s']) in (int,float) and math.isfinite(p['elapsed_s']) and p['elapsed_s']>=0 and status=='exit 0','off native process failed/timed out');return dict(attempt=a,process=p)


def ensure_reg_absent(run):
    need(not plain(Path(run)/'reg.dat').exists(),'off reg.dat must be absent,including aliases')


def candidate_map(Q,cj,g,common_analysis=False):
    """Set only a newly created instance; never mutate a frozen module/class."""
    compute_guard();controls=read_spec()['analysis_recovery'] if common_analysis else cj
    tol,cap=controls['rec_tol'],controls['rec_maxit']
    need(type(tol) in (int,float) and math.isfinite(tol) and 0<tol<1e-6 and cap==100,'fixed valid recovery controls required')
    m=Q.make_map(cj,g);m.rec_tol=tol;m.rec_maxit=cap
    return m


def baseline_replay(run,reference):
    """New bytes versus pinned old descriptors; never reread old raw output."""
    rule=read_spec()['baseline_replay'];need(Path(run).name==rule['new_case'],'default replay case required')
    changed=[];observed={}
    for leaf in rule['leaves']:
        d=descriptor(safe(run,leaf));old=E.normalized_descriptor(reference['manifest']['files'][rule['prefix']+'/'+leaf])
        observed[leaf]=d
        if d!=old:changed.append(leaf)
    return dict(pass_=not changed,classification='default_byte_replay' if not changed else 'reproducibility_unresolved',
        old_manifest_sha256=reference['rule']['manifest_sha256'],old_case=rule['case'],observed=observed,changed=changed,
        old_raw_reread=False,table_headers_included=True,attributive_interpretation_allowed=not changed)


def check_candidate_outputs(run,cj,g,u0,Q,q,text):
    """Own off22 checks, matched to the actual native candidate tolerance."""
    compute_guard();np,K=q.np,q.K;n,dt,N=cj['nstep'],cj['dt'],cj['N'];tables={}
    stats=Q.parse_stats(text,cj);need(stats==dict(reg_on=False,calls=0,active_calls=0,invalid_calls=0,max_nu_ratio=0.),'RJD disabled stats differ')
    for name,shape in {'conservation.dat':(n+1,27),'budget.dat':(n,22),'cfl.dat':(n,7)}.items():
        a=np.atleast_2d(np.loadtxt(safe(run,name)))
        need(a.shape==shape and bool(np.isfinite(a).all()) and bool((a[:,1]==dt).all()) and float(np.abs(a[:,0]-np.arange(shape[0])*dt).max())<=1e-9*dt,'native table schema/clock/finite failed')
        tables[name]=a
    cons,cf,budget=tables['conservation.dat'],tables['cfl.dat'],tables['budget.dat']
    K.counts(cons,N**3);K.counts(cf,N**3,5,6)
    need(bool((cons[:,17:21]>0).all()) and bool((cons[:,21]>=1).all()) and bool(((cons[:,22]>=0)&(cons[:,22]<1)).all()),'native positive/subluminal monitors failed')
    need(bool(np.allclose(cf[:,2],cj['dt_adv'],rtol=1e-11,atol=0)) and bool((cf[:,1]<=cf[:,2]).all()),'native advective CFL failed')
    ensure_reg_absent(run)
    for name in ('out1d','out2d','out3d'):
        p=run/name;need(not p.is_symlink() and (not p.exists() or (p.is_dir() and not any(p.iterdir()))),'unexpected periodic field output')
    _,final=K.read_state(run,cj);m=candidate_map(Q,cj,g)
    p0,p1=m.prim(m.filter_state(u0)),m.prim(final);mon0,mon1=m.monitors(p0),m.monitors(p1)
    scale=max(abs(mon0['M']),abs(mon0['E']),1.)
    expected=np.asarray([m.cons_row(0.,dt,mon0,mon0['M']),m.cons_row(n*dt,dt,mon1,mon0['M'])])
    physical=K.physical_rows(cons[[0,-1]],expected,scale)
    own_initial=K.physical_rows(cons[[0]],np.asarray([cj['initial']['initial_cons']]),scale)
    need(any(re.search(r'# split_D:\s+21:dMdt_density_correction\s+22:eps_density_correction',line) for line in safe(run,'budget.dat').read_text().splitlines()),'split correction header differs')
    semimass=budget[:,3]+budget[:,4]
    semiscale=np.maximum(np.maximum(abs(mon0['M'])/cj['dt_adv'],np.abs(budget[:,3])+np.abs(budget[:,4])),1.)
    need(bool((np.abs(semimass)<=256*np.finfo(float).eps*semiscale).all()),'split semidiscrete total mass rate not roundoff limited')
    return E.json_finite_record(dict(pass_=True,checker='own_candidate_matched',rec_tol=cj['rec_tol'],rec_maxit=cj['rec_maxit'],
        stats=stats,timer=K.timer_check(text,n),physical_max_abs=physical,initial_own_physical_max_abs=own_initial,
        recovered_initial={k:mon0[k] for k in ('M','E','rho_min','rho_max','W_max','v_max','nit_max','nit_mean')},
        recovered_final={k:mon1[k] for k in ('M','E','rho_min','rho_max','W_max','v_max','nit_max','nit_mean')},
        native_saved_nit_max=float(cons[:,23].max()),native_saved_nit_mean_max=float(cons[:,24].max()),
        successful_native_residual=dict(available=False,reason='Not saved by frozen native; nit/tol are not residual/error bounds'),
        semidiscrete_mass_rate_max_abs=float(np.abs(semimass).max()),observed_sha256={name:descriptor(safe(run,name))['sha256'] for name in tables}))


def check(run,context,pin):
    compute_guard();locations(run=run,context=context);run=plain(run)
    result=dict(schema=RUN_SCHEMA,case=run.name,pass_=False,notes=[],native_status=dict(state='not_established'),scientific_verdict='not_assessed',production_adoption=False)
    try:
        d,Q,q,off,environment=read_context(run.parent,context,pin);cj=strict_json(safe(run,'case.json'));executed_input(run,cj,q.C)
        text=safe(run,'calliope.out.std').read_text(errors='replace');status=safe(run,'exit_status').read_text().strip()
        complete=status=='exit 0' and Q.STEPS_RE.findall(text)==[str(cj['nstep'])]
        failure=q.K.parse_failure(text,status,complete=complete);failure=json.loads(json.dumps(failure,allow_nan=True),parse_constant=lambda x:x)
        result['native_status']=dict(state='complete' if complete else 'failed_or_incomplete',complete=complete,exit_status=status,failure=failure,
            recovery_failure_files={p.name:descriptor(safe(run,p.name)) for p in run.glob('recovery_fail_p*.dat')},density_correction=E.failure_evidence(run,text))
        need(complete and failure['cause'] is None and not list(run.glob('chunk_*')),'normal single-attempt native completion failed')
        stripped='\n'.join(line for line in text.splitlines() if 'Reading force_parameters failed' not in line)
        need(re.search(r'MPI_ERR|ERROR STOP|ABORT|recovery_fail|closure_fail',stripped,re.I) is None,'native failure marker')
        process=process_metadata(run,cj,status)
        need(re.findall(r'forcing: nk_stir = (\d+) modes per field, stir_seed = (\d+)',text)==[('0','314159')],'disabled forcing initialization differs')
        g,u0=E.read_ic(run,cj,q);body=check_candidate_outputs(run,cj,g,u0,Q,q,text)
        result['implementation_check']=body
        details=dict(context_sha256=pin,checker_role='actual_native_candidate_tolerance',candidate_rec_tol=cj['rec_tol'],candidate_rec_maxit=cj['rec_maxit'],
            process_metadata=process,signed_budget=signed_report(run,cj,q.np),environment=environment,
            observed_sha256={n:descriptor(safe(run,n))['sha256'] for n in ('conservation.dat','budget.dat','cfl.dat','calliope.out.std','calliope_run.in','exit_status','attempt.json','process_exit.json')+tuple('restart/'+f+'.dat' for f in FIELDS+('time',))})
        result.update(E.json_finite_record(details))
        if run.name=='rectol_default':
            references,_=reference_origins();replay=baseline_replay(run,references['mid']);result['baseline_replay']=replay
            if not replay['pass_']:result['classification']='reproducibility_unresolved'
            need(replay['pass_'],'default replay unresolved; later native attempts forbidden')
        need(verify_origin_snapshot(d['origin_snapshot'])['pass_'],'origin changed during candidate check')
        result['pass_']=True
    except Exception as error:result['pass_']=False;result['notes'].append(type(error).__name__+': '+str(error)[:180])
    return result


def differences(left,right,np):
    """Signed candidate-minus-default contrasts, with no order/ratio estimate."""
    compute_guard();answer={}
    for name,value in left.items():
        delta=np.asarray(value)-np.asarray(right[name]);a=delta[None,...] if delta.ndim==3 else delta
        answer[name]=dict(RMS=float(np.sqrt(np.mean(a*a))),max_abs=float(np.abs(a).max()),
            signed_mean_by_component=[float(np.mean(x)) for x in a],classification='reported_only',error_bound=False)
    return E.json_finite_record(answer)


def old_mid_scale(reference):
    original=reference['summary']['self_convergence_off_mid']['primary'];record={}
    for representation in ('primitive','stored'):
        record[representation]={name:{key:value[key] for key in ('coarse_half_L2','half_quarter_L2')} for name,value in original[representation]['fields'].items()}
    return dict(manifest_sha256=reference['rule']['manifest_sha256'],summary_sha256=reference['rule']['summary_sha256'],RMS_scale=record,
        scope='Original within-family RMS is descriptive scale only, not error bound or a new candidate contrast',old_raw_reanalyzed=False,original_decision_changed=False)


def analyze(runs,context,pin):
    compute_guard();out=locations(runs=runs,context=context)
    result=dict(schema=RUN_SCHEMA,pass_=False,cases=[],context_sha256=pin,notes=[],stored_contrasts=None,common_analysis_primitive_contrasts=None,
        native_runs_observed=sum((out/n/'attempt.json').is_file() for n in case_names()),build_executions=0,forcing=False,RJD_disabled=True,
        scientific_verdict='not_assessed',production_adoption=False,resolution_status='unclassified_no_certified_primitive_error_bound',
        p_computed=False,shared_default_nonindependent=True,B_same_quantity=True,
        comparison_scope='Two contrasts share one default; no independent repeats. B/fixed donorB0 is the same quantity in both representations',same_common_terminal_time=True,common_terminal_time=expected_case(case_names()[0])['t_end'])
    try:
        d,Q,q,off,environment=read_context(out,context,pin);np=q.np
        for name in case_names():
            record=E.json_finite_record(check(out/name,context,pin));result['cases'].append(record)
            need(record['pass_'] is True,'candidate check failed; comparison not performed')
        states={};stored={};observed={}
        for name in case_names():
            run=out/name;cj=expected_case(name);g,u=q.K.read_state(run,cj)
            # Primary observables are obtained without calling any recovery.
            w=np.asarray([g.ifft(u[n]) for n in range(7)]);need(bool(np.isfinite(w).all()),'stored IFFT nonfinite')
            stored[name]=dict(lnD=w[0],momentum_code_units=w[1:4],magnetic_over_fixed_donor_B0=w[4:7]/cj['B0']);states[name]=(g,u,cj)
            observed[name]={f:descriptor(safe(run,'restart/'+f+'.dat'))['sha256'] for f in FIELDS+('time',)}
        result['raw_restart_hash_equality']={name+'-default':dict(by_field={f:observed[name][f]==observed['rectol_default'][f] for f in FIELDS+('time',)},
            all_fields_and_time_equal=observed[name]==observed['rectol_default'],scope='Raw complex/time hash equality; not an IFFT norm or error bound') for name in ('rectol_tight','rectol_loose')}
        result['stored_contrasts']=E.json_finite_record({name+'-default':differences(stored[name],stored['rectol_default'],np) for name in ('rectol_tight','rectol_loose')})
        result['stored_role']='Linear IFFT only; no primitive recovery, no endpoint filter; unscaled lnD/S, B/fixed donorB0'
        primitive={}
        for name,(g,u,cj) in states.items():
            p=candidate_map(Q,cj,g,common_analysis=True).prim(u)
            primitive[name]=dict(lnrho=np.log(p['rho']),velocity=p['v'],magnetic_over_fixed_donor_B0=p['B']/cj['B0'])
        result['common_analysis_primitive_contrasts']=E.json_finite_record({name+'-default':differences(primitive[name],primitive['rectol_default'],np) for name in ('rectol_tight','rectol_loose')})
        result['common_analysis_recovery']=copy.deepcopy(read_spec()['analysis_recovery'])
        result['analysis_role']='Same default analysis recovery for all endpoints; separate from actual-tolerance native monitor checks'
        references,_=reference_origins();result['old_mid_scale_reference']=E.json_finite_record(old_mid_scale(references['mid']))
        for name,fields in observed.items():
            for f,pin0 in fields.items():need(descriptor(safe(out/name,'restart/'+f+'.dat'))['sha256']==pin0,'new endpoint changed during comparisons')
        need(verify_origin_snapshot(d['origin_snapshot'])['pass_'],'origin changed during analysis')
        result.update(E.json_finite_record(dict(pass_=True,endpoint_observed_sha256=observed,environment=environment,
            comparison_direction='tight-default and loose-default only',p_computed=False,baseline_replay_required=True,oldoff_accounting_collected=False,old_job_queries=0)))
    except Exception as error:result['pass_']=False;result['notes'].append(type(error).__name__+': '+str(error)[:180])
    return result


def signed_report(run,cj,np):
    cons=np.atleast_2d(np.loadtxt(safe(run,'conservation.dat')));b=np.atleast_2d(np.loadtxt(safe(run,'budget.dat')));need(b.shape==(cj['nstep'],22),'off budget22 required');dt=b[:,1];integral=lambda x:float(np.sum(x*dt));cols=column_contract()['rate_columns_one_based'];alias=b[:,9]-b[:,21]
    report=dict(mass_change=float(cons[-1,2]-cons[0,2]),mass_drift_over_M0=float((cons[-1,2]-cons[0,2])/cons[0,2]),native_M0=float(cons[0,2]),N_inclusive=integral(b[:,3]),IF=integral(b[:,4]),correction_mass=integral(b[:,20]),mass_time_residual=integral(b[:,5]),energy_change=float(cons[-1,7]-cons[0,7]),energy_N_inclusive=integral(b[:,7]),energy_IF=integral(b[:,10]),qW=integral(b[:,8]),correction_energy=integral(b[:,21]),pure_alias=integral(alias),energy_time_residual=integral(b[:,11]),direct_RJD_mass=None,direct_RJD_energy=None,RJD_fields='not_present_disabled',correction_inside_N=True,rate_columns_one_based=cols,signed_integral_by_column=[integral(b[:,i-1]) for i in cols],endpoint_energies_not_rates=[float(b[0,18]),float(b[-1,19])],semidiscrete_mass_rate_max_abs=float(np.abs(b[:,3]+b[:,4]).max()),integral_N_plus_IF=integral(b[:,3]+b[:,4]),mass_telescoping_error=integral(b[:,2])-float(cons[-1,2]-cons[0,2]),energy_telescoping_error=integral(b[:,6])-float(cons[-1,7]-cons[0,7]),finite_dt_exact_mass_claim=False,classification='reported_only')
    return E.json_finite_record(report)














def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__);sub=parser.add_subparsers(dest='command',required=True)
    p=sub.add_parser('prepare')
    for key in ('source-manifest','out-dir'):p.add_argument('--'+key,type=Path,required=True)
    p.add_argument('--source-sha256',required=True)
    p=sub.add_parser('verify');p.add_argument('--runs',type=Path,required=True);p.add_argument('--fresh',action='store_true')
    p=sub.add_parser('check');p.add_argument('run',type=Path)
    p=sub.add_parser('analyze');p.add_argument('--runs',type=Path,required=True)
    for cmd in ('verify','check','analyze'):
        sub.choices[cmd].add_argument('--context',type=Path,required=True);sub.choices[cmd].add_argument('--sha256',required=True)
    a=parser.parse_args(argv)
    if a.command=='prepare':locations(runs=a.out_dir);result=prepare(a.source_manifest,a.source_sha256,a.out_dir)
    elif a.command=='verify':locations(runs=a.runs,context=a.context);result=verify(a.runs,a.context,a.sha256,a.fresh)
    elif a.command=='check':locations(run=a.run,context=a.context);result=check(a.run,a.context,a.sha256);write_json(a.run/POSTCHECK,result)
    else:locations(runs=a.runs,context=a.context);result=analyze(a.runs,a.context,a.sha256);write_json(a.runs/SUMMARY,result)
    print(json.dumps(result if a.command=='prepare' else dict(pass_=result['pass_'],command=a.command,production_adoption=False),allow_nan=False,sort_keys=True))
    return 0 if result['pass_'] is True else 1
if __name__=='__main__':raise SystemExit(main())
