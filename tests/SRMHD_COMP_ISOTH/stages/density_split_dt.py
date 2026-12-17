#!/usr/bin/env python3
"""Frozen nonforcing mature-state time-step comparison; no solver or scheduler."""
import argparse
import copy
import hashlib
import importlib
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
SPEC=HERE/'density_split_dt_spec.json'
SPEC_SHA256='44e69090f23ebd629334ac8c8aed0006137267f49ef3f3edccc15870ebeb7fc3'
SCHEMA='srmhd-density-split-dt-input-v1'
RUN_SCHEMA='srmhd-density-split-dt-result-v1'
CASEFILE='cases_density_split_dt.txt'
CONTEXT='dt_context.json'
POSTCHECK='postcheck_density_split_dt.json'
SUMMARY='summary_density_split_dt.json'
sp=importlib.util.spec_from_file_location('_density_split_driven_metadata',HERE/'density_split_driven.py')
E=importlib.util.module_from_spec(sp);sp.loader.exec_module(E)
need,plain,relative,safe=E.need,E.plain,E.relative,E.safe
descriptor,strict_json,pinned=E.descriptor,E.strict_json,E.pinned
write_json,write_new,copy_new=E.write_json,E.write_new,E.copy_new
FIELDS,INPUTS=E.FIELDS,E.INPUTS


def read_spec():return pinned(SPEC,SPEC_SHA256)
def case_names():return list(read_spec()['case_names'])
def authenticate_origins():return E.authenticate_origins()
def verify_origin_snapshot(snapshot):return E.verify_origin_snapshot(snapshot)


def locations(runs=None,run=None,context=None):
    wanted=plain(ROOT/read_spec()['output'])
    if runs is not None:need(plain(runs)==wanted,'noncanonical dt run root')
    if run is not None:
        p=plain(run);need(p.parent==wanted and p.name in case_names(),'noncanonical dt case')
    if context is not None:need(plain(context)==wanted/CONTEXT,'noncanonical dt context')
    return wanted


def compute_guard(environ=None,system=None,isolated=None,no_bytecode=None,root=None,cwd=None):
    e=os.environ if environ is None else environ;r=plain(ROOT if root is None else root)
    need((sys.flags.isolated if isolated is None else isolated)==1 and bool(sys.dont_write_bytecode if no_bytecode is None else no_bytecode),'compute requires -I -B')
    need((platform.system() if system is None else system)=='Linux' and str(r)==read_spec()['remote_root'] and plain(Path.cwd() if cwd is None else cwd)==r,'dedicated compute root/cwd required')
    need(e.get('NSLOTS')=='4' and e.get('NHOSTS')=='1' and re.fullmatch('[1-9][0-9]*',e.get('JOB_ID','')),'allocated4slots/1host required')


def restored_helper(data,rule):
    """Portable byte authority: restore exactly one approved guard line."""
    old,new=rule['old_guard_line'].encode(),rule['new_guard_line'].encode()
    need(old!=new and old.endswith(b'\n') and new.endswith(b'\n'),'distinct complete guard lines required')
    need(hashlib.sha256(data).hexdigest()==rule['new_sha256'],'shared helper delta bytes differ')
    need(data.count(new)==1 and data.count(old)==0,'unique approved helper guard line required')
    restored=data.replace(new,old,1)
    need(hashlib.sha256(restored).hexdigest()==rule['old_sha256'],'original helper full bytes not restored')
    return restored


def helper_authority():
    s=read_spec();rule=s['helper_delta'];p=safe(ROOT,rule['path'])
    need(rule['old_sha256']==s['baseline_sources'][rule['path']],'original helper baseline pin differs')
    restored_helper(p.read_bytes(),rule)


def source_authority(path,pin):
    s=read_spec();sources=pinned(path,pin)
    need(type(sources) is dict and len(sources)==344 and set(sources)==set(s['runtime_source_paths']),'exact344 runtime source pool required')
    for n,h in sources.items():
        relative(n);need(type(h) is str and re.fullmatch('[0-9a-f]{64}',h) and descriptor(safe(ROOT,n))['sha256']==h,'runtime source changed')
    delta=s['helper_delta']
    need(all(sources[n]==(delta['new_sha256'] if n==delta['path'] else h) for n,h in s['baseline_sources'].items()),'baseline340 or guard-only exception differs')
    helper_authority()
    return sources


def packages():
    compute_guard();helper_authority()
    if str(HERE) not in sys.path:sys.path.insert(0,str(HERE))
    Q=importlib.import_module('density_split_native');need(plain(Q.__file__)==HERE/'density_split_native.py','shared checker origin differs')
    q=Q.packages()
    for key,name in dict(G='gen_ic',C='srmhd_case',S3='srmhd_rhs3d',R='srmhd_reg',K='check_driven_perf').items():need(plain(getattr(q,key).__file__)==HERE/(name+'.py'),'scientific helper origin differs')
    return Q,q


def expected_case(name):
    s=read_spec();row=next((r for r in s['matrix'] if r['case']==name),None);need(row is not None,'unknown dt case')
    cj=copy.deepcopy(s['physics']);cj.update(row)
    cj.update(schema=SCHEMA,N=64,grid=[64]*3,nproc=4,dims=[2,2],dt=s['physics']['dt']/row['dt_div'],
        t_end=128*s['physics']['dt'],profile='mature',diffusion='hyper',variant=row['method'],
        density_diffusion_form='log' if row['method']=='log' else 'split_D',budget_columns=22 if row['method']=='log' else 24,
        dissip=copy.deepcopy(s['physics']['hyper']),reg_on=True,forcing=False,expected_rejection=False,rejection_marker=None,
        exe=str(Path(s['authorities']['binary']['root'])/s['binary']['path']),exe_sha256=s['binary']['sha256'],
        spec_sha256=SPEC_SHA256,scientific_verdict='not_assessed',production_adoption=False)
    need(cj['nstep']*cj['dt']==cj['t_end'],'exact common terminal time differs')
    return cj


def namelist(cj,C):
    nml=C.make_nml(ic=('restart',{}),mpi=cj['mpi'],box=dict(nlx=64,nly=64,nlz=64,pruned=False),
        time=dict(dt=cj['dt'],nstep=cj['nstep'],cfl=.5,reset_method="'stop'"),phys=dict(theta=cj['theta'],**cj['dissip']),
        num=dict(filter_lnD=False,filter_mom=True,filter_mag=True,rec_tol=cj['rec_tol'],rec_maxit=cj['rec_maxit'],s_abort=cj['s_abort'],density_diffusion_form="'"+cj['density_diffusion_form']+"'"),
        sr_diag=dict(write_intvl_cons=0.,budget=True),diag=dict(write_intvl=0.,write_intvl_2D=0.,write_intvl_3D=0.),force=copy.deepcopy(read_spec()['fixed_forcing']))
    nml['forced_fields']={}
    nml['reg_parameters']=copy.deepcopy(cj['reg'])
    return nml


def executed_input(run,cj,C):
    wanted=C.render(namelist(cj,C)).splitlines();actual=safe(run,'calliope_run.in').read_text().splitlines()
    need(len(wanted)==len(actual),'executed input line count differs');count=0
    for a,b in zip(actual,wanted):
        if re.fullmatch(r'\s*max_wall_time\s*=.*',b):
            m=re.fullmatch(r'\s*max_wall_time\s*=\s*([+0-9.eEdD-]+)\s*',a)
            need(m is not None and math.isfinite(float(m[1].lower().replace('d','e'))) and float(m[1].lower().replace('d','e'))>0,'executed wall limit invalid');count+=1
        else:need(a==b,'executed physical/forcing input differs')
    need(count==1,'one executed wall limit required')


def process_metadata(run,cj,status):
    a,p=strict_json(safe(run,'attempt.json')),strict_json(safe(run,'process_exit.json'))
    need(a==dict(ordinal=case_names().index(run.name)+1,native_runs=1,resolved_origin_exe=cj['exe'],exe_sha256=cj['exe_sha256'],nstep=cj['nstep'],input_sha256=descriptor(safe(run,'calliope.in'))['sha256'],retry=False,independent_zero_origin=True),'native attempt authority differs')
    need(set(p)=={'status','timed_out','elapsed_s'} and type(p['status']) is int and p['status']==0 and p['timed_out'] is False and type(p['elapsed_s']) in (int,float) and math.isfinite(p['elapsed_s']) and p['elapsed_s']>=0 and status=='exit 0','native process failed/timed out')
    return dict(attempt=a,process=p)


def prepare(source_manifest,source_sha256,out_dir):
    compute_guard();out=locations(runs=out_dir);need(not out.exists() and out.parent.is_dir(),'fresh canonical output required')
    source_authority(source_manifest,source_sha256);origins,snapshot=E.origin_data();binary=E.binary_authority(origins);s=read_spec()
    need(s['authorities']==E.read_spec()['authorities'] and s['binary']==E.read_spec()['binary'],'fixed origin authority differs')
    donor=origins['donor']['root'];source=donor/s['donor_case']/'restart';zero=safe(donor,s['donor_case']+'/ic/time.dat')
    donor_case=strict_json(safe(donor,s['donor_case']+'/case.json'))
    need(all(donor_case[k]==v for k,v in s['physics'].items()),'original mature physical controls differ')
    need(E.read_time(zero)==[0.,0.],'derived clock must start at zero')
    Q,q=packages();out.mkdir()
    try:
        copy_new(source_manifest,out/'runtime_source_manifest.json');write_json(out/'origin_snapshot.json',snapshot)
        initials={};common=None
        for name in case_names():
            cj=expected_case(name);run=out/name;run.mkdir();(run/'ic').mkdir()
            for f in FIELDS:copy_new(safe(source,f+'.dat'),run/'ic'/(f+'.dat'))
            copy_new(zero,run/'ic/time.dat');g,u=E.read_ic(run,cj,q)
            m=Q.make_map(cj,g);filtered=m.filter_state(u);p=m.prim(filtered);mon=m.monitors(p)
            report=dict(conserved_fourier_max_abs_by_field={f:float(q.np.abs(filtered[i]-u[i]).max()) for i,f in enumerate(FIELDS)},classification='reported_only')
            try:
                raw=m.prim(u);report['primitive']=dict(available=True,max_abs={k:float(q.np.abs(p[k]-raw[k]).max()) for k in ('D','rho','W','v','B','S')})
            except (ValueError,q.S3.MapError,FloatingPointError) as error:report['primitive']=dict(available=False,reason=type(error).__name__)
            physical=dict(M0=mon['M'],E0=mon['E'],filter_report=report)
            need(common is None or common==physical,'same raw IC/filter physical initial state differs');common=physical
            initial=dict(physical,initial_cons=m.cons_row(0.,cj['dt'],mon,mon['M']));initials[name]=initial;cj['initial']=initial
            write_json(run/'case.json',cj);write_new(run/'nproc','4\n');write_new(run/'exe',binary['path']+'\n');write_new(run/'calliope.in',q.C.render(namelist(cj,q.C)))
        write_new(out/CASEFILE,'\n'.join(case_names())+'\n')
        provenance=dict(field_source=str(source),fields={f:descriptor(safe(source,f+'.dat')) for f in FIELDS},original_time=dict(path=str(source/'time.dat'),**descriptor(source/'time.dat'),values=E.read_time(source/'time.dat')),derived_zero_time=dict(path=str(zero),**descriptor(zero)),original_trajectory_continuation=False,forcing=False)
        write_json(out/'input_provenance.json',provenance)
        names={'runtime_source_manifest.json','origin_snapshot.json','input_provenance.json',CASEFILE}|{n+'/'+leaf for n in case_names() for leaf in INPUTS}
        context=dict(schema=SCHEMA,pass_=True,spec_sha256=SPEC_SHA256,source_manifest_sha256=source_sha256,case_names=case_names(),binary=binary,origin_snapshot=snapshot,input_snapshot={n:descriptor(safe(out,n)) for n in names},initials=initials,forcing=False,common_terminal_time=expected_case(case_names()[0])['t_end'],native_executions=0,build_executions=0,production_adoption=False)
        write_json(out/CONTEXT,context);pin=descriptor(out/CONTEXT)['sha256'];verify(out,out/CONTEXT,pin,True)
        need(verify_origin_snapshot(snapshot)['pass_'],'origin changed during prepare')
        return dict(pass_=True,runs=str(out),context=str(out/CONTEXT),sha256=pin,cases=6,native_executions=0,build_executions=0)
    except Exception as error:
        write_json(out/'prepare_failure.json',dict(pass_=False,error_type=type(error).__name__,message=str(error)[:180],partial_outputs_preserved=True,production_adoption=False));raise


def read_context(runs,context,pin,fresh=False):
    compute_guard();locations(runs=runs,context=context);runs=plain(runs);d=pinned(context,pin)
    need(d['schema']==SCHEMA and d['pass_'] is True and d['spec_sha256']==SPEC_SHA256 and d['case_names']==case_names() and d['forcing'] is False and d['production_adoption'] is False,'canonical context differs')
    need(d['common_terminal_time']==expected_case(case_names()[0])['t_end'] and set(d['initials'])==set(case_names()),'common terminal/initial case set differs')
    initial0=d['initials'][case_names()[0]]
    for name in case_names():
        initial=d['initials'][name]
        need(all(initial[k]==initial0[k] for k in ('M0','E0','filter_report')) and
             initial['initial_cons'][:1]+initial['initial_cons'][2:]==initial0['initial_cons'][:1]+initial0['initial_cons'][2:] and
             initial['initial_cons'][1]==expected_case(name)['dt'],'common zero-origin physical row differs')
    source_authority(safe(runs,'runtime_source_manifest.json'),d['source_manifest_sha256']);origins,snapshot=E.origin_data();need(snapshot==d['origin_snapshot'] and E.binary_authority(origins)==d['binary'],'origin/binary authority changed')
    expected={'runtime_source_manifest.json','origin_snapshot.json','input_provenance.json',CASEFILE}|{n+'/'+leaf for n in case_names() for leaf in INPUTS}
    need(set(d['input_snapshot'])==expected,'immutable input leaf set differs')
    for n,h in d['input_snapshot'].items():need(descriptor(safe(runs,n))==h,'immutable input changed')
    need(strict_json(runs/'origin_snapshot.json')==snapshot and (runs/CASEFILE).read_text().splitlines()==case_names(),'origin snapshot or case order differs')
    need({p.name for p in runs.iterdir() if p.is_dir()}==set(case_names()),'exact case directories required')
    if fresh:need({p.name for p in runs.iterdir()}=={CONTEXT,'runtime_source_manifest.json','origin_snapshot.json','input_provenance.json',CASEFILE}|set(case_names()),'run root not fresh')
    Q,q=packages();s=read_spec();donor=origins['donor']['root'];source=donor/s['donor_case']/'restart';zero=safe(donor,s['donor_case']+'/ic/time.dat')
    for name in case_names():
        run=runs/name;cj=strict_json(safe(run,'case.json'));wanted=expected_case(name)
        need(set(cj)==set(wanted)|{'initial'} and all(cj[k]==v for k,v in wanted.items()) and cj['initial']==d['initials'][name],'canonical case differs')
        need((run/'nproc').read_text()=='4\n' and (run/'exe').read_text()==d['binary']['path']+'\n' and (run/'calliope.in').read_text()==q.C.render(namelist(cj,q.C)),'canonical physical/exe/forcing input differs')
        E.ic_leaves(run)
        for f in FIELDS:need(descriptor(safe(run,'ic/'+f+'.dat'))==descriptor(safe(source,f+'.dat')),'mature donor field differs')
        need(descriptor(safe(run,'ic/time.dat'))==descriptor(zero),'derived zero clock differs')
        if fresh:need({p.name for p in run.iterdir()}=={'ic','case.json','calliope.in','nproc','exe'},'case not fresh')
    return d,Q,q


def verify(runs,context,pin,fresh=False):
    read_context(runs,context,pin,fresh)
    return dict(pass_=True,cases=6,fresh=bool(fresh),native_executions=0,production_adoption=False)


def signed_report(run,cj,np):
    cons=np.atleast_2d(np.loadtxt(safe(run,'conservation.dat')));b=np.atleast_2d(np.loadtxt(safe(run,'budget.dat')));dt=b[:,1]
    integral=lambda v:float(np.sum(v*dt));corr=b[:,-2:] if cj['method']=='split' else np.zeros((cj['nstep'],2))
    columns=list(range(2,18))+list(range(20,cj['budget_columns']));alias=b[:,9]-b[:,20]-corr[:,1]
    result=dict(mass_change=float(cons[-1,2]-cons[0,2]),mass_drift_over_M0=float((cons[-1,2]-cons[0,2])/cons[0,2]),native_M0=float(cons[0,2]),N_inclusive=integral(b[:,3]),IF=integral(b[:,4]),direct_RJD_mass=integral(b[:,21]),correction_mass=integral(corr[:,0]),mass_time_residual=integral(b[:,5]),energy_change=float(cons[-1,7]-cons[0,7]),energy_N_inclusive=integral(b[:,7]),energy_IF=integral(b[:,10]),qW=integral(b[:,8]),direct_RJD_energy=integral(b[:,20]),correction_energy=integral(corr[:,1]),pure_alias=integral(alias),energy_time_residual=integral(b[:,11]),rate_columns_one_based=[i+1 for i in columns],signed_integral_by_column=[integral(b[:,i]) for i in columns],endpoint_energies_not_rates=[float(b[0,18]),float(b[-1,19])],mass_telescoping_error=integral(b[:,2])-float(cons[-1,2]-cons[0,2]),energy_telescoping_error=integral(b[:,6])-float(cons[-1,7]-cons[0,7]),correction_and_RJD_inside_N=True,classification='reported_only',finite_dt_exact_mass_claim=False)
    result.update(semidiscrete_mass_rate_max_abs=float(np.abs(b[:,3]+b[:,4]).max()),integral_N_plus_IF=integral(b[:,3]+b[:,4]))
    return E.json_finite_record(result)


def check(run,context,pin):
    compute_guard();locations(run=run,context=context);run=plain(run)
    result=dict(schema=RUN_SCHEMA,case=run.name,pass_=False,notes=[],native_status=dict(state='not_established'),scientific_verdict='not_assessed',production_adoption=False)
    try:
        d,Q,q=read_context(run.parent,context,pin);cj=strict_json(safe(run,'case.json'));executed_input(run,cj,q.C)
        text=safe(run,'calliope.out.std').read_text(errors='replace');status=safe(run,'exit_status').read_text().strip();complete=status=='exit 0' and Q.STEPS_RE.findall(text)==[str(cj['nstep'])]
        failure=q.K.parse_failure(text,status,complete=complete);failure=json.loads(json.dumps(failure,allow_nan=True),parse_constant=lambda v:v)
        result['native_status']=dict(state='complete' if complete else 'failed_or_incomplete',complete=complete,exit_status=status,failure=failure,density_correction=E.failure_evidence(run,text))
        need(complete and failure['cause'] is None,'normal complete native execution required');process=process_metadata(run,cj,status)
        need(re.findall(r'forcing: nk_stir = (\d+) modes per field, stir_seed = (\d+)',text)==[('0','314159')],'disabled zero-mode forcing initialization differs')
        g,u=E.read_ic(run,cj,q);body=Q.check_outputs(run,cj,g,u)
        result['implementation_check']=body
        if body['pass_'] is not True:
            result['failure_scope']='coverage_unmet' if any('required active/inactive RJD' in n for n in body.get('notes',[])) else 'existing_implementation_gate_failed'
            need(False,'existing nonforcing checker did not pass')
        report=signed_report(run,cj,q.np)
        m=Q.make_map(cj,g);_,final=q.K.read_state(run,cj);mon0=m.monitors(m.prim(m.filter_state(u)));mon1=m.monitors(m.prim(final))
        cons=q.np.atleast_2d(q.np.loadtxt(safe(run,'conservation.dat')))
        q.K.physical_rows(cons[[0]],q.np.asarray([cj['initial']['initial_cons']]),max(abs(mon0['M']),abs(mon0['E']),1.))
        details=dict(signed_budget=report,process_metadata=process,context_sha256=pin,state_observations=dict(scope='recovered initial/final and native saved endpoints; not all-stage extrema',recovered_initial={k:mon0[k] for k in ('rho_min','rho_max','D_min','D_max','W_max','v_max')},recovered_final={k:mon1[k] for k in ('rho_min','rho_max','D_min','D_max','W_max','v_max')},native_saved=dict(rho_min=float(cons[:,17].min()),rho_max=float(cons[:,18].max()),D_min=float(cons[:,19].min()),D_max=float(cons[:,20].max()),W_max=float(cons[:,21].max()),v_max=float(cons[:,22].max()))),observed_sha256={n:descriptor(safe(run,n))['sha256'] for n in ('conservation.dat','budget.dat','cfl.dat','reg.dat','calliope.out.std','calliope_run.in','exit_status','attempt.json','process_exit.json')+tuple('restart/'+f+'.dat' for f in FIELDS+('time',))})
        E.json_finite_record(details);need(verify_origin_snapshot(d['origin_snapshot'])['pass_'],'origin changed during check');result.update(details,pass_=True)
    except Exception as error:result['pass_']=False;result['notes'].append(type(error).__name__+': '+str(error)[:180])
    return result


def scalar_ratio(a,b):return a/b if b else None


def self_convergence(runs,Q,q):
    np=q.np;answer=[]
    for method in ('log','split'):
        states=[]
        for n in (128,256,512):
            cj=expected_case(method+'_n'+str(n));g,u=q.K.read_state(runs/cj['case'],cj);p=Q.make_map(cj,g).prim(u)
            states.append(dict(lnrho=np.log(p['rho']),velocity=p['v'],magnetic_over_fixed_donor_B0=p['B']/cj['B0']))
        fields={}
        for field in states[0]:
            lo=float(np.sqrt(np.mean((states[0][field]-states[1][field])**2)));hi=float(np.sqrt(np.mean((states[1][field]-states[2][field])**2)));ratio=scalar_ratio(lo,hi)
            fields[field]=dict(coarse_half_L2=lo,half_quarter_L2=hi,ratio=ratio,observed_order=math.log2(ratio) if ratio is not None and ratio>0 else None)
        answer.append(dict(method=method,fields=fields,classification='reported_only',accuracy_gate=False,roundoff_recovery_sensitivity=True,interpolation=False))
    return E.json_finite_record(answer)


def analyze(runs,context,pin):
    compute_guard();locations(runs=runs,context=context);runs=plain(runs);d,Q,q=read_context(runs,context,pin);records=[]
    for name in case_names():
        row=check(runs/name,context,pin);records.append(row)
        if row['pass_'] is not True:break
    passed=len(records)==6 and all(r['pass_'] is True for r in records);convergence=None;notes=[]
    if passed:
        try:convergence=self_convergence(runs,Q,q)
        except Exception as error:passed=False;notes.append(type(error).__name__+': '+str(error)[:180])
    return dict(schema=RUN_SCHEMA,pass_=passed,cases=records,context_sha256=pin,self_convergence=convergence,notes=notes,native_runs_observed=sum((runs/n/'attempt.json').is_file() for n in case_names()),build_executions=0,forcing=False,same_common_terminal_time=True,old_driven_problem_is_same_convergence_series=False,scientific_verdict='not_assessed',production_adoption=False)


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__);sub=parser.add_subparsers(dest='command',required=True)
    p=sub.add_parser('prepare')
    for k in ('source-manifest','out-dir'):p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--source-sha256',required=True)
    p=sub.add_parser('verify');p.add_argument('--runs',type=Path,required=True);p.add_argument('--fresh',action='store_true')
    p=sub.add_parser('check');p.add_argument('run',type=Path)
    p=sub.add_parser('analyze');p.add_argument('--runs',type=Path,required=True)
    for cmd in ('verify','check','analyze'):
        p=sub.choices[cmd];p.add_argument('--context',type=Path,required=True);p.add_argument('--sha256',required=True)
    a=parser.parse_args(argv)
    if a.command=='prepare':locations(runs=a.out_dir);result=prepare(a.source_manifest,a.source_sha256,a.out_dir)
    elif a.command=='verify':locations(runs=a.runs,context=a.context);result=verify(a.runs,a.context,a.sha256,a.fresh)
    elif a.command=='check':locations(run=a.run,context=a.context);result=check(a.run,a.context,a.sha256);write_json(a.run/POSTCHECK,result)
    else:locations(runs=a.runs,context=a.context);result=analyze(a.runs,a.context,a.sha256);write_json(a.runs/SUMMARY,result)
    print(json.dumps(result if a.command=='prepare' else dict(pass_=result['pass_'],command=a.command,production_adoption=False),allow_nan=False,sort_keys=True))
    return 0 if result['pass_'] is True else 1
if __name__=='__main__':raise SystemExit(main())
