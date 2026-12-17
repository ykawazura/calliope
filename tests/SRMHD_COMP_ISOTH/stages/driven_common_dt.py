#!/usr/bin/env python3
"""Fresh N64/N128 weak-driven comparison at common dt, with pinned donors.

All NumPy/recovery work requires a compute allocation. This workflow reuses
the independently validated 3f559fe binary; it neither builds nor submits it.
Old fixed-binary workflows and their decisions remain immutable.
"""
import argparse
import copy
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
RUNS=ROOT/'tests/SRMHD_COMP_ISOTH/runs/driven_dyadic_dt_20261210'
REF=RUNS.with_name(RUNS.name+'_reference')
NAMES=('cold_N64_chi0p01_8TA','cold_N128_chi0p01_8TA')
NSTEPS,PER_TA,SOURCE_COUNT=13312,1664,334
SCHEMA='srmhd-driven-common-dt-input-v2'
RESULT='srmhd-driven-common-dt-result-v2'
CASEFILE='cases_driven_dyadic_dt.txt'
POSTCHECK='postcheck_driven_common_dt.json'
SUMMARY='summary_driven_common_dt.json'
COMMIT='3f559fe223b5b137320a916e57d0d63f3e26d521'
BINARY=dict(path='bin/calliope_srmhd_bmean_3f559fe223b5',size=21237736,
            sha256='a5673f2d3306611662d007411c636c6895e026e5ef5577495f1188bad64b994c',
            md5='21bd6ba75508b0dca3b477cda4fd08ee')
BUILD_PIN='e1b6378b5726a9b10f8ca2e8122fa7f5c036f62ba8f1673d6838f9059d839fd2'
COMPILED_PIN='198491a8d174fb8ce3cd48bb003abfc5ad8df3638d145732b0d19c43612f883d'
COMPILED_RAW_PIN='6acd5054b18fd0e2829cfc8860689f26a0b7239d1d72f868bcde4067ba0cf1c6'
ORIGIN_NAMES={'64':'calliope_srmhd_driven_weak_20261209',
              '128':'calliope_srmhd_driven_n128_probe_fix_20261210',
              'compiled':'calliope_srmhd_monitor_bmean_20261210'}
DONORS={'64':dict(run='tests/SRMHD_COMP_ISOTH/runs/driven_weak_20261209',case='cold_N64_chi0p01',
                 manifest_sha256='6c76153f636f197e73a487fe106523f0c9fe68c6e84dbac013185592b03dc90c'),
        '128':dict(run='tests/SRMHD_COMP_ISOTH/runs/driven_n128_probe_20261209',case='cold_N128_n100',
                  manifest_sha256='df6248f8655f002ea67f338427a7d5a622c03508efdfd81bd7fe3ffee6904c4a')}
RATE_COLS=list(range(2,18))+list(range(20,27))


def need(ok,message):
    if not ok:raise ValueError(message)


def plain(path,file=True):
    p=Path(os.path.abspath(path))
    need(not any(q.is_symlink() for q in (p,*p.parents)) and (not file or p.is_file()),'required plain artifact missing/aliased')
    return p


def safe(base,rel):
    p=Path(rel)
    need(isinstance(rel,str) and bool(rel) and not p.is_absolute() and p.as_posix()==rel and '..' not in p.parts and '\\' not in rel,'unsafe relative artifact')
    return plain(Path(base)/rel)


def digest(path,algorithm='sha256'):
    h=hashlib.new(algorithm)
    with plain(path).open('rb') as f:
        for block in iter(lambda:f.read(1<<20),b''):h.update(block)
    return h.hexdigest()


def pinned(path,pin):
    need(isinstance(pin,str) and re.fullmatch('[0-9a-f]{64}',pin) is not None and digest(path)==pin,'external SHA authority differs')
    return json.loads(plain(path).read_text())


def write(path,data):
    path=plain(path,file=False);need(not path.exists() and path.parent.is_dir(),'preserve existing output')
    with path.open('x') as f:json.dump(data,f,indent=2,allow_nan=False);f.write('\n')


def guard():
    need(os.environ.get('NSLOTS')=='4' and os.environ.get('NHOSTS')=='1' and re.fullmatch('[1-9][0-9]*',os.environ.get('JOB_ID','')) is not None,'compute allocation4slots/1host required')
    need(sys.flags.isolated==1 and sys.dont_write_bytecode,'Python -I -B required')
    for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[name]='1'


def science():
    guard();sys.path.insert(0,str(HERE))
    import numpy as np
    import gen_driven_perf as P
    import check_driven_perf as K
    import driven_grid as G
    import driven_n128_probe as W
    return np,P,K,G,W


def protocol():
    intervals=[('2_3TA',2,3),('3_4TA',3,4),('2_4TA',2,4),('0_4TA',0,4),
               ('4_5TA',4,5),('5_6TA',5,6),('6_7TA',6,7),('7_8TA',7,8),('4_8TA',4,8),('0_8TA',0,8)]
    return dict(schema='srmhd-driven-common-dt-protocol-v2',case_order=list(NAMES),grids=[64,128],
        theta=.01,sigma0=10.,A=.1,chi=.01,nproc=4,dims=[2,2],steps_per_TA=PER_TA,nstep=NSTEPS,nominal_t_end_TA=8,
        steps_per_TA_scope='nominal label only; actual time/TA uses quantized dt',
        seed=314159,initial_seed=20261103,initial_grid0=16,forcing_modes=25,component_raw_records=2*NSTEPS+1,
        compiled_commit=COMMIT,binary=dict(BINARY),compiled_source_files=327,runtime_source_files=SOURCE_COUNT,
        windows=[dict(name=n,start_step=a*PER_TA,end_step=b*PER_TA) for n,a,b in intervals],
        averages='closed state trapezoid/RMS; half-open RK rates and stage1; fixed initial M0/EdB0/B0/h/V',
        rates_one_based=[i+1 for i in RATE_COLS],
        initial='copy pinned donor rawIC and NPY bytes; post-mask common integer modes at existing1e-12 scale; no regeneration',
        forcing='actual common source full OU/RNG trace within compiler build and selected projected/cache samples; not native all-step force dump or MPI implementation test',
        prefix='not applicable to original N128200 or old N64: fixed dt changed explicitly; originals and their decisions remain unchanged',
        clock=dict(policy='floor dyadic for exact fixed-step accumulation',nominal_dt='T_A/1664',
                   significand_bits=53-(NSTEPS-1).bit_length(),origin='tt=tsc=0',fixed_dt=True,
                   integer_bound='steps*mantissa_integer<2**53',relative_reduction_bound_exclusive='2**-38',
                   nominal_end_TA=8,actual_end='nstep*quantized_dt; record actual t_end/T_A',
                   scope='normal finite zero-origin constant dt only; fractional RK OU increments not claimed exact',
                   original_nominal_negative_control='must still fail unchanged1e-9*dt gate; never reclassified'),
        physics='existing physical/recovery/clock/CFL/allstage RJD gates; no new mass/amplitude/active threshold',
        interpretation='one matched stochastic path; grid plus N-dependent hyper/RJD sensitivity, not fixed-operator spatial convergence or pure time convergence',
        hyper='existing rule k^8/kc(N)^7, kc64=21/kc128=42; fixed-mode coefficient fine/coarse=1/128',
        scientific_verdict='not_assessed',resume=False,
        preflight=dict(resource='cpu_4',slots=4,h_rt_s=900,budget_minutes=12,points_upper=.003,core_h_upper=1.,max_jobs=1,
                       native_solver_runs=0,first_gate='actual native tt/tsc clock component then Python all13313times at existing1e-9*dt, with original nominal negative control; failfast',retry=False,resume=False),
        job=dict(resource='cpu_4',slots=4,h_rt_s=43200,budget_minutes=717,points_upper=.144,core_h_upper=48.,max_jobs=1,retry=False))


def protocol_sha():
    return hashlib.sha256(json.dumps(protocol(),sort_keys=True,separators=(',',':')).encode()).hexdigest()


def verify_sources(path,pin,root=ROOT):
    data=pinned(path,pin);need(isinstance(data,dict) and len(data)==SOURCE_COUNT,'complete334-file runtime source authority required')
    for rel,h in data.items():need(digest(safe(root,rel))==h,'runtime source changed: '+rel)
    return data


def binary_info(build,root=ROOT):
    need(build.get('schema')=='srmhd-monitor-bmean-build-v1' and build.get('pass_') is True and build.get('commit')==COMMIT and
         build.get('source_files')==327 and build.get('source_manifest_sha256')==COMPILED_PIN and
         build.get('source_unchanged') is True and build.get('dependencies_unchanged') is True and build.get('binary')==BINARY,'fixed validated compiled authority differs')
    path=safe(root,BINARY['path'])
    need(path.stat().st_size==BINARY['size'] and os.access(path,os.X_OK) and digest(path)==BINARY['sha256'] and digest(path,'md5')==BINARY['md5'],'fixed3f binary bytes/permissions differ')
    return dict(BINARY)


def origins(data=None):
    mapping=data if data is not None else {k:str(ROOT.parent/n) for k,n in ORIGIN_NAMES.items()}
    need(set(mapping)==set(ORIGIN_NAMES),'exact donor/compiled origins required');out={}
    for key,name in ORIGIN_NAMES.items():
        path=plain(mapping[key],file=False);need(path.is_dir() and path.name==name,'fixed original origin differs');out[key]=path
    need(len({p.parent for p in out.values()})==1,'origins must share original group directory')
    return out


def donor(key,roots):
    spec=DONORS[key];root=roots[key];run=root/spec['run']/spec['case'];ref=root/(spec['run']+'_reference')
    d=pinned(ref/'manifest.json',spec['manifest_sha256']);cj=json.loads(safe(run,'case.json').read_text())
    need(cj['N']==int(key) and cj['theta']==.01 and cj['sigma0']==10. and cj['A']==.1 and cj['forcing']['chi']==.01,'fixed donor physical controls differ')
    for rel in ('case.json','calliope.in','nproc','exe')+tuple('ic/'+f+'.dat' for f in ('lnD','sx','sy','sz','bx','by','bz','time')):
        need(digest(safe(run,rel),'md5')==d['input_snapshot'][spec['case']+'/'+rel],'original donor input changed')
    desc=d['reference'];need(digest(safe(ref,desc['filename']))==desc['file_sha256'],'original donor NPY changed')
    if key=='64':
        old=pinned(root/spec['run']/'summary_driven_weak.json','16b1c68cfb1eb89fd5d55f210e8e50c8ae4fdc1fa4532b9b97d46ba0f42bab0f')
        need(old['pass_'] is True,'original weak decision differs')
    else:
        raw=pinned(root/'audit/transfer_manifest.json','66318a2af9d6b8bb1f8f00ebc1534d6fa0f83e8f3a018b96bded5349e32668c1')
        for rel in (spec['run']+'/summary_driven_n128_probe.json',spec['run']+'/cold_N128_n100/postcheck_driven_n128_probe.json'):
            need(digest(safe(root,rel))==raw['files'][rel]['sha256'] and json.loads(safe(root,rel).read_text())['pass_'] is False,'original failed decision differs')
        need(not (root/spec['run']/'cold_N128_n200/calliope.out.std').exists(),'original failed pilot200 was started')
    return run,ref,d,cj


def clock_plan(nominal_dt,nstep=NSTEPS):
    """Compute-only dyadic floor; the original nominal clock is a separate control."""
    guard()
    need(sys.float_info.radix==2 and sys.float_info.mant_dig==53,'binary64 significand required')
    need(type(nstep) is int and 1<=nstep<2**53,'positive exactly bounded integer step count required')
    need(type(nominal_dt) is float and math.isfinite(nominal_dt) and nominal_dt>=sys.float_info.min,'normal finite positive nominal dt required')
    ceil_log2=(nstep-1).bit_length();bits=53-ceil_log2
    need(bits>=1,'insufficient significand budget')
    mantissa,frexp_exponent=math.frexp(nominal_dt)
    integer=math.floor(math.ldexp(mantissa,bits));exponent=frexp_exponent-bits
    dt=math.ldexp(integer,exponent);final=nstep*dt;nominal_final=nstep*nominal_dt
    product=nstep*integer
    need(0<integer<2**bits and product<2**53,'integer significand accumulation bound failed')
    need(sys.float_info.min<=dt<=nominal_dt and math.isfinite(final) and final>=sys.float_info.min
         and math.isfinite(nominal_final),'normal finite dyadic dt/end required')
    return dict(policy='floor dyadic for exact fixed-step accumulation',nominal_dt=nominal_dt,dt=dt,
        nominal_dt_hex=nominal_dt.hex(),dt_hex=dt.hex(),steps=nstep,significand_bits=bits,
        mantissa_integer=integer,exponent=exponent,frexp_exponent=frexp_exponent,
        relative_change=(dt-nominal_dt)/nominal_dt,relative_change_definition='(dt-nominal_dt)/nominal_dt',
        nominal_t_end=nominal_final,t_end=final,
        bitproof=dict(radix=2,mant_dig=53,ceil_log2_steps=ceil_log2,max_product_integer=product,integer_limit_exclusive=2**53,
            integer_bound_satisfied=product<2**53,normal_dt=True,normal_t_end=True,
            zero_origin_fixed_step_only=True,exact_additions_from_zero=True))


def expected_case(N,P):
    need(N in (64,128),'canonical grid required')
    cj=copy.deepcopy(P.expected_case('cold_N64_n110'));h=cj['h'];TA=cj['T_A']
    clock=clock_plan(TA/PER_TA);dt=clock['dt']
    kc=max(k for k in range(N//2+1) if 3*k<N);ch=kc*(3.*(N//2)**2/kc**2)**4
    dl=2*math.pi/N;k2=3.*(N//2-1)**2;adv=.5/(3*N/(2*math.pi));reg=2./(.5*dl*k2)
    cj.update(schema=SCHEMA,test='driven_common_dt',case=NAMES[(64,128).index(N)],N=N,grid=[N]*3,nstep=NSTEPS,
        dt=dt,t_end=clock['t_end'],clock_plan=clock,nominal_dt=clock['nominal_dt'],
        nominal_t_end=clock['nominal_t_end'],nominal_t_end_TA=8,actual_t_end_TA=clock['t_end']/TA,
        dt_definition='floor dyadic(T_A/1664) at39significantbits; fixed zero-origin dt',volume=(2*math.pi)**3,c_h=ch,k_c=kc,hyper=P.S3.hyper(ch),
        layout=P.O.layout_guard(N,N,N,nproc=4,dims=(2,2)),dt_adv=adv,dt_reg=reg,
        bounds=dict(Delta=dl,K2max=k2,dt_adv=adv,dt_reg=reg,dt_over_adv=dt/adv,dt_over_reg=dt/reg),
        exe=BINARY['path'],exe_md5=BINARY['md5'],protocol_sha256=protocol_sha(),
        interpretation=protocol()['interpretation'])
    cj['forcing'].update(chi=.01,amplitude=.01*(h+cj['B0']**2)/TA)
    full=list(range(N//2+1))+list(range(-N//2+1,0))
    modes=[[x,y,z] for y in range(N//2+1) for z in full for x in full
           if abs(x)<=2 and y<=2 and abs(z)==1 and (y>0 or z>0) and 2*abs(x)<N and 2*y<N and 2*abs(z)<N]
    need(len(modes)==25,'canonical raw mode order differs')
    cj['forcing'].update(ordered_modes=modes,keep_zero_projector_mode_in_rng=True,keep_unused_fb_random_draws=True,
                         update_sequence='2dt/3 then dt/3; stage2/3 share cached2dt/3 sample')
    cj['ic_origin']='byte copy of externally pinned donor rawIC/NPY; no regeneration'
    return cj


def compiled_context(root,source_manifest,source_pin):
    build=pinned(root/'audit/build_monitor_bmean.json',BUILD_PIN)
    compiled=pinned(root/'audit/source_sha256.json',COMPILED_PIN)
    raw=pinned(root/'audit/transfer_manifest.json',COMPILED_RAW_PIN)
    need(raw['job_id']==9743152 and raw['operational_pass'] is True,'validated binary pilot provenance differs')
    need(raw['files']['audit/build_monitor_bmean.json']['sha256']==BUILD_PIN and len(compiled)==327,'compiled build source binding differs')
    summary='tests/SRMHD_COMP_ISOTH/runs/monitor_bmean_fix_20261210/summary_monitor_bmean.json'
    need(digest(safe(root,summary))==raw['files'][summary]['sha256'] and json.loads(safe(root,summary).read_text())['pass_'] is True,'validated compiled pilot summary differs')
    current=verify_sources(source_manifest,source_pin)
    # New Python/tests/README are workflow changes. All archived native build
    # inputs must still equal the already compiled3f inputs, including Makefiles.
    for name,h in compiled.items():
        if name.startswith('src/') or name in ('Makefile','Makefile.in'):
            need(current.get(name)==h,'native source changed since fixed binary build')
    binary_info(build,root)
    return build,compiled,raw


def prepare(args):
    np,P,K,G,W=science();roots=origins();build,compiled,raw=compiled_context(roots['compiled'],args.source_manifest,args.source_sha256)
    for path in (RUNS,REF,ROOT/'audit/provenance',ROOT/BINARY['path']):plain(path,file=False);need(not path.exists(),'fresh destinations required')
    RUNS.mkdir(parents=True);REF.mkdir();(ROOT/'audit/provenance').mkdir();(ROOT/'bin').mkdir(exist_ok=True)
    for src,dest in ((roots['compiled']/BINARY['path'],ROOT/BINARY['path']),
                     (roots['compiled']/'audit/build_monitor_bmean.json',ROOT/'audit/provenance/build_monitor_bmean.json'),
                     (roots['compiled']/'audit/source_sha256.json',ROOT/'audit/provenance/compiled_source_sha256.json'),
                     (roots['compiled']/'audit/transfer_manifest.json',ROOT/'audit/provenance/compiled_transfer_manifest.json')):
        shutil.copyfile(plain(src),dest)
    (ROOT/BINARY['path']).chmod(0o700);binary_info(build)
    cases={};snapshots={};references={};arrays=[];old_donors={}
    for N,name in zip((64,128),NAMES):
        src,ref,old,oldcj=donor(str(N),roots);desc=old['reference'];run=RUNS/name;run.mkdir();(run/'ic').mkdir()
        u=W._reference_array(ref,desc,N);cj=expected_case(N,P)
        for field in P.G.NAMES+('time',):shutil.copyfile(safe(src,'ic/'+field+'.dat'),run/'ic'/ (field+'.dat'))
        need(P.read_state(run,cj).tobytes()==u.tobytes(),'copied rawIC differs from fixed donor NPY')
        initial=P.inspect_state(P.G.Grid(N,N,N),u,cj)
        cj.update(initial=initial,initial_cons=initial['initial_cons'],ic_md5={f+'.dat':digest(run/'ic'/(f+'.dat'),'md5') for f in P.G.NAMES+('time',)})
        text=P.C.render(P.namelist(cj));(run/'calliope.in').write_text(text);cj['calliope_in_md5']=digest(run/'calliope.in','md5')
        write(run/'case.json',cj);(run/'nproc').write_text('4\n');(run/'exe').write_text(BINARY['path']+'\n')
        for rel in P.INPUT_FILES:snapshots[name+'/'+rel]=digest(safe(run,rel))
        shutil.copyfile(safe(ref,desc['filename']),REF/desc['filename']);references[name]=desc;cases[name]=cj;arrays.append(u)
        old_donors[str(N)]=dict(case_sha256=digest(src/'case.json'),manifest_sha256=DONORS[str(N)]['manifest_sha256'])
    initial_pair=W.initial_comparison(arrays[1],arrays[0]);del arrays
    (RUNS/CASEFILE).write_text('\n'.join(str((RUNS/n).relative_to(ROOT)) for n in NAMES)+'\n');snapshots[CASEFILE]=digest(RUNS/CASEFILE)
    data=dict(schema=SCHEMA,protocol=protocol(),protocol_sha256=protocol_sha(),case_order=list(NAMES),cases=cases,
        references=references,input_snapshot=snapshots,original_roots={k:str(v) for k,v in roots.items()},donors=old_donors,
        source_manifest_sha256=args.source_sha256,binary=dict(BINARY),compiled_build_receipt='audit/provenance/build_monitor_bmean.json',
        compiled_build_receipt_sha256=BUILD_PIN,compiled_source_manifest_sha256=COMPILED_PIN,initial_pair=initial_pair)
    write(REF/'manifest.json',data)
    verify_inputs(REF/'manifest.json',digest(REF/'manifest.json'),args.source_manifest,args.source_sha256,fresh=True)
    return dict(pass_=True,manifest_sha256=digest(REF/'manifest.json'),native_solver_runs=0)


def verify_inputs(manifest,pin,source_manifest,source_pin,fresh=False):
    np,P,K,G,W=science();current=verify_sources(source_manifest,source_pin);d=pinned(manifest,pin)
    need(plain(manifest)==REF/'manifest.json' and d['schema']==SCHEMA and d['protocol']==protocol() and d['protocol_sha256']==protocol_sha() and d['source_manifest_sha256']==source_pin and d['case_order']==list(NAMES),'fixed common-dt authority differs')
    roots=origins(d['original_roots']);build=pinned(safe(ROOT,d['compiled_build_receipt']),BUILD_PIN)
    need(d['compiled_build_receipt_sha256']==BUILD_PIN and d['compiled_source_manifest_sha256']==COMPILED_PIN and d['binary']==binary_info(build),'compiled binary binding differs')
    compiled=pinned(ROOT/'audit/provenance/compiled_source_sha256.json',COMPILED_PIN)
    raw=pinned(ROOT/'audit/provenance/compiled_transfer_manifest.json',COMPILED_RAW_PIN)
    need(raw['job_id']==9743152 and raw['operational_pass'] is True,'original validated pilot changed')
    for name,h in compiled.items():
        if name.startswith('src/') or name in ('Makefile','Makefile.in'):need(current.get(name)==h,'compiled native source authority differs')
    expected={CASEFILE}|{name+'/'+rel for name in NAMES for rel in P.INPUT_FILES}
    need(set(d['input_snapshot'])==expected,'exact input matrix required')
    for rel,h in d['input_snapshot'].items():need(digest(safe(RUNS,rel))==h,'fixed input bytes changed')
    need((RUNS/CASEFILE).read_text()=='\n'.join(str((RUNS/n).relative_to(ROOT)) for n in NAMES)+'\n','fixed case order differs')
    arrays=[]
    for N,name in zip((64,128),NAMES):
        src,ref,old,_=donor(str(N),roots);cj=json.loads(safe(RUNS/name,'case.json').read_text());wanted=expected_case(N,P)
        need(all(cj.get(k)==v for k,v in wanted.items()) and cj==d['cases'][name],'canonical case controls differ')
        need(d['references'][name]==old['reference'] and digest(src/'case.json')==d['donors'][str(N)]['case_sha256'] and d['donors'][str(N)]['manifest_sha256']==DONORS[str(N)]['manifest_sha256'],'fixed donor/reference identity differs')
        u=W._reference_array(REF,d['references'][name],N)
        need(P.read_state(RUNS/name,cj).tobytes()==u.tobytes(),'fixed NPY/rawIC mismatch')
        need(P.C.render(P.namelist(cj))==(RUNS/name/'calliope.in').read_text() and (RUNS/name/'exe').read_text()==BINARY['path']+'\n' and (RUNS/name/'nproc').read_text()=='4\n','rendered execution controls differ')
        need(P._initial_agrees(P.inspect_state(P.G.Grid(N,N,N),u,cj),cj['initial']),'recovered initial controls differ')
        if fresh:need({p.name for p in (RUNS/name).iterdir()}=={'ic','case.json','calliope.in','nproc','exe'},'new case not fresh')
        arrays.append(u)
    need(W.initial_comparison(arrays[1],arrays[0])==d['initial_pair'],'fixed cross-grid initial roundoff report differs')
    need({p.name for p in REF.iterdir()}=={'manifest.json'}|{r['filename'] for r in d['references'].values()},'exact reference matrix required')
    if fresh:need({p.name for p in RUNS.iterdir()}==set(NAMES)|{CASEFILE},'new matrix not fresh')
    return d


def window_report(cons,budget,reg,cj):
    np,P,K,G,W=science()
    need(cons.shape==(NSTEPS+1,27) and budget.shape==(NSTEPS,27) and reg.shape==(NSTEPS,6) and all(np.isfinite(x).all() for x in (cons,budget,reg)),'window schema/finite gate failed')
    need((cons[:,13]>0).all() and (cons[:,14:17]>=0).all(),'positive rho and quadratic monitors required')
    volume,B0,h,dt=cj['volume'],cj['B0'],cj['h'],cj['dt'];M0=cj['initial']['M0'];EdB0=cj['initial']['initial_cons'][12]
    need(all(math.isfinite(x) and x>0 for x in (volume,B0,h,dt,M0,EdB0,cj['theta'],cj['T_A'])),'fixed positive normalizers required')
    records=[]
    for win in protocol()['windows']:
        start,end=win['start_step'],win['end_step'];c=cons[start:end+1];b=budget[start:end];r=reg[start:end]
        squares=dict(Aeff=float(G._trapezoid_average(2*c[:,12]/(volume*B0**2))),veff=float(G._trapezoid_average(c[:,15]/volume)),ueff=float(G._trapezoid_average(c[:,16]/volume)))
        state={k:math.sqrt(v) if v>=0 else None for k,v in squares.items()}
        state.update(mean_squares=squares,Ms=state['veff']/math.sqrt(cj['theta']/h) if state['veff'] is not None else None,
                     sigma_b_mean=float(G._trapezoid_average(c[:,14]/(h*c[:,13]))),rho_min=float(c[:,17].min()),W_max=float(c[:,21].max()),v_max=float(c[:,22].max()))
        integ=lambda i:float(np.sum(b[:,i]*b[:,1]));de=float(c[-1,7]-c[0,7]);dm=float(c[-1,2]-c[0,2])
        energy=dict(heat=integ(8),force_direct=integ(22),force_work=integ(23),RJD=integ(20),hyper=integ(10),
            pure_alias=float(np.sum((b[:,9]-b[:,23]-b[:,20])*b[:,1])),time_residual=integ(11),energy_change=de,energy_telescoping_error=integ(6)-de)
        mass=dict(change=dm,drift_start=float(c[0,2]-M0),drift_end=float(c[-1,2]-M0),actual_rate_integral=integ(2),hyper=integ(4),
            N_inclusive=integ(3),N_without_RJD=float(np.sum((b[:,3]-b[:,21])*b[:,1])),direct_RJD=integ(21),time_residual=integ(5),mass_telescoping_error=integ(2)-dm)
        record=dict(**win,state=state,duration=(end-start)*dt,
            nominal_start_TA=start/PER_TA,nominal_end_TA=end/PER_TA,
            actual_start_time=float(c[0,0]),actual_end_time=float(c[-1,0]),
            actual_start_TA=float(c[0,0])/cj['T_A'],actual_end_TA=float(c[-1,0])/cj['T_A'],
            time_labels='window names are nominal; actual times/TA use quantized fixed dt',state_scope='closed trapezoid/RMS/extrema',rate_scope='half-open start:end',
            signed=dict(rate_columns_one_based=[i+1 for i in RATE_COLS],rate_integrals=np.sum(b[:,RATE_COLS]*b[:,1,None],axis=0).tolist(),
                energy=energy,energy_over_EdB0={k:v/EdB0 for k,v in energy.items()},mass=mass,mass_over_M0={k:v/M0 for k,v in mass.items()}),
            stage1=dict(active_steps=int(np.count_nonzero(r[:,3]>0)),steps=end-start,max_nu_ratio=float(r[:,3].max()),max_fraction=float(r[:,4].max())))
        json.dumps(record,allow_nan=False);records.append(record)
    return records


def main(argv=None):
    ap=argparse.ArgumentParser(description=__doc__);sub=ap.add_subparsers(dest='command',required=True)
    prep=sub.add_parser('prepare');verify=sub.add_parser('verify');verify.add_argument('--fresh',action='store_true')
    for cmd in (prep,verify):
        cmd.add_argument('--source-manifest',type=Path,required=True);cmd.add_argument('--source-sha256',required=True)
        if cmd!=prep:cmd.add_argument('--manifest',type=Path,required=True);cmd.add_argument('--sha256',required=True)
    args=ap.parse_args(argv);guard()
    if args.command=='prepare':print(json.dumps(prepare(args)));return 0
    verify_inputs(args.manifest,args.sha256,args.source_manifest,args.source_sha256,args.fresh);return 0


if __name__=='__main__':raise SystemExit(main())
