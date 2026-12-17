#!/usr/bin/env python3
"""New-binary mean-field diagnostic validation; old fixed-binary contracts stay immutable.

Reuse pinned physical inputs, not the old workflow's executable authority.
All field work requires the one approved compute allocation. No solver is
launched here; the unchanged shared runner is controlled by the batch wrapper.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
RUNS=ROOT/'tests/SRMHD_COMP_ISOTH/runs/monitor_bmean_fix_20261210'
REF=RUNS.with_name(RUNS.name+'_reference')
OLD=ROOT.parent/'calliope_srmhd_driven_n128_probe_fix_20261210'
OLD_RUN='tests/SRMHD_COMP_ISOTH/runs/driven_n128_probe_20261209'
OLD_REF=OLD_RUN+'_reference'
OLD_MANIFEST_SHA='df6248f8655f002ea67f338427a7d5a622c03508efdfd81bd7fe3ffee6904c4a'
OLD_RAW_SHA='66318a2af9d6b8bb1f8f00ebc1534d6fa0f83e8f3a018b96bded5349e32668c1'
SCHEMA='srmhd-monitor-bmean-validation-input-v1'
RESULT='srmhd-monitor-bmean-validation-result-v1'
NAMES=('cold_N128_n100','cold_N128_n200')
SUMMARY='summary_monitor_bmean.json'
POSTCHECK='postcheck_monitor_bmean.json'
CASEFILE='cases_monitor_bmean.txt'


def need(ok,message):
    if not ok:raise ValueError(message)


def plain(path,file=True):
    p=Path(os.path.abspath(path))
    need(not any(q.is_symlink() for q in (p,*p.parents)) and (not file or p.is_file()),'missing/aliased required artifact')
    return p


def safe(base,relative):
    p=PurePosixPath(relative)
    need(bool(relative) and not p.is_absolute() and p.as_posix()==relative and '..' not in p.parts and '\\' not in relative,'unsafe relative artifact')
    return plain(Path(base)/relative)


def digest(path,algorithm='sha256'):
    h=hashlib.new(algorithm)
    with plain(path).open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()


def pinned(path,pin):
    need(isinstance(pin,str) and re.fullmatch('[0-9a-f]{64}',pin) is not None and digest(path)==pin,'external authority SHA differs')
    return json.loads(plain(path).read_text())


def write(path,data):
    path=plain(path,file=False);need(not path.exists() and path.parent.is_dir(),'output must be new')
    with path.open('x') as f:json.dump(data,f,indent=2,allow_nan=False);f.write('\n')


def protocol():
    return dict(schema='srmhd-monitor-bmean-protocol-v1',case_order=list(NAMES),N=128,nproc=4,dims=[2,2],
        steps=[100,200],steps_per_TA=1664,theta=.01,sigma0=10.,A=.1,chi=.01,
        reference='byte-identical pinned original initial NPY/IC; no regeneration/evolution',
        old_input_manifest_sha256=OLD_MANIFEST_SHA,old_raw_manifest_sha256=OLD_RAW_SHA,
        executable='new committed-source build receipt with external SHA; not the old8dae executable contract',
        physical_allowance='existing rtol1e-11 and atol1e-11*max(abs(M0),abs(E0),1)',
        prefix=dict(conservation=101,budget=100,cfl=100,reg=100),
        old_new='new100 vs original100: final restart/time byte-identical required; diagnostics token equality and per-column differences reported without a new tolerance; existing physical gates remain required',
        classification='implementation_and_operational_only',scientific_verdict='not_assessed')


def protocol_sha():
    return hashlib.sha256(json.dumps(protocol(),sort_keys=True,separators=(',',':')).encode()).hexdigest()


def guard():
    need(os.environ.get('NSLOTS')=='4' and os.environ.get('NHOSTS')=='1' and re.fullmatch('[1-9][0-9]*',os.environ.get('JOB_ID','')) is not None,'compute allocation4slots/1host required')
    need(sys.flags.isolated==1 and sys.dont_write_bytecode,'Python -I -B required')
    for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'


def science():
    guard()
    sys.path.insert(0,str(HERE))
    import numpy as np
    import driven_n128_probe as W
    return np,W.P,W.K,W


def verify_sources(path,pin,root=ROOT):
    sources=pinned(path,pin)
    need(isinstance(sources,dict) and len(sources)==327,'complete327-file committed source pool required')
    for rel,h in sources.items():need(digest(safe(root,rel))==h,'committed source changed')
    return sources


def baseline_root(manifest):
    need(manifest['old_input_manifest_sha256']==OLD_MANIFEST_SHA and manifest['old_raw_manifest_sha256']==OLD_RAW_SHA,'original external pins differ')
    root=plain(manifest['original_root'],file=False)
    need(root.is_dir(),'bound original root missing')
    return root


def original(full=False,root=OLD):
    raw=pinned(root/'audit/transfer_manifest.json',OLD_RAW_SHA)
    d=pinned(root/OLD_REF/'manifest.json',OLD_MANIFEST_SHA)
    need(raw['job_id']==9741242 and raw['operational_pass'] is False and len(raw['files'])==405,'original provenance differs')
    need(d['case_order']==list(NAMES) and len(d['input_snapshot'])==26,'original input matrix differs')
    if full:
        for rel,h in raw['files'].items():
            p=safe(root,rel)
            need(p.stat().st_size==h['size'] and digest(p)==h['sha256'] and digest(p,'md5')==h['md5'],'original raw bytes changed')
    return d


def binary_info(build,root=ROOT):
    # The build receipt belongs to this new source root and identifies the
    # newly compiled binary. Never install it under the old fixed binary name.
    need(build.get('pass_') is True and build.get('source_files')==327,'complete successful new build receipt required')
    binary=build['binary'];p=safe(root,binary['path'])
    need(binary['path'].startswith('bin/calliope_srmhd_bmean_') and os.access(p,os.X_OK),'new dedicated executable required')
    need(digest(p)==binary['sha256'] and digest(p,'md5')==binary['md5'],'new binary changed')
    return binary


def check_original_control(cj,name,W):
    expected=W.expected_case(name)
    need(all(cj.get(k)==v for k,v in expected.items()),'original physical controls differ')
    need(cj['forcing']['fix_power'] is False and cj['N']==128 and cj['nproc']==4 and cj['nstep'] in (100,200),'canonical physical case required')


def prepare(args):
    np,P,K,W=science();verify_sources(args.source_manifest,args.source_sha256)
    need(plain(args.source_manifest)==ROOT/'audit/source_sha256.json','outer source authority location differs')
    build=pinned(args.build_receipt,args.build_sha256);binary=binary_info(build)
    need(build['source_manifest_sha256']==args.source_sha256,'build/source binding differs')
    old=original()
    plain(RUNS,file=False);plain(REF,file=False)
    need(not RUNS.exists() and not REF.exists(),'fresh run/reference trees required')
    u=W._reference_array(OLD/OLD_REF,old['reference'],128)
    RUNS.mkdir(parents=True);REF.mkdir()
    shutil.copyfile(safe(OLD/OLD_REF,old['reference']['filename']),REF/old['reference']['filename'])
    snapshot={};original_cases={}
    for name in NAMES:
        src=OLD/OLD_RUN/name;run=RUNS/name;run.mkdir();(run/'ic').mkdir()
        cj=json.loads(safe(src,'case.json').read_text());check_original_control(cj,name,W)
        need(safe(src,'calliope.in').read_text()==P.C.render(P.namelist(cj)),'original namelist differs')
        for rel in sorted(P.INPUT_FILES-{'case.json','exe'}):
            original_path=safe(src,rel)
            need(digest(original_path,'md5')==old['input_snapshot'][name+'/'+rel],'pinned original input changed')
            shutil.copyfile(original_path,run/rel)
        write(run/'case.json',dict(schema=SCHEMA,case=name,original_case=cj,
            original_case_sha256=digest(src/'case.json'),binary=binary,protocol_sha256=protocol_sha()))
        (run/'exe').write_text(binary['path']+'\n')
        need(P.read_state(run,cj).tobytes()==u.tobytes(),'fixed original IC/NPY roundtrip differs')
        initial=P.inspect_state(P.G.Grid(128,128,128),u,cj)
        need(P._initial_agrees(initial,cj['initial']),'existing initial physical/CFL/RJD controls differ')
        original_cases[name]=cj
        for rel in P.INPUT_FILES:snapshot[name+'/'+rel]=digest(run/rel)
    (RUNS/CASEFILE).write_text('\n'.join(str((RUNS/n).relative_to(ROOT)) for n in NAMES)+'\n')
    snapshot[CASEFILE]=digest(RUNS/CASEFILE)
    data=dict(schema=SCHEMA,protocol=protocol(),protocol_sha256=protocol_sha(),case_order=list(NAMES),
        source_manifest_sha256=args.source_sha256,build_receipt=str(plain(args.build_receipt).relative_to(ROOT)),
        build_receipt_sha256=args.build_sha256,binary=binary,reference=old['reference'],input_snapshot=snapshot,
        original_cases=original_cases,original_root=str(OLD),old_input_manifest_sha256=OLD_MANIFEST_SHA,old_raw_manifest_sha256=OLD_RAW_SHA,
        reference_file_sha256=digest(REF/old['reference']['filename']))
    write(REF/'manifest.json',data)
    verify_inputs(REF/'manifest.json',digest(REF/'manifest.json'),args.source_manifest,args.source_sha256,fresh=True)
    return dict(manifest=str(REF/'manifest.json'),sha256=digest(REF/'manifest.json'),casefile=str(RUNS/CASEFILE),binary=binary,native_solver_runs=0)


def verify_inputs(manifest,pin,source_manifest,source_pin,fresh=False):
    np,P,K,W=science();verify_sources(source_manifest,source_pin)
    need(plain(manifest)==REF/'manifest.json','new fixed reference authority location required')
    d=pinned(manifest,pin)
    need(d['schema']==SCHEMA and d['protocol']==protocol() and d['protocol_sha256']==protocol_sha() and d['source_manifest_sha256']==source_pin and d['case_order']==list(NAMES),'new validation protocol differs')
    b=pinned(safe(ROOT,d['build_receipt']),d['build_receipt_sha256']);need(b['source_manifest_sha256']==source_pin and binary_info(b)==d['binary'],'new binary authority differs')
    base=baseline_root(d);old=original(root=base)
    need(d['reference']==old['reference'] and d['reference_file_sha256']==digest(safe(REF,d['reference']['filename'])),'original fixed initial reference differs')
    u=W._reference_array(REF,d['reference'],128)
    expected={CASEFILE}|{n+'/'+rel for n in NAMES for rel in P.INPUT_FILES}
    need(set(d['input_snapshot'])==expected and {p.name for p in REF.iterdir()}=={'manifest.json',d['reference']['filename']},'exact input/reference matrix required')
    for rel,h in d['input_snapshot'].items():need(digest(safe(RUNS,rel))==h,'new frozen input changed')
    need((RUNS/CASEFILE).read_text()=='\n'.join(str((RUNS/n).relative_to(ROOT)) for n in NAMES)+'\n','case order/paths differ')
    for name in NAMES:
        run=RUNS/name;meta=json.loads(safe(run,'case.json').read_text());cj=d['original_cases'][name]
        check_original_control(cj,name,W)
        need(meta==dict(schema=SCHEMA,case=name,original_case=cj,original_case_sha256=digest(base/OLD_RUN/name/'case.json'),binary=d['binary'],protocol_sha256=protocol_sha()),'new execution metadata differs')
        need((run/'exe').read_text()==d['binary']['path']+'\n' and (run/'nproc').read_text()=='4\n' and (run/'calliope.in').read_text()==P.C.render(P.namelist(cj)),'execution controls differ')
        need(P.read_state(run,cj).tobytes()==u.tobytes(),'unchanged initial field required')
        if fresh:need({p.name for p in run.iterdir()}=={'case.json','calliope.in','nproc','exe','ic'},'new cases must be fresh')
    if fresh:need({p.name for p in RUNS.iterdir()}==set(NAMES)|{CASEFILE},'fresh run matrix differs')
    return d,u


def diagnostic_difference(a,b,table):
    """Describe numerical tokens without imposing an old/new tolerance."""
    need(len(a)==len(b),'old/new table row counts differ')
    left=[line.split() for line in a];right=[line.split() for line in b]
    need(bool(left) and all(len(x)==len(y)==len(left[0]) for x,y in zip(left,right)),'old/new table columns differ')
    per_column=[]
    for i in range(len(left[0])):
        deltas=[float(x[i].replace(b'D',b'E').replace(b'd',b'e'))-float(y[i].replace(b'D',b'E').replace(b'd',b'e')) for x,y in zip(right,left)]
        need(all(math.isfinite(x) for x in deltas),'nonfinite old/new diagnostic difference')
        per_column.append(dict(column_one_based=i+1,changed_tokens=sum(x[i]!=y[i] for x,y in zip(left,right)),
            max_abs_difference=max(abs(x) for x in deltas),expected_meanB_change=table=='conservation.dat' and i in (11,12)))
    return dict(all_numeric_rows_byte_equal=a==b,rows=len(a),per_column=per_column,classification='reported_only')


def compare_original100(run,base=OLD):
    """Require saved-state equality; report diagnostic rounding separately.

    Defined before new data: recompilation can change diagnostic reductions
    without changing the state. Existing physical gates remain mandatory.
    """
    _,_,K,_=science();old=base/OLD_RUN/NAMES[0]
    comparisons={}
    for name in ('budget.dat','cfl.dat','reg.dat','conservation.dat'):
        a=K.numerical_lines(safe(old,name));b=K.numerical_lines(safe(run,name))
        comparisons[name]=diagnostic_difference(a,b,name)
    restart={}
    for name in ('lnD','sx','sy','sz','bx','by','bz','time'):
        rel='restart/'+name+'.dat';need(digest(safe(old,rel))==digest(safe(run,rel)),'old/new final state byte difference: '+rel);restart[rel]=digest(run/rel)
    return dict(pass_=True,tables=comparisons,final_restart_sha256=restart,
        scope='Final seven fields/time byte equality required. Other diagnostic differences reported only; no new tolerance, and no unobserved-stage or long-time equality claim.')


def check_run(name,args):
    np,P,K,W=science();d,u0=verify_inputs(args.manifest,args.sha256,args.source_manifest,args.source_sha256)
    need(name in NAMES,'unknown canonical validation case');run=RUNS/name;cj=d['original_cases'][name]
    result=dict(schema=RESULT,case=name,pass_=False,notes=[],scientific_verdict='not_assessed',protocol_sha256=protocol_sha(),manifest_sha256=args.sha256,binary=d['binary'])
    try:
        K.executed_input(run,cj);text=safe(run,'calliope.out.std').read_text(errors='replace');status=safe(run,'exit_status').read_text().strip();n=cj['nstep'];dt=cj['dt']
        need(status=='exit 0' and K.ST.RE_STEPS.findall(text)==[str(n)] and K.parse_failure(text,status,complete=True)['cause'] is None,'normal single native completion required')
        need(re.findall(r'forcing: nk_stir = (\d+) modes per field, stir_seed = (\d+)',text)==[('25','314159')] and not list(run.glob('chunk_*')),'forcing controls/chunks differ')
        stats=K.ST.parse_stage_stats(text);need(stats['reg_on'] is True and stats['calls']==3*n and stats['invalid_calls']==0 and 0<=stats['active_calls']<=stats['calls'] and 0<=stats['max_nu_ratio']<=1,'existing all-stage RJD contract failed')
        result.update(stats=stats,timer=K.timer_check(text,n))
        tabs={}
        for file,shape in {'conservation.dat':(n+1,27),'budget.dat':(n,27),'cfl.dat':(n,7),'reg.dat':(n,6)}.items():
            a=np.atleast_2d(np.loadtxt(safe(run,file)));need(a.shape==shape and np.isfinite(a).all() and np.all(a[:,1]==dt) and np.max(np.abs(a[:,0]-np.arange(shape[0])*dt))<=K.CLOCK*dt,'existing table/clock contract failed: '+file);tabs[file]=a
        cons,cfl,reg=[tabs[x] for x in ('conservation.dat','cfl.dat','reg.dat')];K.counts(cons,128**3);K.counts(cfl,128**3,5,6)
        need((cons[:,17:21]>0).all() and (cons[:,21]>=1).all() and ((cons[:,22]>=0)&(cons[:,22]<1)).all(),'density/subluminal monitor domain failed')
        for a,bound in ((cfl,cj['dt_adv']),(reg,cj['dt_reg'])):need(np.allclose(a[:,2],bound,rtol=K.RTOL,atol=0) and np.all(a[:,1]<=a[:,2]),'existing CFL/RJD bound failed')
        need(((reg[:,3:5]>=0)&(reg[:,3:5]<=1)).all() and (reg[:,5]>=0).all() and float(reg[:,3].max())<=stats['max_nu_ratio']+K.RTOL,'existing RJD observations invalid')
        for name_out in ('out1d','out2d','out3d'):
            p=run/name_out;need(not p.is_symlink() and (not p.exists() or p.is_dir() and not any(p.iterdir())),'unexpected periodic field output')
        g,final=K.read_state(run,cj);num=P.namelist(cj)['numerics_parameters'];m=P.S3.Map(g,cj['theta'],dissip=None,rec_tol=num['rec_tol'],rec_maxit=num['rec_maxit'])
        with np.errstate(over='raise',invalid='raise',divide='raise'):p0,p1=m.prim(m.filter_state(u0)),m.prim(final)
        for primitive in (p0,p1):
            need(np.max(np.abs(primitive['w'][0]))<=num['s_abort'] and all(np.isfinite(primitive[k]).all() for k in ('D','rho','W','v','B','S')) and (primitive['D']>0).all() and (primitive['rho']>0).all() and (np.sum(primitive['v']**2,axis=0)<1).all(),'existing saved-state recovery/domain contract failed')
        mon0,mon1=m.monitors(p0),m.monitors(p1)
        rows=np.asarray([m.cons_row(0.,dt,mon0,mon0['M']),m.cons_row(n*dt,dt,mon1,mon0['M'])]);scale=max(abs(mon0['M']),abs(mon0['E']),1.)
        need(np.isfinite(rows).all(),'nonfinite recovered diagnostic')
        # Save the failing frame/column before applying the unchanged gate.
        result['physical_rows']={frame:[dict(column_one_based=i+1,native=float(cons[j,i]),recovered=float(rows[k,i]),
            difference=float(cons[j,i]-rows[k,i]),allowance=float(K.RTOL*scale+K.RTOL*abs(rows[k,i])),
            within=bool(abs(cons[j,i]-rows[k,i])<=K.RTOL*scale+K.RTOL*abs(rows[k,i]))) for i in K.PHYSICAL]
            for frame,j,k in (('initial',0,0),('final',-1,1))}
        error=K.physical_rows(cons[[0,-1]],rows,scale)
        ab=compare_original100(run,baseline_root(d)) if name==NAMES[0] else None
        result.update(pass_=True,stats=stats,timer=K.timer_check(text,n),recovered_physical_max_abs=error,original100_AB=ab,
            observed_sha256={file:digest(safe(run,file)) for file in ['conservation.dat','budget.dat','cfl.dat','reg.dat','calliope.out.std','calliope_run.in','exit_status']+
                ['restart/'+field+'.dat' for field in P.G.NAMES+('time',)]})
    except (OSError,ValueError,TypeError,KeyError,AssertionError,FloatingPointError,P.S3.MapError) as err:result['notes'].append(type(err).__name__+': '+str(err)[:200])
    return result


def analyze(args):
    _,_,K,W=science();d,_=verify_inputs(args.manifest,args.sha256,args.source_manifest,args.source_sha256)
    records=[check_run(name,args) for name in NAMES];pair=dict(pass_=False,performance=dict(available=False),notes=[])
    try:
        need(all(x['pass_'] for x in records),'both independently checked cases must pass')
        for file,count in {'conservation.dat':101,'budget.dat':100,'cfl.dat':100,'reg.dat':100}.items():
            a=K.numerical_lines(safe(RUNS/NAMES[0],file));b=K.numerical_lines(safe(RUNS/NAMES[1],file));need(len(a)==count and a==b[:count],'full numeric prefix differs: '+file)
        pair.update(pass_=True,short_terminal_included=True,performance=W.performance_pair(records[0]['timer'],records[1]['timer']))
    except (OSError,ValueError,TypeError,KeyError) as err:pair['notes'].append(type(err).__name__+': '+str(err)[:200])
    original(full=True,root=baseline_root(d))
    return dict(schema=RESULT,pass_=all(x['pass_'] for x in records) and pair['pass_'],cases=records,pair=pair,
        protocol=protocol(),protocol_sha256=protocol_sha(),manifest_sha256=args.sha256,binary=d['binary'],original405_unchanged=True,
        original_aggregate_false_preserved=True,native_solver_runs_observed=sum((RUNS/n/'calliope.out.std').is_file() for n in NAMES),
        scientific_verdict='not_assessed',classification='implementation_and_operational_only')


def main(argv=None):
    ap=argparse.ArgumentParser(description=__doc__);sub=ap.add_subparsers(dest='command',required=True)
    prep=sub.add_parser('prepare');prep.add_argument('--build-receipt',type=Path,required=True);prep.add_argument('--build-sha256',required=True)
    verify=sub.add_parser('verify');verify.add_argument('--fresh',action='store_true')
    check=sub.add_parser('check');check.add_argument('case',choices=NAMES)
    summary=sub.add_parser('analyze')
    for cmd in (prep,verify,check,summary):
        cmd.add_argument('--source-manifest',type=Path,required=True);cmd.add_argument('--source-sha256',required=True)
        if cmd!=prep:cmd.add_argument('--manifest',type=Path,required=True);cmd.add_argument('--sha256',required=True)
    args=ap.parse_args(argv);guard()
    if args.command=='prepare':print(json.dumps(prepare(args)));return 0
    if args.command=='verify':verify_inputs(args.manifest,args.sha256,args.source_manifest,args.source_sha256,args.fresh);return 0
    result=check_run(args.case,args) if args.command=='check' else analyze(args)
    dest=RUNS/args.case/POSTCHECK if args.command=='check' else RUNS/SUMMARY
    write(dest,result);print(json.dumps(dict(case=result.get('case'),pass_=result['pass_'])))
    return 0 if result['pass_'] else 1


if __name__=='__main__':raise SystemExit(main())
