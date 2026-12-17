#!/usr/bin/env python3
"""Prepare the SR-only N128 OT2D shock-time pilot; never submit or evolve.

Scientific Python runs on TSUBAME with its isolated venv and one BLAS thread.
generate(out, reference_out, N=128) returns report, paths, manifest, SHA256.
The N16/32 alternatives are labelled test-only. Runtime reference loading
does no floating-point IC regeneration and requires an externally pinned hash.
"""
import argparse
import copy
import hashlib
import json
import math
import os
import re
import sys
from pathlib import Path, PurePosixPath
from types import SimpleNamespace

import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
sys.path.insert(0,str(HERE))
import gen_ot2d as O
import gen_ic as G
import srmhd_case as C
import srmhd_reg as R
import srmhd_rhs3d as S3
import cutoff as K
import analyze_ot2d_parent_calib as U

DEFAULT_N=128
EPS=(.05,.1,.2,1/math.sqrt(5))
EXE='bin/calliope_srmhd_v2e_stats_a5a095f'
EXE_MD5='dd5db79236d635ae39363a69367cd8e0'
REG_C2,CFL_REG=.5,2.
DEFAULT_OUT=ROOT/'tests/SRMHD_COMP_ISOTH/runs/ot2d/pilot2c_20261208'
DEFAULT_REFERENCE=DEFAULT_OUT.with_name(DEFAULT_OUT.name+'_reference')
SCHEMA='ot2d-2c-pilot-reference-v1'
PROTOCOL_SCHEMA='ot2d-2c-pilot-v1'
TOL_TIME_DT=1e-9
INPUT_FILES={'case.json','calliope.in','nproc','exe','ic/time.dat'}|{'ic/'+n+'.dat' for n in G.NAMES}


def md5(path):
    return O.md5(path)


def sha256(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(1<<20),b''):h.update(block)
    return h.hexdigest()


def array_sha(u):
    return hashlib.sha256(u.tobytes(order='C')).hexdigest()


def binary_digest(path):
    p=ROOT/path
    return md5(p) if p.is_file() and os.access(p,os.X_OK) else None


def _N(N):
    if isinstance(N,bool) or not isinstance(N,(int,np.integer)) or int(N) not in (16,32,128):
        raise ValueError('pilot grid must be N128, or explicit test-only N16/32')
    return int(N)


def _eps(eps):
    if isinstance(eps,bool) or eps not in EPS:raise ValueError('unsupported pilot epsilon')
    return float(eps)


def case_name(N,eps):
    N,eps=_N(N),_eps(eps)
    tag=('e005','e01','e02','e1sqrt5')[EPS.index(eps)]
    return 'sr_%s_N%d'%(tag,N)


def case_names(N=DEFAULT_N):
    return [case_name(N,e) for e in reversed(EPS)]


def protocol_definition(N=DEFAULT_N):
    N=_N(N)
    return dict(schema=PROTOCOL_SCHEMA,N=N,test_only=N!=DEFAULT_N,eps=list(EPS),
                execution_order=case_names(N),nproc=4,mpi=[2,2],grid=[N,N,2],
                time=dict(m='ceil(N/(pi*eps))',dt='.25/(eps*m)',nstep='24*m',
                          output_interval='(m+1e-4)*dt',target_steps={'3':'12*m','6':'24*m'},
                          expected_records=26,unique_records=25,clock='sequential binary64 tt+=dt,tsc+=dt',
                          tolerance_dt=TOL_TIME_DT),
                reg=dict(reg_on=True,reg_C2=REG_C2,cfl_reg=CFL_REG,reg_stage_stats=True),
                hyper='eps*cutoff.hyper_coeff(Grid(N,N,2)), exponent4, all seven fields',
                fields=dict(velocity='v/eps',magnetic='B/(eps*sqrt(h))',density='recovered rho; lnD is distinct'),
                spectra=dict(field_K='sqrt(rho)*v/eps',field_B='B/(eps*sqrt(h))',
                             normalization='FFT2/N**2, mean z powers, V/2, V=(2*pi)**3',
                             shells='nearest integer sqrt(kx**2+ky**2); all square modes including zero and corners',
                             k_eff='not_available; no same-epsilon N/2N pair'),
                classification='reported_only',scientific_verdict='not_assessed',
                role='exploratory pilot; 2b scientific precision gate remains unassessed')


def protocol_hash(N=DEFAULT_N):
    return hashlib.sha256(json.dumps(protocol_definition(N),sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()


def expected_case(N,eps):
    N,eps=_N(N),_eps(eps)
    g=G.Grid(N,N,2)
    p,b=O.parameters(eps),O.bounds(g)
    m=math.ceil(N/(math.pi*eps));dt=.25/(eps*m)
    ch=eps*K.hyper_coeff(g)
    return dict(test='OT2D_2c_pilot',case=case_name(N,eps),code='sr',N=N,eps=eps,
                sr_theta=p['theta'],sr_h=p['h'],theta=p['theta'],h=p['h'],
                m=m,dt=dt,nstep=24*m,t_end=6/eps,t_parent_end=6.,
                dt_parent=eps*dt,output_interval=(m+1e-4)*dt,
                expected_out3d_records=26,expected_output_steps=[0]+[i*m for i in range(1,25)]+[24*m],
                targets={'3':12*m,'6':24*m},grid=[N,N,2],nproc=4,
                mpi=dict(dim_decomp=2,dim1=2,iproc=2,jproc=2),layout=O.layout_guard(N,N,2),
                c_h=ch,c_h_parent=K.hyper_coeff(g),hyper=S3.hyper(ch),
                dt_adv=b['dt_adv'],dt_reg=b['dt_reg'],bounds=b,
                reg=dict(reg_on=True,reg_C2=REG_C2,cfl_reg=CFL_REG,reg_stage_stats=True),
                exe=EXE,exe_md5=EXE_MD5,test_only=N!=DEFAULT_N,protocol_sha256=protocol_hash(N),
                classification='reported_only',scientific_verdict='not_assessed')


def namelist(cj):
    nml=C.make_nml(mpi=dict(dim_decomp=2,dim1=2),
                   box=dict(nlx=cj['N'],nly=cj['N'],nlz=2,pruned=False),
                   time=dict(dt=cj['dt'],nstep=cj['nstep']),
                   phys=dict(dict(theta=cj['sr_theta']),**cj['hyper']),
                   sr_diag=dict(write_intvl_cons=0.,budget=True),
                   diag=dict(write_intvl=0.,write_intvl_2D=0.,write_intvl_3D=cj['output_interval']),
                   force=dict(driven=False),ic=('restart',{}))
    nml['reg_parameters']=dict(cj['reg'])
    return nml


def model(cj):
    g=G.Grid(*cj['grid'])
    m=R.RegMap(g,cj['sr_theta'],cj['hyper'],**R.parse_cand('RJD'))
    m.C2=REG_C2
    numerical=namelist(cj)['numerics_parameters']
    m.rec_tol,m.rec_maxit=numerical['rec_tol'],numerical['rec_maxit']
    return g,m


def step_times(cj):
    values=np.empty(cj['nstep']+1,dtype=np.float64);values[0]=0.
    t=0.
    for i in range(1,len(values)):
        t+=cj['dt'];values[i]=t
    return values


def scheduled_times(cj):
    return step_times(cj)[cj['expected_output_steps']]


def schedule_check(cj):
    times=step_times(cj);interval=cj['output_interval'];dt=cj['dt']
    periodic=[i for i in range(1,len(times)) if math.floor(times[i]/interval)!=math.floor((times[i]+dt)/interval)]
    expected=[k*cj['m'] for k in range(1,25)]
    if periodic!=expected:raise ValueError('native output floor rule does not match the prescribed steps')
    return dict(pass_=True,periodic_steps=periodic,raw_steps=[0]+periodic+[cj['nstep']],
                mathematical_endpoint_error=float(times[-1]-cj['t_end']))


def setup(N,eps):
    cj=expected_case(N,eps);g,m=model(cj)
    analytic=O.primitive_fields(g,eps,'quiet')
    u=np.asarray(m.state(*G.state_from_prim(g,cj['sr_theta'],*analytic)))
    initial=O.inspect_state(g,m,u,analytic,'quiet')
    initial.update(positive_density=initial.get('actual',{}).get('rho_min',0)>0,
                   initial_cfl=bool(0<cj['dt']<=min(cj['dt_adv'],cj['dt_reg'])),
                   dt=cj['dt'],dt_adv=cj['dt_adv'],dt_reg=cj['dt_reg'])
    if initial['finite'] and initial['recovery']:
        prim=m.prim(u);mo=m.monitors(prim)
        initial['initial_cons']=[float(x) for x in m.cons_row(0.,cj['dt'],mo,mo['M'])]
    if not initial['initial_cfl']:initial['fails'].append('pilot fixed dt exceeds its initial bound')
    initial['pass_']=not initial['fails'] and initial['positive_density']
    return g,m,u,initial


def _pin(pin):
    if not isinstance(pin,str) or re.fullmatch('[0-9a-f]{64}',pin) is None:
        raise ValueError('an external lowercase SHA256 pin is required')


def _safe(root,relative):
    root=Path(root)
    if root.is_symlink() or not root.is_dir():raise ValueError('root must be a plain directory')
    if not isinstance(relative,str) or not relative or '\\' in relative:raise ValueError('unsafe relative file')
    p=PurePosixPath(relative)
    if p.is_absolute() or p.as_posix()!=relative or any(x in ('.','..') for x in p.parts):raise ValueError('unsafe relative file')
    q=root
    for part in p.parts:
        q=q/part
        if q.is_symlink():raise ValueError('aliased file path')
    if not q.is_file():raise ValueError('missing regular file')
    return q


def _same(a,b):
    return json.dumps(a,sort_keys=True,allow_nan=False)==json.dumps(b,sort_keys=True,allow_nan=False)


def _array(u,cj,descriptor=None):
    if not isinstance(u,np.ndarray) or u.shape!=(7,cj['N'],2,cj['N']//2+1) or u.dtype!=np.dtype('complex128') or not np.isfinite(u).all():
        raise ValueError('invalid reference array shape/dtype/values')
    if descriptor is not None and (list(u.shape)!=descriptor.get('shape') or u.dtype.str!=descriptor.get('dtype') or array_sha(u)!=descriptor.get('array_byte_sha256')):
        raise ValueError('reference descriptor or array bytes differ')


def _ic(run,cj):
    run=Path(run);directory=run/'ic'
    if directory.is_symlink() or not directory.is_dir():raise ValueError('invalid IC directory')
    if {p.name for p in directory.iterdir()}!={n+'.dat' for n in G.NAMES}|{'time.dat'}:raise ValueError('IC file set differs')
    for name in G.NAMES:
        if _safe(run,'ic/'+name+'.dat').stat().st_size!=16*cj['N']*2*(cj['N']//2+1):raise ValueError('IC record length differs')
    t=np.atleast_1d(np.loadtxt(_safe(run,'ic/time.dat'),skiprows=1))
    if t.shape!=(2,) or not np.all(t==0):raise ValueError('IC clocks must both be zero')
    dims=SimpleNamespace(nkx=cj['N'],nkz=2,nky=cj['N']//2+1)
    l,s,b,_=G.read_restart(str(directory),dims)
    u=np.asarray([l]+list(s)+list(b));_array(u,cj)
    return u


def read_reference_manifest(path,pin):
    _pin(pin);path=Path(path)
    if path.is_symlink() or path.parent.is_symlink() or not path.is_file() or sha256(path)!=pin:raise ValueError('reference manifest path/hash differs')
    d=json.loads(path.read_text());N=_N(d['N'])
    if d.get('schema')!=SCHEMA or d.get('protocol')!=protocol_definition(N) or d.get('protocol_sha256')!=protocol_hash(N) or d.get('generator_source_md5')!=md5(Path(__file__)):
        raise ValueError('reference schema/protocol/generator differs')
    names=case_names(N);snapshot=d['input_snapshot']
    wanted={'cases_2c.txt','gates_2c.json'}|{name+'/'+p for name in names for p in INPUT_FILES}
    if set(d['cases'])!=set(names) or set(snapshot)!=wanted:raise ValueError('reference matrix/input snapshot differs')
    for name in names:
        entry=d['cases'][name];cj=expected_case(N,entry['canonical']['eps'])
        if not _same(entry['canonical'],cj) or cj['case']!=name or not isinstance(entry.get('initial'),dict) or entry['initial'].get('pass_') is not True:raise ValueError('canonical reference case differs')
        desc=entry['reference']
        _pin(desc['file_sha256']);_pin(desc['array_byte_sha256'])
        if desc['filename']!='array_'+desc['array_byte_sha256']+'.npy' or desc['shape']!=[7,N,2,N//2+1] or desc['dtype']!=np.dtype('complex128').str:raise ValueError('unsafe or invalid reference descriptor')
    if any(not isinstance(h,str) or re.fullmatch('[0-9a-f]{32}',h) is None for h in snapshot.values()):raise ValueError('invalid input digest')
    return d


def load_reference(run,canonical,path,pin):
    d=read_reference_manifest(path,pin);run=Path(run)
    if run.is_symlink() or run.name not in d['cases']:raise ValueError('case directory differs')
    entry=d['cases'][run.name]
    if not _same(canonical,entry['canonical']):raise ValueError('case does not match pinned canonical scalars')
    for rel in INPUT_FILES:
        if md5(_safe(run,rel))!=d['input_snapshot'][run.name+'/'+rel]:raise ValueError('original case input changed')
    for rel in ('cases_2c.txt','gates_2c.json'):
        if md5(_safe(run.parent,rel))!=d['input_snapshot'][rel]:raise ValueError('batch input changed')
    cj=json.loads((run/'case.json').read_text())
    if any(not _same(cj.get(k),v) for k,v in canonical.items()) or not _same(cj.get('initial'),entry['initial']):raise ValueError('case metadata binding differs')
    if cj.get('gates',{}).get('pass_') is not True or (run/'nproc').read_text().strip()!='4' or (run/'exe').read_text().strip()!=EXE:
        raise ValueError('generation gate or execution metadata differs')
    if U.input_changes(U.parse_namelist((run/'calliope.in').read_text()),U.parse_namelist(C.render(namelist(canonical))),set()):
        raise ValueError('physical namelist differs from the canonical pilot')
    desc=entry['reference'];file=_safe(Path(path).parent,desc['filename'])
    if sha256(file)!=desc['file_sha256']:raise ValueError('reference NPY hash differs')
    u=np.load(file,allow_pickle=False);_array(u,canonical,desc)
    actual=_ic(run,canonical)
    if actual.shape!=u.shape or actual.dtype!=u.dtype or actual.tobytes()!=u.tobytes():raise ValueError('actual IC differs bytewise from fixed canonical array')
    return u,copy.deepcopy(entry['initial']),dict(mode='fixed_canonical_reference',manifest_sha256=pin,
             array_byte_sha256=desc['array_byte_sha256'],bit_equal=True,initial_origin='generation_snapshot')


def verify_inputs(runs,path,pin,*,fresh=False,production=False):
    d=read_reference_manifest(path,pin);runs=Path(runs)
    if runs.is_symlink() or not runs.is_dir():raise ValueError('run root is not a plain directory')
    if production and d['N']!=DEFAULT_N:raise ValueError('production driver requires the N128 pilot')
    if sorted(p.name for p in runs.iterdir() if p.is_dir())!=sorted(case_names(d['N'])):raise ValueError('pilot case directory matrix differs')
    for rel,digest in d['input_snapshot'].items():
        if md5(_safe(runs,rel))!=digest:raise ValueError('original input snapshot changed')
    paths=(runs/'cases_2c.txt').read_text().splitlines()
    if [(ROOT/p).resolve() for p in paths]!=[(runs/n).resolve() for n in case_names(d['N'])]:raise ValueError('pilot case order/path differs')
    if binary_digest(EXE)!=EXE_MD5:raise ValueError('pilot binary is missing or changed')
    for name in case_names(d['N']):
        cj=d['cases'][name]['canonical'];load_reference(runs/name,cj,path,pin)
        if fresh and any(p.name not in {'case.json','calliope.in','nproc','exe','ic'} for p in (runs/name).iterdir()):raise ValueError('case is not fresh')
    return d


def generate(out=DEFAULT_OUT,reference_out=DEFAULT_REFERENCE,N=DEFAULT_N):
    N=_N(N);out,ref=Path(out),Path(reference_out)
    protected=ROOT/'tests/SRMHD_COMP_ISOTH/runs/ot2d'
    for tree in (out,ref):
        dest=tree.resolve()
        if any(dest==protected/n or protected/n in dest.parents for n in ('calib','calib4','parent_calib4','reg_stats_check','early2b')):
            raise ValueError('an earlier OT stage tree is reserved')
        if any(p.parent==ROOT and p.name.startswith('check_ot2d') for p in (dest,)+tuple(dest.parents)):
            raise ValueError('an existing OT audit/reference tree is reserved')
    if out.is_symlink() or ref.is_symlink() or out.exists() or ref.exists():raise ValueError('both pilot output trees must be new')
    if out.resolve() in ref.resolve().parents or ref.resolve() in out.resolve().parents or out.resolve()==ref.resolve():raise ValueError('reference must be outside the case tree')
    if binary_digest(EXE)!=EXE_MD5:raise ValueError('pilot binary is missing or changed')
    prepared=[]
    for eps in reversed(EPS):
        cj=expected_case(N,eps);schedule=schedule_check(cj)
        g,m,u,initial=setup(N,eps);again=setup(N,eps)[2]
        if not initial['pass_'] or u.dtype!=again.dtype or u.shape!=again.shape or u.tobytes()!=again.tobytes():raise ValueError('canonical generation did not pass independently')
        prepared.append((cj,g,u,initial,schedule))
    out.mkdir(parents=True);ref.mkdir(parents=True)
    rows,paths,entries=[],[],{}
    for cj,g,u,initial,schedule in prepared:
        path=out/cj['case'];path.mkdir()
        (path/'calliope.in').write_text(C.render(namelist(cj)))
        (path/'nproc').write_text('4\n');(path/'exe').write_text(EXE+'\n')
        G.write_restart(str(path/'ic'),g,u[0],tuple(u[1:4]),tuple(u[4:7]))
        readback=_ic(path,cj)
        if readback.tobytes()!=u.tobytes():raise ValueError('saved canonical IC does not roundtrip bytewise')
        metadata=dict(cj,initial=initial,ic_md5=O.hashes(path/'ic'),calliope_in_md5=md5(path/'calliope.in'),
                      gates=dict(pass_=True,readback_equal=True,independent_generation_equal=True,finite=True,recovery=True,mpi_layout=True,initial_cfl=True,schedule=schedule))
        (path/'case.json').write_text(json.dumps(metadata,indent=1,allow_nan=False)+'\n')
        digest=array_sha(u);file=ref/('array_'+digest+'.npy')
        with file.open('xb') as f:np.save(f,u,allow_pickle=False)
        entries[cj['case']]=dict(canonical=cj,initial=initial,
            reference=dict(filename=file.name,shape=list(u.shape),dtype=u.dtype.str,file_sha256=sha256(file),array_byte_sha256=digest))
        rows.append(dict(case=cj['case'],pass_=True,expected_steps=cj['nstep'],schedule=schedule));paths.append(path)
    report=dict(schema=PROTOCOL_SCHEMA,N=N,test_only=N!=DEFAULT_N,protocol=protocol_definition(N),
                protocol_sha256=protocol_hash(N),case_count=4,pass_=True,cases=rows)
    (out/'gates_2c.json').write_text(json.dumps(report,indent=1,allow_nan=False)+'\n')
    (out/'cases_2c.txt').write_text(''.join(os.path.relpath(p,ROOT)+'\n' for p in paths))
    snapshot={rel:md5(_safe(out,rel)) for rel in ['cases_2c.txt','gates_2c.json']+[n+'/'+p for n in case_names(N) for p in sorted(INPUT_FILES)]}
    manifest=dict(schema=SCHEMA,N=N,protocol=protocol_definition(N),protocol_sha256=protocol_hash(N),
                  generator_source_md5=md5(Path(__file__)),input_snapshot=snapshot,cases=entries)
    mp=ref/'manifest.json'
    with mp.open('x') as f:f.write(json.dumps(manifest,indent=1,allow_nan=False)+'\n')
    pin=sha256(mp);verify_inputs(out,mp,pin,fresh=True)
    return report,paths,mp,pin


def main(argv=None):
    ap=argparse.ArgumentParser(description=__doc__.split('\n')[0]);sub=ap.add_subparsers(dest='command',required=True)
    gen=sub.add_parser('generate');gen.add_argument('--out',type=Path,default=DEFAULT_OUT)
    gen.add_argument('--reference-out',type=Path,default=DEFAULT_REFERENCE);gen.add_argument('--test-grid',type=int,choices=(16,32))
    check=sub.add_parser('verify');check.add_argument('--runs',type=Path,required=True)
    check.add_argument('--manifest',type=Path,required=True);check.add_argument('--sha256',required=True)
    check.add_argument('--fresh',action='store_true');check.add_argument('--production',action='store_true')
    args=ap.parse_args(argv)
    if args.command=='generate':
        _,_,path,pin=generate(args.out,args.reference_out,args.test_grid or DEFAULT_N)
        print(json.dumps(dict(manifest=str(path),sha256=pin)))
    else:
        d=verify_inputs(args.runs,args.manifest,args.sha256,fresh=args.fresh,production=args.production)
        print('pilot inputs/reference verified:',len(d['cases']))


if __name__=='__main__':main()
