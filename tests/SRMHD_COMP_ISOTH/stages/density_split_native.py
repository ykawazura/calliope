#!/usr/bin/env python3
"""Prepare and check a fixed exploratory native density-split MHD matrix.

No solver, compiler or scheduler is launched. Existing scientific modules are
imported only inside the dedicated four-slot compute allocation. Their globals
and historical gates are never changed. A scalar exact-D oracle is not used.
"""
import argparse
import hashlib
import importlib
import json
import math
import os
from pathlib import Path, PurePosixPath
import platform
import re
import shutil
import sys
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
ROOT_NAME = 'calliope_srmhd_density_split_native_20261213'
REVIEW_ROOT_NAME = 'calliope_srmhd_density_split_review_20261214'
SPEC = HERE/'density_split_native_spec.json'
SPEC_SHA256 = 'ccb398eff5cbe26b16dfb42a58c82ea7ce30d57bca3bc071c1349ed4d6fa45c3'
SCHEMA = 'srmhd-density-split-native-input-v1'
RUN_SCHEMA = 'srmhd-density-split-native-run-v1'
DEFAULT_OUT = ROOT/'tests/SRMHD_COMP_ISOTH/runs/density_split_native_20261213'
CASEFILE, GATEFILE = 'cases_density_split_native.txt', 'gates_density_split_native.json'
POSTCHECK, SUMMARY = 'postcheck_density_split_native.json', 'summary_density_split_native.json'
FIELDS = ('lnD','sx','sy','sz','bx','by','bz')
INPUTS = {'case.json','calliope.in','nproc','exe','ic/time.dat'} | {'ic/'+n+'.dat' for n in FIELDS}
SHA = re.compile('[0-9a-f]{64}')
STEPS_RE = re.compile(r'^\s*# of steps advanced\s+(\d+)\s*$',re.M)


def need(ok, message):
    if not ok:
        raise ValueError(message)


def plain(path):
    p = Path(os.path.abspath(path))
    need(not any(q.is_symlink() for q in (p,*p.parents)), 'aliased path')
    return p


def relative(name):
    need(type(name) is str and bool(name), 'relative name required')
    p = PurePosixPath(name)
    need(not p.is_absolute() and p.as_posix()==name and '..' not in p.parts and '\\' not in name, 'unsafe relative path')
    return p


def safe(root,name):
    p = plain(plain(root)/relative(name)); need(p.is_file(),'missing regular artifact')
    return p


def descriptor(path):
    p = plain(path); need(p.is_file(),'missing regular file'); b=p.read_bytes()
    return dict(size_bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),md5=hashlib.md5(b).hexdigest())


def strict_json(path):
    def pairs(items):
        d={}
        for k,v in items:
            need(k not in d,'duplicate JSON key'); d[k]=v
        return d
    return json.loads(plain(path).read_text(),object_pairs_hook=pairs,
                      parse_constant=lambda x: (_ for _ in ()).throw(ValueError('nonfinite JSON')))


def pinned(path,pin):
    need(type(pin) is str and SHA.fullmatch(pin),'invalid external SHA256')
    need(descriptor(path)['sha256']==pin,'external file pin differs')
    return strict_json(path)


def write_new(path,text):
    with plain(path).open('x') as f:
        f.write(text)


def write_json(path,data):
    write_new(path,json.dumps(data,indent=2,sort_keys=True,allow_nan=False)+'\n')


def read_spec():
    return pinned(SPEC,SPEC_SHA256)


def canonical_locations(runs=None,run=None,manifest=None):
    wanted=plain(ROOT/'tests/SRMHD_COMP_ISOTH/runs/density_split_native_20261213')
    reference=Path(str(wanted)+'_reference')/'manifest.json'
    if runs is not None:need(plain(runs)==wanted,'noncanonical native run root')
    if run is not None:
        p=plain(run);need(p.parent==wanted and p.name in case_names(),'noncanonical native case output')
    if manifest is not None:need(plain(manifest)==reference,'noncanonical native reference manifest')
    return wanted


def compute_guard(environ=None,isolated=None,no_bytecode=None,system=None,root_name=None):
    e=os.environ if environ is None else environ
    need((sys.flags.isolated if isolated is None else isolated)==1 and
         bool(sys.dont_write_bytecode if no_bytecode is None else no_bytecode),'compute requires -I -B')
    need((platform.system() if system is None else system)=='Linux' and
         (ROOT.name if root_name is None else root_name) in (ROOT_NAME,REVIEW_ROOT_NAME,'calliope_srmhd_density_split_dt_20261214','calliope_srmhd_density_split_dt_20261214_r2'),'dedicated TSUBAME compute root required')
    need(e.get('NSLOTS')=='4' and e.get('NHOSTS')=='1' and
         re.fullmatch('[1-9][0-9]*',e.get('JOB_ID','')) is not None,'allocated four slots and one host required')


def packages():
    compute_guard()
    if str(HERE) not in sys.path:
        sys.path.insert(0,str(HERE))
    return SimpleNamespace(**{k:importlib.import_module(v) for k,v in dict(np='numpy',G='gen_ic',
        C='srmhd_case',S3='srmhd_rhs3d',R='srmhd_reg',K='check_driven_perf').items()})


def matrix():
    rows=[]
    for n in (1,8):
        for variant in ('old','default','log','split'):
            rows.append((f'small_hyper_{variant}_n{n}',16,n,1/4096,'smooth','hyper',variant,False,None))
        for variant in ('log','split'):
            rows.append((f'small_zero_{variant}_n{n}',16,n,1/4096,'smooth','zero',variant,False,None))
    for variant in ('log','split'):
        rows.append((f'uniform_{variant}_n1',16,1,1/4096,'uniform','hyper',variant,False,None))
    for variant in ('log','split'):
        for n in (64,128,256):
            rows.append((f'smooth_N32_{variant}_n{n}',32,n,.25/n,'smooth','hyper',variant,False,None))
    rows.append(('active_RJD_split_n8',16,8,1/4096,'active','hyper','split',True,None))
    for name in ('reject_unknown','reject_filter','reject_pruned'):
        rows.append((name,16,1,1/4096,'smooth','hyper','split',False,name))
    return rows


def case_names():
    return [r[0] for r in matrix()]


def expected_case(name):
    s=read_spec(); row=next((r for r in matrix() if r[0]==name),None)
    need(row is not None,'unknown canonical case')
    _,N,n,dt,profile,diff,variant,reg,reject=row
    h=1+4*s['theta']; B0=math.sqrt(s['sigma0']*h)
    dissip=dict(s['diffusion'])
    if diff=='zero':
        dissip.update(lmd=0.,lmd_h=0.)
    # Explicitly include exponent defaults for the unchanged momentum/B IF.
    dissip.update(nu_h_exp=4,eta_h_exp=4)
    # RJD uses every Nyquist-zero derivative mode, independently of dealiasing.
    # srmhd_reg.F90 computes K2max from kx_d/ky_d/kz_d, not the state filter.
    dl=2*math.pi/N; kd_max=N//2-1
    return dict(schema=SCHEMA,case=name,N=N,grid=[N]*3,nstep=n,dt=dt,t_end=n*dt,
        theta=s['theta'],h=h,B0=B0,sigma0=s['sigma0'],profile=profile,diffusion=diff,
        variant=variant,density_diffusion_form='split_D' if variant=='split' else 'log',
        omit_form=variant in ('old','default'),binary_kind='old' if variant=='old' else 'new',
        nproc=4,dims=[2,2],mpi=dict(dim_decomp=2,dim1=2),dissip=dissip,
        reg_on=reg,forcing=False,budget_columns=(24 if reg else 22) if variant=='split' else 20,
        dt_adv=.5/(3*N/(2*math.pi)),dt_reg=2/(.5*dl*3*kd_max*kd_max),
        expected_rejection=reject,rejection_marker=s['rejections'].get(reject),
        ic_used_by_native=reject!='reject_pruned',
        spec_sha256=SPEC_SHA256,scientific_verdict='not_assessed',production_adoption=False)


def source_authority(path,pin):
    sources=pinned(path,pin); need(type(sources) is dict and bool(sources),'source map required')
    s=read_spec()
    required={str(p.relative_to(ROOT)) for p in (Path(__file__).resolve(),SPEC,HERE/'test_density_split_native.py',HERE/'build_density_split.py',HERE/'job-density-split-native.sh')}
    required|={'src/model/SRMHD_COMP_ISOTH/params.F90','src/model/SRMHD_COMP_ISOTH/advance.F90'}
    need(required<=set(sources),'new compiled/workflow source authority incomplete')
    for n,h in sources.items():
        relative(n);need(type(h) is str and SHA.fullmatch(h),'invalid source digest')
        need(Path(n).suffix.lower() not in ('.o','.mod','.a') and Path(n).name!='calliope','compiled artifact in source authority')
        need(descriptor(safe(ROOT,n))['sha256']==h,'committed source changed')
    for n,h in s['immutable_helpers'].items():
        need(sources.get(n)==h and descriptor(safe(ROOT,n))['sha256']==h,'immutable helper differs')
    return sources


def build_authority(path,pin,source_pin):
    b=pinned(path,pin)
    need(b['schema']=='srmhd-density-split-build-v1' and b['pass_'] is True and
         b['source_manifest_sha256']==source_pin and b['source_unchanged'] is True and
         b['dependencies_unchanged'] is True and b['serial'] is True,'successful isolated new build required')
    binary=b['binary']; p=safe(ROOT,binary['path']); actual=descriptor(p)
    need(actual['sha256']==binary['sha256'] and actual['md5']==binary['md5'] and
         actual['size_bytes']==binary['size'] and os.access(p,os.X_OK),'candidate binary differs')
    need(str(binary['path']).startswith('bin/calliope_srmhd_density_split_'),'new dedicated binary required')
    return b


def old_authority(path,pin,exe=None):
    d=pinned(path,pin);s=read_spec(); b=d['binary'];need(Path(b['path']).is_absolute(),'absolute old binary binding required');p=plain(b['path'])
    need(d['schema']=='srmhd-density-split-old-binary-v1' and p.is_absolute() and
         d['old_compiled_source_sha256']==s['old_binary']['compiled_source_sha256'] and
         SHA.fullmatch(d['old_build_receipt_sha256']),'old compiled authority differs')
    need(exe is None or plain(exe)==p,'old binary path differs from binding')
    need(b['sha256']==s['old_binary']['sha256'] and descriptor(p)['sha256']==b['sha256'] and
         os.access(p,os.X_OK),'old binary bytes differ')
    return d


def namelist(cj):
    C=packages().C
    nml=C.make_nml(ic=('restart' if cj['ic_used_by_native'] else 'zero',{}),mpi=cj['mpi'],box=dict(nlx=cj['N'],nly=cj['N'],nlz=cj['N'],pruned=False),
        time=dict(dt=cj['dt'],nstep=cj['nstep'],cfl=.5,reset_method="'stop'"),
        phys=dict(theta=cj['theta'],**cj['dissip']),num=dict(filter_lnD=False,filter_mom=True,filter_mag=True,
            rec_tol=1e-14,rec_maxit=100,s_abort=100.),sr_diag=dict(write_intvl_cons=0.,budget=True),
        diag=dict(write_intvl=0.,write_intvl_2D=0.,write_intvl_3D=0.),force=dict(driven=False))
    if not cj['omit_form']:
        nml['numerics_parameters']['density_diffusion_form']="'"+cj['density_diffusion_form']+"'"
    nml['reg_parameters']=dict(reg_on=cj['reg_on'],reg_C2=.5,cfl_reg=2.,reg_stage_stats=True)
    if cj['expected_rejection']=='reject_unknown':nml['numerics_parameters']['density_diffusion_form']="'unknown'"
    if cj['expected_rejection']=='reject_filter':nml['numerics_parameters']['filter_lnD']=True
    if cj['expected_rejection']=='reject_pruned':nml['box_parameters']['pruned']=True
    return nml


def make_map(cj,g):
    q=packages();np,S3,Reg=q.np,q.S3,q.R.RegMap
    base=Reg if cj['reg_on'] else S3.Map; split=cj['density_diffusion_form']=='split_D'
    class Mirror(base):
        def __init__(self):
            kw=dict(dissip=cj['dissip'],filters=(False,True,True),rec_tol=1e-14,rec_maxit=100)
            if cj['reg_on']:kw.update(sensor='RJ',C2=.5,form='D',s_abort=100.)
            super().__init__(g,cj['theta'],**kw)
            self.NBGT=base.NBGT+(2 if split else 0);self.reg_rows=[]
        def prim(self,u):
            w=self.real(u)
            need(bool(np.isfinite(w).all()) and float(np.abs(w[0]).max())<=100,'mirror stage state finite/range')
            p=super().prim(u)
            need(all(np.isfinite(p[k]).all() for k in ('D','rho','W','v','B','S')) and
                 bool((p['D']>0).all()) and bool((p['rho']>0).all()) and
                 bool((np.sum(p['v']**2,axis=0)<1).all()),'mirror stage physical domain')
            return p
        def rhs(self,p):
            r=super().rhs(p)
            if split:
                if cj['dissip']['lmd']!=0 or cj['dissip']['lmd_h']!=0:
                    corr=g.ifft(-self.rate[0]*g.fft(p['D']))/p['D']-g.ifft(-self.rate[0]*p['u'][0])
                    need(bool(np.isfinite(corr).all()),'nonfinite mirror correction')
                    r['corr_k']=g.fft(corr);r['exp'][0]=r['exp'][0]+r['corr_k']
                else:r['corr_k']=np.zeros_like(r['exp'][0])
            return r
        def stage_budget(self,p,r):
            b=super().stage_budget(p,r)
            if not split:return b
            applied=g.ifft(r['corr_k'])
            eD=S3.dE_dU(self.theta,p['rho'],p['v'],p['B'],p['W'])[0]
            return np.concatenate([b,[float(np.sum(p['D']*applied))*self.dV,
                                      float(np.sum(p['D']*eD*applied))*self.dV]])
        def budget_row(self,t,dt,m0,m1,b):
            b0=b[:-2] if split else b
            row=Reg.budget_row(self,t,dt,m0,m1,b0) if cj['reg_on'] else S3.Map.budget_row(t,dt,m0,m1,b0)
            return row+list(b[-2:]) if split else row
        def step(self,p,t,dt,budget=True):
            if cj['reg_on']:self.want_stats=True
            answer=super().step(p,t,dt,budget)
            if cj['reg_on']:
                st=self.last_stats;self.reg_rows.append([t,dt,cj['dt_reg'],st[0]/(.5*self.Delta),st[1],st[2]])
            return answer
    return Mirror()


def initial_state(cj):
    q=packages();np,G=q.np,q.G;g=G.Grid(cj['N'],cj['N'],cj['N']);X,Y,Z=g.X,g.Y,g.Z
    B0=cj['B0'];rho=1+.3*np.cos(4*X);a=.03*math.sqrt(2/3)
    v=(a*np.sin(Y),a*np.sin(Z),a*np.sin(X));B=(.05*B0*np.sin(Z),.05*B0*np.sin(X),B0*(1+.05*np.sin(Y)))
    if cj['profile']=='uniform':rho=np.ones_like(X);v=(.02+0*X,.01+0*X,-.01+0*X);B=(0*X,0*X,B0+0*X)
    if cj['profile']=='active':
        dl=2*math.pi/cj['N'];mask=(X-math.pi-dl/2)**2+(Y-math.pi)**2+(Z-math.pi)**2<(3*dl)**2
        rho=rho*np.exp(1.2*mask)
    lk,sk,bk=G.state_from_prim(g,cj['theta'],rho,v,B)
    u=np.asarray([lk]+list(sk)+list(bk));m=make_map(cj,g);p=m.prim(m.filter_state(u));mon=m.monitors(p)
    need(mon['divb_max']<=read_spec()['gates']['geometry_atol'],'initial divB gate')
    nu=float(m.viscosity(p).max()) if cj['reg_on'] else 0.
    if cj['reg_on']:need(nu>0,'initial RJD must be active before run')
    initial=dict(M0=mon['M'],E0=mon['E'],rho_min=mon['rho_min'],D_min=mon['D_min'],W_max=mon['W_max'],
        v_max=mon['v_max'],divb_max=mon['divb_max'],nu_max=nu,
        initial_cons=m.cons_row(0.,cj['dt'],mon,mon['M']))
    return g,m,u,initial


def new_tree(path,other=()):
    p=plain(path)
    need(ROOT in p.parents and not p.exists() and p.parent.is_dir(),'new output tree inside dedicated root required')
    for q in other:
        q=plain(q);need(p!=q and p not in q.parents and q not in p.parents,'overlapping authority/output trees')
    return p


def prepare(out,source_manifest,source_sha256,build_receipt,build_sha256,old_context,old_context_sha256,old_exe):
    compute_guard();canonical_locations(runs=out);sources=source_authority(source_manifest,source_sha256)
    built=build_authority(build_receipt,build_sha256,source_sha256);old=old_authority(old_context,old_context_sha256,old_exe)
    out=new_tree(out,[source_manifest,build_receipt,old_context,old_exe]);ref=new_tree(Path(str(out)+'_reference'),[out,source_manifest,build_receipt,old_context,old_exe])
    q=packages();np,G,C=q.np,q.G,q.C;cache={}
    for name in case_names():
        cj=expected_case(name);key=f'{cj["profile"]}_N{cj["N"]}'
        if key not in cache:cache[key]=initial_state(cj)
    out.mkdir();ref.mkdir();references={};ref_files={}
    for name,original in [('source_manifest.json',source_manifest),('build_receipt.json',build_receipt),('old_binding.json',old_context)]:
        with plain(original).open('rb') as src,(ref/name).open('xb') as dst:shutil.copyfileobj(src,dst)
        ref_files[name]=descriptor(ref/name)
    for key,(g,m,u,initial) in cache.items():
        array_sha=hashlib.sha256(u.tobytes()).hexdigest();filename='u_'+array_sha+'.npy'
        with (ref/filename).open('xb') as handle:np.save(handle,u,allow_pickle=False)
        ref_files[filename]=descriptor(ref/filename)
        references[key]=dict(filename=filename,array_sha256=array_sha,shape=list(u.shape),dtype=u.dtype.str)
    for name in case_names():
        cj=expected_case(name);key=f'{cj["profile"]}_N{cj["N"]}';g,m,u,_=cache[key]
        # Initial diagnostics use this case's actual dt/reg configuration.
        own=make_map(cj,g);p=own.prim(own.filter_state(u));mon=own.monitors(p)
        initial=dict(M0=mon['M'],E0=mon['E'],initial_cons=own.cons_row(0.,cj['dt'],mon,mon['M']),
            rho_min=mon['rho_min'],D_min=mon['D_min'],W_max=mon['W_max'],v_max=mon['v_max'],
            divb_max=mon['divb_max'],nu_max=float(own.viscosity(p).max()) if cj['reg_on'] else 0.)
        run=out/name;run.mkdir();G.write_restart(str(run/'ic'),g,u[0],u[1:4],u[4:7])
        lk,sk,bk,_=G.read_restart(str(run/'ic'),g);back=np.asarray([lk]+list(sk)+list(bk))
        need(back.tobytes()==u.tobytes(),'IC readback byte mismatch')
        binary=old['binary'] if cj['binary_kind']=='old' else built['binary']
        cj.update(initial=initial,reference=key,exe=binary['path'],exe_sha256=binary['sha256'],
            gates=dict(pass_=True,readback_equal=True),source_manifest_sha256=source_sha256)
        write_json(run/'case.json',cj);write_new(run/'nproc','4\n');write_new(run/'exe',cj['exe']+'\n')
        write_new(run/'calliope.in',C.render(namelist(cj)))
    write_new(out/CASEFILE,'\n'.join(case_names())+'\n')
    write_json(out/GATEFILE,dict(schema=SCHEMA,pass_=True,cases=case_names(),normal_cases=21,rejections=3,
        spec_sha256=SPEC_SHA256,native_executions=0,forcing_runtime_excluded=True,production_adoption=False))
    snapshot={}
    for name in case_names():
        for leaf in INPUTS:snapshot[name+'/'+leaf]=descriptor(safe(out,name+'/'+leaf))
    for leaf in (CASEFILE,GATEFILE):snapshot[leaf]=descriptor(out/leaf)
    manifest=dict(schema=SCHEMA,pass_=True,spec_sha256=SPEC_SHA256,case_names=case_names(),
        sources_sha256=source_sha256,build_sha256=build_sha256,old_binding_sha256=old_context_sha256,
        reference_files=ref_files,references=references,input_snapshot=snapshot,
        source_authority='new committed compiled/workflow source map',helper_authority=read_spec()['immutable_helpers'],
        old_compiled_source_sha256=read_spec()['old_binary']['compiled_source_sha256'],native_executions=0)
    write_json(ref/'manifest.json',manifest)
    # Recheck authorities and every fresh input before reporting preparation.
    pin=descriptor(ref/'manifest.json')['sha256'];verify_inputs(out,ref/'manifest.json',pin,fresh=True)
    return dict(pass_=True,runs=str(out),manifest=str(ref/'manifest.json'),sha256=pin,cases=24,
        normal_cases=21,expected_rejections=3,native_executions=0,production_adoption=False)


def read_manifest(path,pin):
    canonical_locations(manifest=path);d=pinned(path,pin);base=plain(path).parent
    need(d['schema']==SCHEMA and d['pass_'] is True and d['spec_sha256']==SPEC_SHA256 and
         d['case_names']==case_names(),'manifest canonical schema/spec/matrix differs')
    need({p.name for p in base.iterdir()}==set(d['reference_files'])|{Path(path).name},'reference leaf set differs')
    for n,h in d['reference_files'].items():need(descriptor(safe(base,n))==h,'reference bytes changed')
    sources=source_authority(base/'source_manifest.json',d['sources_sha256'])
    b=build_authority(base/'build_receipt.json',d['build_sha256'],d['sources_sha256'])
    old=old_authority(base/'old_binding.json',d['old_binding_sha256'])
    need(d['helper_authority']==read_spec()['immutable_helpers'] and
         d['old_compiled_source_sha256']==read_spec()['old_binary']['compiled_source_sha256'],'authority scopes differ')
    return d,b,old


def load_reference(run,cj,d,ref):
    q=packages();np,G=q.np,q.G
    wanted=expected_case(run.name);need(set(cj)==set(wanted)|{'initial','reference','exe','exe_sha256','gates','source_manifest_sha256'},'case key set differs')
    need(all(cj[k]==v for k,v in wanted.items()),'canonical case scalars differ')
    need(cj['reference']==f'{cj["profile"]}_N{cj["N"]}' and cj['gates']==dict(pass_=True,readback_equal=True)
         and cj['source_manifest_sha256']==d['sources_sha256'],'case reference/generation authority differs')
    entry=d['references'][cj['reference']];p=safe(ref,entry['filename'])
    need(entry['filename']=='u_'+entry['array_sha256']+'.npy','unsafe array basename')
    u=np.load(p,allow_pickle=False)
    need(u.shape==(7,cj['N'],cj['N'],cj['N']//2+1) and list(u.shape)==entry['shape'] and
         u.dtype==np.dtype('complex128') and u.dtype.str==entry['dtype'] and bool(np.isfinite(u).all()) and
         hashlib.sha256(u.tobytes()).hexdigest()==entry['array_sha256'],'reference array payload differs')
    need({p.name for p in (run/'ic').iterdir()}=={n+'.dat' for n in FIELDS}|{'time.dat'},'IC exact eight-leaf set differs')
    g=G.Grid(cj['N'],cj['N'],cj['N'])
    for n in FIELDS:need(safe(run,'ic/'+n+'.dat').stat().st_size==16*cj['N']**2*(cj['N']//2+1),'IC record size differs')
    lk,sk,bk,t=G.read_restart(str(run/'ic'),g);actual=np.asarray([lk]+list(sk)+list(bk))
    need(t==0 and actual.tobytes()==u.tobytes(),'saved IC differs from fixed NPY bytes')
    return g,u


def verify_inputs(runs,manifest,pin,fresh=False):
    compute_guard();canonical_locations(runs=runs,manifest=manifest);runs=plain(runs);d,b,old=read_manifest(manifest,pin);q=packages()
    need({p.name for p in runs.iterdir() if p.is_dir()}==set(case_names()),'run matrix directories differ')
    if fresh:need({p.name for p in runs.iterdir()}==set(case_names())|{CASEFILE,GATEFILE},'fresh run root leaf set differs')
    expected_snapshot={name+'/'+n for name in case_names() for n in INPUTS}|{CASEFILE,GATEFILE}
    need(set(d['input_snapshot'])==expected_snapshot,'input authority leaf set differs')
    for n,h in d['input_snapshot'].items():need(descriptor(safe(runs,n))==h,'pinned input changed')
    need((runs/CASEFILE).read_text().splitlines()==case_names(),'case order differs')
    for name in case_names():
        run=runs/name;cj=strict_json(safe(run,'case.json'));load_reference(run,cj,d,Path(manifest).parent)
        binary=old['binary'] if cj['binary_kind']=='old' else b['binary']
        need(cj['exe']==binary['path'] and cj['exe_sha256']==binary['sha256'] and
             cj['source_manifest_sha256']==d['sources_sha256'] and cj['gates']==dict(pass_=True,readback_equal=True),'case authority differs')
        need((run/'nproc').read_text()=='4\n' and (run/'exe').read_text()==cj['exe']+'\n' and
             (run/'calliope.in').read_text()==q.C.render(namelist(cj)),'canonical physical input differs')
        if fresh:need({p.name for p in run.iterdir()}=={'ic','case.json','nproc','exe','calliope.in'},'case is not fresh')
    return dict(pass_=True,cases=24,fresh=bool(fresh),native_executions=0)


def executed_input(run,cj,C):
    a=safe(run,'calliope_run.in').read_text().splitlines();b=C.render(namelist(cj)).splitlines()
    need(len(a)==len(b),'executed input line set differs');count=0
    for actual,wanted in zip(a,b):
        if re.fullmatch(r'\s*max_wall_time\s*=.*',wanted):
            m=re.fullmatch(r'\s*max_wall_time\s*=\s*([+0-9.eEdD-]+)\s*',actual)
            need(m is not None and math.isfinite(float(m[1].lower().replace('d','e'))) and float(m[1].lower().replace('d','e'))>0,'executed wall limit invalid');count+=1
        else:need(actual==wanted,'executed physical input changed')
    need(count==1,'one executed wall allowance required')


def parse_stats(text,cj):
    rows=[l for l in text.splitlines() if 'reg_stage_stats:' in l]
    need(len(rows)==1,'one all-stage stats row required')
    m=re.fullmatch(r'\s*SRMHD_COMP_ISOTH reg_stage_stats: reg_on=([TF]) calls=(\d+) active_calls=(\d+) invalid_calls=(\d+) max_nu_ratio=\s*([+0-9.eEdD-]+)\s*',rows[0])
    need(m is not None,'malformed stage stats');c,a,i=map(int,m.groups()[1:4]);nu=float(m[5].lower().replace('d','e'))
    need(m[1]==('T' if cj['reg_on'] else 'F') and c==(3*cj['nstep'] if cj['reg_on'] else 0) and
         0<=a<=c<2**63 and i==0 and math.isfinite(nu) and 0<=nu<=1,'invalid all-stage stats')
    need((a>0 and nu>0) if cj['reg_on'] else (a==0 and nu==0),'required active/inactive RJD status differs')
    return dict(reg_on=cj['reg_on'],calls=c,active_calls=a,invalid_calls=i,max_nu_ratio=nu)


def budget_compare(np,actual,want,scale,dt):
    need(actual.shape==want.shape and bool(np.isfinite(actual).all()) and bool(np.isfinite(want).all()),'mirror budget schema/finite')
    bound=np.full(want.shape,1e-11)
    bound[:,[2,5,6,11,12,13,14]]=128*np.finfo(float).eps*scale/dt
    need(bool((np.abs(actual-want)<=bound+1e-10*np.abs(want)).all()),'same-stage mirror budget differs')
    return float(np.max(np.abs(actual-want)))


def check_run(run,manifest,pin):
    compute_guard();canonical_locations(run=run,manifest=manifest);run=plain(run);result=dict(schema=RUN_SCHEMA,case=run.name,pass_=False,notes=[],scientific_verdict='not_assessed',production_adoption=False)
    try:
        d,b,old=read_manifest(manifest,pin);q=packages();np,K=q.np,q.K;cj=strict_json(safe(run,'case.json'))
        for leaf in (CASEFILE,GATEFILE):need(descriptor(safe(run.parent,leaf))==d['input_snapshot'][leaf],'batch input changed')
        for n in INPUTS:need(descriptor(safe(run,n))==d['input_snapshot'][run.name+'/'+n],'original case input changed')
        g,u0=load_reference(run,cj,d,Path(manifest).parent);executed_input(run,cj,q.C)
        binary=old['binary'] if cj['binary_kind']=='old' else b['binary']
        need(cj['exe']==binary['path'] and cj['exe_sha256']==binary['sha256'] and
             safe(run,'nproc').read_text()=='4\n' and safe(run,'exe').read_text()==cj['exe']+'\n' and
             safe(run,'calliope.in').read_text()==q.C.render(namelist(cj)),'case executable/input authority differs')
        return check_outputs(run,cj,g,u0)
    except Exception as err:
        result['pass_']=False
        result['notes'].append(type(err).__name__+': '+str(err)[:180])
    return result


def check_outputs(run,cj,g,u0):
    """Check already-authorized output read-only; the caller binds inputs and bytes.

    May read a frozen origin outside ROOT. Never writes or authenticates it as a
    new execution. Scientific imports still require the dedicated allocation.
    """
    compute_guard();run=plain(run);result=dict(schema=RUN_SCHEMA,case=run.name,pass_=False,notes=[],scientific_verdict='not_assessed',production_adoption=False)
    try:
        q=packages();np,K=q.np,q.K
        text=safe(run,'calliope.out.std').read_text(errors='replace');status=safe(run,'exit_status').read_text().strip()
        need(not list(run.glob('chunk_*')),'partial/restart chunk forbidden')
        if cj['expected_rejection']:
            need(re.fullmatch(r'exit [1-9][0-9]*',status) and cj['rejection_marker'] in text and not STEPS_RE.findall(text),'expected early rejection not established')
            need({p.name for p in (run/'restart').iterdir()}=={n+'.dat' for n in FIELDS}|{'time.dat'},'seed restart exact leaf set differs')
            for n in [f+'.dat' for f in FIELDS]+['time.dat']:need(safe(run,'restart/'+n).read_bytes()==safe(run,'ic/'+n).read_bytes(),'rejected run changed seeded restart')
            for name in ('conservation.dat','budget.dat','cfl.dat','reg.dat'):
                p=run/name
                if p.exists():need(not any(l.strip() and not l.lstrip().startswith('#') for l in p.read_text().splitlines()),'rejected run advanced a numerical table')
            result.update(pass_=True,classification='expected_input_rejection',native_advanced_steps=0,seed_restart_unchanged=True)
            return result
        need(status=='exit 0' and STEPS_RE.findall(text)==[str(cj['nstep'])],'normal complete fixed-step native run required')
        stripped='\n'.join(l for l in text.splitlines() if 'Reading force_parameters failed' not in l)
        need(re.search(r'MPI_ERR|ERROR STOP|ABORT|recovery_fail|closure_fail',stripped,re.I) is None,'native failure marker')
        stats=parse_stats(text,cj);n,dt,N=cj['nstep'],cj['dt'],cj['N'];tables={}
        shapes={'conservation.dat':(n+1,27),'budget.dat':(n,cj['budget_columns']),'cfl.dat':(n,7)}
        if cj['reg_on']:shapes['reg.dat']=(n,6)
        for name,shape in shapes.items():
            a=np.atleast_2d(np.loadtxt(K.safe(run,name)))
            need(a.shape==shape and bool(np.isfinite(a).all()) and bool((a[:,1]==dt).all()) and
                 float(np.abs(a[:,0]-np.arange(shape[0])*dt).max())<=1e-9*dt,'native table shape/clock/finite gate')
            tables[name]=a
        cons,cf,budget=tables['conservation.dat'],tables['cfl.dat'],tables['budget.dat']
        K.counts(cons,N**3);K.counts(cf,N**3,5,6)
        need(bool((cons[:,17:21]>0).all()) and bool((cons[:,21]>=1).all()) and
             bool(((cons[:,22]>=0)&(cons[:,22]<1)).all()),'native positive/subluminal monitor gate')
        need(bool(np.allclose(cf[:,2],cj['dt_adv'],rtol=1e-11,atol=0)) and bool((cf[:,1]<=cf[:,2]).all()),'native advective CFL')
        if cj['reg_on']:
            rg=tables['reg.dat'];need(bool(np.allclose(rg[:,2],cj['dt_reg'],rtol=1e-11,atol=0)) and bool((rg[:,1]<=rg[:,2]).all()) and
                bool(((rg[:,3:5]>=0)&(rg[:,3:5]<=1)).all()) and float(rg[:,3].max())<=stats['max_nu_ratio']+1e-11 and bool((rg[:,5]>=0).all()),'RJD bound/stat gate')
        for name in ('out1d','out2d','out3d'):
            p=run/name;need(not p.is_symlink() and (not p.exists() or (p.is_dir() and not any(p.iterdir()))),'unexpected periodic field output')
        final_g,final=K.read_state(run,cj);m=make_map(cj,g);p0,p1=m.prim(m.filter_state(u0)),m.prim(final)
        mon0,mon1=m.monitors(p0),m.monitors(p1);scale=max(abs(mon0['M']),abs(mon0['E']),1.)
        expected=np.asarray([m.cons_row(0.,dt,mon0,mon0['M']),m.cons_row(n*dt,dt,mon1,mon0['M'])])
        physical=K.physical_rows(cons[[0,-1]],expected,scale)
        if cj['density_diffusion_form']=='split_D':
            header=safe(run,'budget.dat').read_text().splitlines()
            need(any(re.search(rf'# split_D:\s+{cj["budget_columns"]-1}:dMdt_density_correction\s+{cj["budget_columns"]}:eps_density_correction',l) for l in header),'split correction header/schema differs')
            semimass=budget[:,3]+budget[:,4]
            semiscale=np.maximum(np.maximum(abs(mon0['M'])/cj['dt_adv'],np.abs(budget[:,3])+np.abs(budget[:,4])),1.)
            need(bool((np.abs(semimass)<=256*np.finfo(float).eps*semiscale).all()),'split semidiscrete total mass rate not roundoff limited')
            if cj['profile']=='uniform' or cj['diffusion']=='zero':need(bool((budget[:,-2:]==0).all()),'zero/uniform correction must be exact zero')
        else:semimass=None
        mirror=None
        if N==16:
            reference=m.run(u0,dt,n);need(bool((np.abs(final-reference['u'])<=1e-11+1e-11*np.abs(reference['u'])).all()),'native/mirror terminal fields differ')
            K.physical_rows(cons,reference['cons'],scale)
            mirror=dict(field_max_abs=float(np.abs(final-reference['u']).max()),budget_max_abs=budget_compare(np,budget,reference['budget'],scale,dt))
            if cj['reg_on']:
                wanted_reg=np.asarray(m.reg_rows)
                need(wanted_reg.shape==tables['reg.dat'].shape and bool(np.isfinite(wanted_reg).all()) and
                     bool((np.abs(tables['reg.dat']-wanted_reg)<=1e-11+1e-10*np.abs(wanted_reg)).all()),'mirror RJD diagnostic differs')
        corr=budget[:,-2:] if cj['density_diffusion_form']=='split_D' else np.zeros((n,2))
        alias=budget[:,9]-corr[:,1]-(budget[:,20] if cj['reg_on'] else 0.)
        signed=dict(mass_change=float(cons[-1,2]-cons[0,2]),mass_drift_over_M0=float((cons[-1,2]-cons[0,2])/cons[0,2]),
            integral_N=float(np.sum(budget[:,3]*dt)),integral_IF=float(np.sum(budget[:,4]*dt)),
            integral_correction_mass=float(np.sum(corr[:,0]*dt)),integral_correction_energy=float(np.sum(corr[:,1]*dt)),
            integral_pure_alias=float(np.sum(alias*dt)),integral_mass_time_residual=float(np.sum(budget[:,5]*dt)),
            integral_energy_time_residual=float(np.sum(budget[:,11]*dt)),
            semidiscrete_mass_rate_max_abs=float(np.abs(semimass).max()) if semimass is not None else None,
            correction_is_inside_N=True,finite_dt_exact_mass_claim=False,classification='reported_only')
        json.dumps(signed,allow_nan=False)
        result.update(pass_=True,classification='operational_and_implementation_check_only',native_advanced_steps=n,
            stats=stats,timer=K.timer_check(text,n),mirror=mirror,recovered_physical_max_abs=physical,signed_budget=signed,
            observed_sha256={name:descriptor(safe(run,name))['sha256'] for name in tables})
        if cj['N']==16 and cj['profile']=='smooth' and cj['diffusion']=='hyper' and cj['variant'] in ('default','log'):
            result['compatibility_pair']=pair_bytes(run.parent,f'small_hyper_old_n{n}',run.name)
        if cj['N']==16 and cj['diffusion']=='zero' and cj['variant']=='split':
            result['zero_pair']=pair_bytes(run.parent,f'small_zero_log_n{n}',run.name,zero=True)
        if cj['profile']=='uniform' and cj['variant']=='split':
            result['uniform_pair']=pair_bytes(run.parent,'uniform_log_n1',run.name,zero=True)
    except Exception as err:
        result['pass_']=False
        result['notes'].append(type(err).__name__+': '+str(err)[:180])
    return result


def pair_bytes(runs,a,b,zero=False):
    a,b=runs/a,runs/b
    leaves=['conservation.dat','cfl.dat']+['restart/'+n+'.dat' for n in FIELDS]+['restart/time.dat']
    for leaf in leaves:need(safe(a,leaf).read_bytes()==safe(b,leaf).read_bytes(),'native compatibility byte difference')
    if zero:
        la=safe(a,'budget.dat').read_bytes().splitlines(keepends=True);lb=safe(b,'budget.dat').read_bytes().splitlines(keepends=True)
        aa=[l.rstrip(b'\r\n') for l in la if l.strip() and not l.lstrip().startswith(b'#')]
        bb=[l.rstrip(b'\r\n') for l in lb if l.strip() and not l.lstrip().startswith(b'#')]
        need(len(aa)==len(bb) and all(x==y[:20*26] and all(float(z)==0 for z in y[20*26:].split()) for x,y in zip(aa,bb)),'zero coefficient base-budget bytes differ')
    else:need(safe(a,'budget.dat').read_bytes()==safe(b,'budget.dat').read_bytes(),'legacy budget bytes differ')
    return dict(pass_=True,a=a.name,b=b.name,zero_correction_tail=zero,stdout_timers_excluded=True)


def analyze(runs,manifest,pin):
    compute_guard();canonical_locations(runs=runs,manifest=manifest);verify_inputs(runs,manifest,pin);runs=plain(runs);results=[]
    for name in case_names():
        cj=check_run(runs/name,manifest,pin);results.append(cj)
        if not cj['pass_']:return dict(schema=RUN_SCHEMA,pass_=False,cases=results,comparisons_created=False,production_adoption=False)
    pairs=[]
    for n in (1,8):
        root=f'small_hyper_';pairs.append(pair_bytes(runs,root+f'old_n{n}',root+f'default_n{n}'))
        pairs.append(pair_bytes(runs,root+f'old_n{n}',root+f'log_n{n}'))
        pairs.append(pair_bytes(runs,f'small_zero_log_n{n}',f'small_zero_split_n{n}',zero=True))
    pairs.append(pair_bytes(runs,'uniform_log_n1','uniform_split_n1',zero=True))
    convergence=self_convergence(runs)
    answer=dict(schema=RUN_SCHEMA,pass_=True,cases=results,comparisons_created=True,byte_pairs=pairs,self_convergence=convergence,
        normal_cases=21,expected_rejections=3,forcing_runtime_excluded=True,forcing_schema_contract=read_spec()['budget'],
        forcing_schema_native_verified=False,finite_dt_exact_mass_claim=False,production_adoption=False,scientific_verdict='not_assessed')
    json.dumps(answer,allow_nan=False)
    return answer


def self_convergence(runs):
    """Read the original six terminal states; ratios remain reported-only."""
    compute_guard();runs=plain(runs)
    q=packages();np=q.np;convergence=[]
    for variant in ('log','split'):
        states=[]
        for n in (64,128,256):
            cj=expected_case(f'smooth_N32_{variant}_n{n}');g,u=q.K.read_state(runs/cj['case'],cj)
            p=make_map(cj,g).prim(u);states.append(dict(lnrho=np.log(p['rho']),velocity=p['v'],magnetic=p['B']/cj['B0']))
        fields={}
        for field in states[0]:
            lo=float(np.sqrt(np.mean((states[0][field]-states[1][field])**2)))
            hi=float(np.sqrt(np.mean((states[1][field]-states[2][field])**2)))
            ratio=lo/hi if hi else None
            fields[field]=dict(coarse_half_L2=lo,half_quarter_L2=hi,ratio=ratio,observed_order=math.log2(ratio) if ratio and ratio>0 else None)
        convergence.append(dict(method=variant,fields=fields,classification='reported_only',accuracy_gate=False,scalar_exactD_oracle_used=False))
    return convergence


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True)
    gen=sub.add_parser('prepare')
    for n in ('source-manifest','build-receipt','old-context','old-exe','out-dir'):gen.add_argument('--'+n,type=Path,required=True)
    for n in ('source-sha256','build-sha256','old-context-sha256'):gen.add_argument('--'+n,required=True)
    verify=sub.add_parser('verify');verify.add_argument('--runs',type=Path,required=True);verify.add_argument('--fresh',action='store_true')
    check=sub.add_parser('check');check.add_argument('run',type=Path)
    analysis=sub.add_parser('analyze');analysis.add_argument('--runs',type=Path,required=True)
    for parser in (verify,check,analysis):
        parser.add_argument('--manifest',type=Path,required=True);parser.add_argument('--sha256',required=True)
    a=p.parse_args(argv)
    # Reject old/external output locations before a checker can write even a
    # failure record. These checks do not import scientific dependencies.
    if a.command=='prepare':canonical_locations(runs=a.out_dir)
    elif a.command=='check':canonical_locations(run=a.run,manifest=a.manifest)
    else:canonical_locations(runs=a.runs,manifest=a.manifest)
    if a.command=='prepare':result=prepare(a.out_dir,a.source_manifest,a.source_sha256,a.build_receipt,a.build_sha256,a.old_context,a.old_context_sha256,a.old_exe)
    elif a.command=='verify':result=verify_inputs(a.runs,a.manifest,a.sha256,a.fresh)
    elif a.command=='check':result=check_run(a.run,a.manifest,a.sha256);write_json(a.run/POSTCHECK,result)
    else:result=analyze(a.runs,a.manifest,a.sha256);write_json(a.runs/SUMMARY,result)
    print(json.dumps(dict(pass_=result['pass_'],command=a.command,production_adoption=False),sort_keys=True))
    return 0 if result['pass_'] else 1


if __name__=='__main__':
    raise SystemExit(main())
