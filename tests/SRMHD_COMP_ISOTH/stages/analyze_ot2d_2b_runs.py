#!/usr/bin/env python3
"""Native run gates and primitive recovery for the sixteen OT2D 2b cases.

Run on TSUBAME with one BLAS thread. No solver or job is started:
    python -I analyze_ot2d_2b_runs.py RUN [--out NEW_JSON]
The default new output is RUN/postcheck_2b.json. Exit 0 means the run's
comparison prerequisites hold, not that the epsilon limit has passed.

check_run returns JSON-safe diagnostics. recover_fields returns (q,detail),
with q=(log rho,v/eps,B/(eps sqrt(h))) for SR and (log rho,u,B) for the
parent. It reads the raw stored state without filtering or projecting it.
Gradients, z dependence and the unstepped endpoint sensor are report-only.
Explicit --reference-manifest/--reference-sha256 selects frozen canonical
NPY bytes instead of CPU-local floating-point regeneration. That mode uses
postcheck_2b_reference.json and never overwrites an original postcheck.
"""
import argparse
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import analyze_ot2d_parent_calib as U  # noqa: E402
import check_reg_stage_stats as RS    # noqa: E402
import gen_ic as G                     # noqa: E402
import gen_ot2d_2b as X                 # noqa: E402
import isoth_rhs3d as P                # noqa: E402
import ot2d_compare as CMP              # noqa: E402
import srmhd_case as SC                 # noqa: E402
import srmhd_reg as R                   # noqa: E402
import srmhd_rhs3d as S3                # noqa: E402
import stop_v2 as V                     # noqa: E402

TOL_REL,TOL_TIME_DT,TOL_DIVB=1e-12,1e-9,1e-12
SR_PHYSICAL_COLUMNS=tuple(range(1,24))+(26,27)
RE_STEPS=re.compile(r'^\s*# of steps advanced\s+(\d+)\s*$',re.M)
REFERENCE_MODE='frozen-canonical-reference-v1'
REFERENCE_SCHEMA='ot2d-2b-run-reference-v1'
LEGACY_POSTCHECK='postcheck_2b.json'
REFERENCE_POSTCHECK='postcheck_2b_reference.json'


def reference_mode(reference_manifest=None,reference_sha256=None):
    """Validate the argument pair and hash syntax without accessing any file."""
    if (reference_manifest is None)!=(reference_sha256 is None):
        raise ValueError('reference manifest and externally pinned SHA256 must be supplied together')
    if reference_manifest is None:
        return False
    if not isinstance(reference_sha256,str) or re.fullmatch(r'[0-9a-f]{64}',reference_sha256) is None:
        raise ValueError('reference SHA256 must be 64 lowercase hexadecimal characters')
    return True


def _reference_module():
    # Leave the original import path untouched until reference mode is
    # explicitly selected. The loader itself performs no regeneration.
    import ot2d_2b_reference
    return ot2d_2b_reference


def reference_info(sha256,detail=None):
    info=dict(mode=REFERENCE_MODE,manifest_sha256=sha256,
              data_origin='generation-side canonical NPY; stored states recovered at analysis runtime')
    if detail is not None:
        info['details']=detail
    return info


def same_state_bytes(actual,wanted):
    return actual.shape==wanted.shape and actual.dtype==wanted.dtype and actual.tobytes()==wanted.tobytes()


def binary_digest(path):
    return X.binary_digest(path)


def canonical_case(run):
    run=Path(run)
    cj=json.loads((run/'case.json').read_text())
    expected=X.expected_case(cj['code'],cj['N'],cj['eps'],cj['refinement'])
    for key,value in expected.items():
        if key not in cj or not U.same(cj[key],value):
            raise ValueError('canonical metadata differs: '+key)
    if run.name!=expected['case'] or run.is_symlink():
        raise ValueError('case directory differs from canonical case')
    return cj,expected


def protocol_check(run,cj):
    report=json.loads((Path(run).parent/'gates_2b.json').read_text())
    grids=report['actual_grids']
    want=X.protocol_definition(grids)
    digest=X.protocol_sha256(grids)
    notes=[]
    if report.get('schema')!=X.SCHEMA or not U.same(report.get('protocol'),want):
        notes.append('batch protocol definition differs from the canonical definition')
    if report.get('protocol_sha256')!=digest or cj.get('protocol_sha256')!=digest:
        notes.append('case or batch protocol hash differs')
    if not U.same(report.get('test_only'),want['test_only']) or not U.same(cj.get('test_only'),want['test_only']):
        notes.append('case or batch production/test-only label differs')
    if cj['N'] not in grids or report.get('nproc')!=4 or report.get('case_count')!=len(X.case_names(grids)):
        notes.append('case does not belong to the declared canonical batch')
    if 'grids' in report and not U.same(report['grids'],grids):
        notes.append('batch grid aliases disagree')
    rows=[r for r in report.get('cases',[]) if r.get('case')==cj['case']]
    if len(rows)!=1 or rows[0].get('pass_') is not True or rows[0].get('fails')!=[]:
        notes.append('case has no unique successful generation record')
    if report.get('pass_') is not True or report.get('failed_cases')!=[]:
        notes.append('batch generation gates did not pass')
    return dict(pass_=not notes,notes=notes,sha256=digest,actual_grids=grids,test_only=want['test_only'])


def input_check(run,cj,expected):
    notes=[]
    rec={}
    try:
        protocol=protocol_check(run,cj)
        rec['protocol']=protocol
        notes.extend(protocol['notes'])
        gate=cj.get('gates',{})
        required=('pass_','readback_equal','finite','recovery','positive_density','initial_cfl',
                  'mpi_layout','ic_records','pair_ic_equal')
        if any(gate.get(k) is not True for k in required) or gate.get('fails')!=[]:
            notes.append('case generation gate did not pass')
        wanted=U.parse_namelist(SC.render(X.namelist(expected)))
        actual=U.parse_namelist((run/'calliope.in').read_text())
        executed=U.parse_namelist((run/'calliope_run.in').read_text())
        notes.extend(U.input_changes(actual,wanted,set()))
        notes.extend('executed '+s for s in U.input_changes(executed,wanted,{('terminate','max_wall_time')}))
        wall=executed.get('terminate',{}).get('max_wall_time')
        if isinstance(wall,bool) or not isinstance(wall,(int,float)) or not math.isfinite(wall) or wall<=0:
            notes.append('executed wall limit is not finite and positive')
        if (run/'nproc').read_text().strip()!='4' or (run/'exe').read_text().strip()!=expected['exe']:
            notes.append('nproc or executable differs from canonical NP4 setup')
        observed=binary_digest(expected['exe'])
        rec['binary_md5']=observed
        if observed!=expected['exe_md5']:
            notes.append('actual executable MD5 differs from canonical binary')
        rec['calliope_in_md5']=X.O.md5(run/'calliope.in')
        if rec['calliope_in_md5']!=cj.get('calliope_in_md5'):
            notes.append('input file hash changed')
    except (OSError,ValueError,KeyError,TypeError,AssertionError) as err:
        notes.append('input cannot be verified: '+str(err)[:200])
    return dict(pass_=not notes,notes=notes,**rec)


def _model(canonical):
    g=G.Grid(*canonical['grid'])
    nml=X.namelist(canonical)
    if canonical['code']=='sr':
        num=nml['numerics_parameters']
        m=S3.Map(g,canonical['sr_theta'],canonical['hyper'],
                 rec_tol=num['rec_tol'],rec_maxit=num['rec_maxit'])
    else:
        m=P.ParentMap(g,nml['physical_parameters']['beta0']/2,canonical['hyper'])
    return g,m


def _load_state(run,cj,canonical,location,expected_hashes=None):
    if location not in ('ic','restart'):
        raise ValueError('location must be ic or restart')
    path=run/location
    if not path.is_dir() or path.is_symlink():
        raise ValueError('missing or symlinked state directory')
    reader=G if canonical['code']=='sr' else P.PG
    names={name+'.dat' for name in reader.NAMES}|{'time.dat'}
    files=list(path.iterdir())
    if {p.name for p in files}!=names or any(not p.is_file() or p.is_symlink() for p in files):
        raise ValueError('state file set differs from a single restart')
    hashes=X.O.hashes(path)
    if location=='ic' and (not isinstance(cj.get('ic_md5'),dict) or hashes!=cj['ic_md5']):
        raise ValueError('IC hashes differ from the declared input snapshot')
    wanted=expected_hashes if expected_hashes is not None else (cj.get('ic_md5') if location=='ic' else None)
    if wanted is not None and hashes!=wanted:
        raise ValueError('state hashes differ from the checked snapshot')
    g,m=_model(canonical)
    size=g.nkx*g.nkz*g.nky*np.dtype('<c16').itemsize
    if any((path/(name+'.dat')).stat().st_size!=size for name in reader.NAMES):
        raise ValueError('each Fourier field must contain exactly one record')
    times=np.atleast_1d(np.loadtxt(path/'time.dat',skiprows=1))
    if times.shape!=(2,) or not np.isfinite(times).all():
        raise ValueError('restart must have finite tt and integrating-factor time')
    expected_t=0. if location=='ic' else canonical['t_end']
    if location=='ic':
        valid_time=np.all(times==0)
    else:
        valid_time=np.all(np.abs(times-expected_t)<=TOL_TIME_DT*canonical['dt'])
    if not valid_time:
        raise ValueError('tt or integrating-factor time differs from the canonical endpoint')
    lk,mk,bk,tt=reader.read_restart(str(path),g)
    u=np.asarray(m.state(lk,mk,bk))
    if not np.isfinite(u).all():
        raise ValueError('nonfinite Fourier coefficients')
    try:
        with np.errstate(over='raise',invalid='raise',divide='raise',under='ignore'):
            p=m.prim(u)
    except (S3.MapError,FloatingPointError,ValueError) as err:
        raise ValueError('stored-state recovery failed: '+str(err)[:180]) from err
    required=('w','rho','v','B')+(('D','W') if canonical['code']=='sr' else ())
    if not all(np.isfinite(p[k]).all() for k in required) or not np.all(p['rho']>0):
        raise ValueError('nonfinite recovered field or nonpositive density')
    if np.max(np.abs(p['w'][0]))>X.namelist(canonical)['numerics_parameters']['s_abort']:
        raise ValueError('stored density variable exceeds canonical s_abort')
    if canonical['code']=='sr' and (not np.all(p['D']>0) or not np.all(np.sum(p['v']**2,axis=0)<1)):
        raise ValueError('invalid SR density or non-subluminal velocity')
    detail=dict(code=canonical['code'],location=location,hashes=hashes,time=[float(t) for t in times],t_native=float(tt),
                t_parent=float(tt*(canonical['eps'] if canonical['code']=='sr' else 1)),
                expected_t=expected_t,record_bytes=size,finite=True,positive_density=True,recovery=True)
    return g,m,u,p,detail


def _parent_row(g,m,p,t,dt,M0):
    rho,v,B=p['rho'],p['v'],p['B']
    M=float(np.sum(rho))*g.dV
    momentum=[float(np.sum(p['w'][i]))*g.dV for i in range(1,4)]
    ek=float(np.sum(0.5*rho*np.sum(v*v,axis=0)))*g.dV
    em=float(np.sum(0.5*np.sum(B*B,axis=0)))*g.dV
    ei=float(np.sum(m.cs2va2*rho*(p['w'][0]-1)))*g.dV
    vk=[g.fft(a) for a in v]
    div=g.ifft(1j*(m.kxd*vk[0]+m.kyd*vk[1]+m.kzd*vk[2])*m.mfilt)
    db=g.ifft(1j*(m.kxd*p['u'][4]+m.kyd*p['u'][5]+m.kzd*p['u'][6])*m.bfilt)
    b2=np.sum(B*B,axis=0)
    kn=math.sqrt(max(m.kd2_max,S3.TINY))
    dr=math.sqrt(float(np.sum(db*db))/max(float(np.sum(b2)),S3.TINY))/kn
    dm=float(np.abs(db).max())/max(math.sqrt(float(b2.max())),S3.TINY)/kn
    return np.array([t,dt,M,(M-M0)/M0,*momentum,ek,em,ei,ek+em+ei,
                     rho.min(),rho.max(),0.,div.min(),0.,0.,0.,dr,dm],float)


def _native_row(canonical,g,m,p,t,M0):
    if canonical['code']=='sr':
        mo=m.monitors(p)
        return np.asarray(m.cons_row(t,canonical['dt'],mo,M0),float)
    return _parent_row(g,m,p,t,canonical['dt'],M0)


def _initial_mass(canonical,initial):
    if canonical['code']=='sr':
        return initial['initial_cons'][2]
    return initial['actual']['mass']


def _state_diagnostics(canonical,g,m,u,p,detail,M0):
    row=_native_row(canonical,g,m,p,detail['t_native'],M0)
    detail.update(native_cons=row,divb_rms=float(row[25 if canonical['code']=='sr' else 18]),
                  divb_max=float(row[26 if canonical['code']=='sr' else 19]),
                  rho_min=float(p['rho'].min()),rho_max=float(p['rho'].max()))
    if not np.isfinite(row).all():
        raise ValueError('nonfinite recovered-state diagnostics')
    return row


def _scaled_norm(a,ncell):
    peak=float(np.abs(a).max())
    if peak==0:
        return 0.,0.
    z=a/peak
    l2=peak*math.sqrt(float(np.sum(z*z))/ncell)
    linf=peak*float(np.sqrt(np.sum(z*z,axis=tuple(range(a.ndim-3)))).max()) if a.ndim>3 else peak
    if not math.isfinite(l2) or not math.isfinite(linf):
        raise ValueError('gradient norm exceeds floating-point range')
    return l2,linf


def _reported_diagnostics(canonical,g,m,u,p,q):
    gradients={}
    kd=(m.kxd,m.kyd,m.kzd)
    for key,values in q.items():
        components=values[None] if values.ndim==3 else values
        fk=[g.fft(a) for a in components]
        derivatives=np.array([[g.ifft(1j*k*a) for a in fk] for k in kd])
        l2,linf=_scaled_norm(derivatives,g.ntot)
        scale=CMP.NORMALIZATION[key]
        gradients[key]=dict(L2=l2/scale,Linf=linf/scale,
                            normalization=scale,interpretation='reported_only')
    mean={k:np.mean(v,axis=-2,keepdims=True) for k,v in q.items()}
    zdev={k:v-mean[k] for k,v in q.items()}
    report=dict(classification='reported_only',norms=CMP.field_norms(q),
                gradients=gradients,gradient_definition='full primitive FFT with code derivative wave numbers; Nyquist zero; no extra filter',
                z_nonuniform_norms=CMP.field_norms(zdev))
    if canonical['code']=='sr':
        rm=R.RegMap(g,canonical['sr_theta'],canonical['hyper'],**R.parse_cand('RJD'))
        nu=rm.viscosity(p)
        report['sensor']=dict(max_nu_ratio=float(nu.max()/(rm.C2*rm.Delta)),
                              fraction=float(np.count_nonzero(nu>0)/nu.size),
                              interpretation='reported_only; endpoint sensor is not an additional evaluated RK RHS')
    return report


def recover_fields(run,location='ic',expected_hashes=None,*,reference_manifest=None,reference_sha256=None):
    """Read raw IC/final state and return primitives in matched parent units.
    The caller uses check_run's pass_ and passes its hash snapshot before
    admitting these fields to a scientific comparison.
    """
    fixed=reference_mode(reference_manifest,reference_sha256)
    run=Path(run)
    try:
        if fixed:
            _reference_module().read_reference_manifest(reference_manifest,reference_sha256)
        cj,canonical=canonical_case(run)
        if fixed:
            wanted,initial,refdetail=_reference_module().load_reference(run,canonical,reference_manifest,reference_sha256)
            gi,mi,ui,pi,ic=_load_state(run,cj,canonical,'ic',expected_hashes if location=='ic' else cj.get('ic_md5'))
            if not same_state_bytes(ui,wanted):
                raise ValueError('actual IC differs from fixed canonical reference bytes')
            if initial.get('pass_') is not True:
                raise ValueError('frozen generation physical/CFL gates did not pass')
            if location=='ic':
                g,m,u,p,detail=gi,mi,ui,pi,ic
            else:
                g,m,u,p,detail=_load_state(run,cj,canonical,location,expected_hashes)
            detail.update(mode=REFERENCE_MODE,reference=reference_info(reference_sha256,refdetail),
                          initial_diagnostics_origin='frozen_generation_metadata')
        else:
            g,m,u,p,detail=_load_state(run,cj,canonical,location,expected_hashes)
        if canonical['code']=='sr':
            q=dict(lnrho=np.log(p['rho']),velocity=p['v']/canonical['eps'],
                   magnetic=p['B']/(canonical['eps']*math.sqrt(canonical['sr_h'])))
        else:
            q=dict(lnrho=np.log(p['rho']),velocity=p['v'].copy(),magnetic=p['B'].copy())
        if not fixed:
            initial=X.setup(canonical['code'],canonical['N'],canonical['eps'],canonical['refinement'])[3]
        _state_diagnostics(canonical,g,m,u,p,detail,_initial_mass(canonical,initial))
        detail['reported_only']=_reported_diagnostics(canonical,g,m,u,p,q)
        return q,V.jf(detail)
    except (OSError,ValueError,KeyError,TypeError,AssertionError,S3.MapError,FloatingPointError) as err:
        raise ValueError('cannot recover comparison fields: '+str(err)[:240]) from err


def iteration_checks(cons,ncell,rec_maxit):
    if ncell<=0 or ncell&(ncell-1) or type(rec_maxit) is not int or rec_maxit<1 or ncell*rec_maxit>=2**53:
        raise ValueError('iteration arithmetic is outside the canonical exact domain')
    mx,mean=cons[:,23],cons[:,24]
    bounded=np.isfinite(mx)&np.isfinite(mean)&(mx>=0)&(mx<=rec_maxit)&(mean>=0)&(mean<=mx)
    total=np.full(mean.shape,np.nan)
    total[bounded]=mean[bounded]*ncell
    integer_max=np.isfinite(mx)&(mx==np.floor(mx))
    good=bounded&integer_max&np.isfinite(total)&(total==np.floor(total))&(total>=mx)
    bad=np.flatnonzero(~good)
    return dict(pass_=bool(np.all(good)),ncell=ncell,rec_maxit=rec_maxit,rows=len(cons),
                failed_rows=bad+1,invalid_observations=[dict(row=int(i)+1,nit_max=mx[i],nit_mean=mean[i],total=total[i]) for i in bad],
                nit_max_range=[float(mx.min()),float(mx.max())],nit_mean_range=[float(mean.min()),float(mean.max())])


def compare_endpoint(observed,reference,code,label,initial_reference=None):
    if code=='sr':
        cols=np.array(SR_PHYSICAL_COLUMNS)-1
        initial=reference if initial_reference is None else initial_reference
        scale=max(abs(initial[2]),abs(initial[7]),1.)
        tol=TOL_REL*np.abs(reference[cols])+TOL_REL*scale
    else:
        cols=np.arange(20)
        scale=max(abs(reference[2]),abs(reference[7]),abs(reference[8]),1.)
        tol=TOL_REL*np.maximum(np.abs(reference[cols]),1.)
        tol[4:7]=TOL_REL*scale
    diff=observed[cols]-reference[cols]
    good=np.abs(diff)<=tol
    return dict(pass_=bool(np.all(good)),label=label,columns=cols+1,scale=scale,
                observed=observed[cols],reference=reference[cols],delta=diff,tolerance=tol,
                failed_columns=(cols[~good]+1))


def table_checks(run,canonical,initial_row,final_row,initial=None):
    notes,checks,tables=[],{},{}
    sr=canonical['code']=='sr'
    specs={'conservation.dat':27 if sr else 20,'cfl.dat':7 if sr else 17,'budget.dat':22 if sr else 30}
    if sr:
        specs['reg.dat']=6
    elif (run/'reg.dat').exists():
        notes.append('parent unexpectedly wrote reg.dat')
    dt,n=canonical['dt'],canonical['nstep']
    for name,cols in specs.items():
        try:
            a=np.atleast_2d(np.loadtxt(run/name))
            nr=n+(name=='conservation.dat')
            checks[name]=dict(rows=len(a),columns=a.shape[1],expected_rows=nr,expected_columns=cols,
                              md5=X.O.md5(run/name))
            if a.shape!=(nr,cols) or not np.isfinite(a).all():
                notes.append(name+': wrong shape or nonfinite values')
                continue
            if np.max(np.abs(a[:,0]-np.arange(nr)*dt))>TOL_TIME_DT*dt:
                notes.append(name+': time differs from all fixed steps')
            if not np.all(np.abs(a[:,1]-dt)<=TOL_REL*dt):
                notes.append(name+': dt changed')
            tables[name]=a
        except (OSError,ValueError,IndexError) as err:
            notes.append(name+': cannot read: '+str(err)[:180])
    cons,cfl,bgt=(tables.get(k) for k in ('conservation.dat','cfl.dat','budget.dat'))
    if cons is not None:
        for name,got,want in (('initial',cons[0],initial_row),('terminal',cons[-1],final_row)):
            result=compare_endpoint(got,want,canonical['code'],name,initial_reference=initial_row)
            checks[name+'_conservation']=result
            if not result['pass_']:
                notes.append(name+' conservation physical columns differ from recovered state')
        if sr:
            if not np.all(cons[:,17:21]>0) or not np.all(cons[:,21]>=1) or not np.all((cons[:,22]>=0)&(cons[:,22]<1)):
                notes.append('SR conservation density or subluminal-state bounds fail')
            num=X.namelist(canonical)['numerics_parameters']
            nit=iteration_checks(cons,math.prod(canonical['grid']),num['rec_maxit'])
            checks['iterations']=nit
            if not nit['pass_']:
                notes.append('SR recovery iteration bounds or exact mean granularity fail')
            div=cons[:,25:27]
        else:
            if not np.all(cons[:,11:13]>0):
                notes.append('parent conservation density is not positive')
            if not np.all(cons[:,[13,15,16,17]]==0):
                notes.append('parent shock viscosity or mass correction is not zero')
            div=cons[:,18:20]
        if not np.all((div>=0)&(div<=TOL_DIVB)):
            notes.append('conservation magnetic divergence exceeds the solenoidal condition')
    if cfl is not None:
        if sr:
            adv=math.pi/(2*canonical['N'])
            if not np.all(np.abs(cfl[:,2]-adv)<=TOL_REL*adv) or not np.all(cfl[:,1]<=cfl[:,2]):
                notes.append('SR causal x/y time-step bound differs or is exceeded')
        else:
            dl=2*math.pi/canonical['N']
            speeds=cfl[:,4:7]
            positive=np.all(speeds>0)
            adv=np.full(len(cfl),np.nan)
            if positive:
                with np.errstate(over='ignore',invalid='ignore',divide='ignore'):
                    adv=.5/(speeds[:,0]/dl+speeds[:,1]/dl)
            if not positive or not np.isfinite(adv).all() or not np.all(np.abs(cfl[:,2]-adv)<=TOL_REL*adv):
                notes.append('parent dt_adv is not reconstructed from x/y speeds only')
            if not np.all(cfl[:,3]==np.finfo(float).max) or not np.all((cfl[:,1]<=cfl[:,2])&(cfl[:,1]<=cfl[:,3])):
                notes.append('parent explicit viscosity is not inactive or dt exceeds its bounds')
            if not np.all(cfl[:,7:17]==0):
                notes.append('parent CFL shock/SVV/resistivity indicators are not zero')
            if initial is not None and not np.allclose(speeds[0],initial['speeds'],rtol=TOL_REL,atol=1e-14):
                notes.append('parent initial characteristic speeds differ from the regenerated IC')
    reg=tables.get('reg.dat')
    if reg is not None:
        g=G.Grid(*canonical['grid'])
        dtr=X.O.bounds(g)['dt_reg']
        if not np.all(np.abs(reg[:,2]-dtr)<=TOL_REL*dtr) or not np.all(reg[:,1]<=reg[:,2]):
            notes.append('SR regularization time-step bound differs or is exceeded')
        if not np.all(reg[:,3:6]==0):
            notes.append('an evaluated stage-1 regularization observation is nonzero (nu,frac,max|R_lnD|)')
    if bgt is not None and not sr:
        zero=list(range(10,15))+list(range(20,30))
        if not np.all(bgt[:,zero]==0):
            notes.append('parent shock/force/SVV/resistivity budget is not zero')
        checks['parent_budget_zero_columns']=[c+1 for c in zero]
        checks['parent_hyper_columns_not_required_zero']=[16,17,18]
    return dict(pass_=not notes,notes=notes,checks=checks)


def stats_check(text,canonical):
    notes=[]
    rows=[s for s in text.splitlines() if 'reg_stage_stats:' in s]
    values=None
    if canonical['code']=='parent':
        if rows:
            notes.append('parent unexpectedly wrote SR regularization summary')
    else:
        try:
            values=RS.parse_stage_stats(text)
            if values['reg_on'] is not True or values['calls']!=3*canonical['nstep'] \
                    or any(values[k]!=0 for k in ('active_calls','invalid_calls','max_nu_ratio')):
                notes.append('SR all-stage RJD was not inactive at every evaluated RHS')
        except ValueError as err:
            notes.append(str(err))
    return dict(pass_=not notes,notes=notes,values=values)


def check_run(run,*,reference_manifest=None,reference_sha256=None):
    fixed=reference_mode(reference_manifest,reference_sha256)
    run=Path(run)
    result=dict(case=run.name,code=None,N=None,eps=None,refinement=None,pass_=False,notes=[],
                input={},initial={},tables={},stats={},ic=dict(hashes={}),restart=dict(hashes={}))
    notes=result['notes']
    if fixed:
        result.update(schema=REFERENCE_SCHEMA,mode=REFERENCE_MODE)
        result['input']['reference']=reference_info(reference_sha256)
    try:
        if fixed:
            # Verify the external pin before reading case metadata or doing
            # scientific recovery. Only manifest I/O is needed for this step.
            _reference_module().read_reference_manifest(reference_manifest,reference_sha256)
        cj,canonical=canonical_case(run)
        result.update(code=canonical['code'],N=canonical['N'],eps=canonical['eps'],refinement=canonical['refinement'])
        inp=input_check(run,cj,canonical)
        if fixed:
            inp['reference']=reference_info(reference_sha256)
        result['input']=inp
        notes.extend(inp['notes'])
        status=(run/'exit_status').read_text().strip() if (run/'exit_status').is_file() else ''
        text=(run/'calliope.out.std').read_text(errors='replace')
        steps=RE_STEPS.findall(text)
        if status!='exit 0' or len(steps)!=1 or int(steps[0])!=canonical['nstep']:
            notes.append('normal completion of all canonical steps is not verified')
        if any(run.glob('chunk_*')):
            notes.append('chunked execution is outside the comparison protocol')
        stats=stats_check(text,canonical)
        result['stats']=stats
        notes.extend(stats['notes'])
        if inp['pass_']:
            if fixed:
                wanted,initial,refdetail=_reference_module().load_reference(run,canonical,reference_manifest,reference_sha256)
                inp['reference']=reference_info(reference_sha256,refdetail)
            else:
                g,m,wanted,initial=X.setup(canonical['code'],canonical['N'],canonical['eps'],canonical['refinement'])
            gi,mi,ui,pi,ic=_load_state(run,cj,canonical,'ic',cj.get('ic_md5'))
            initial_notes=[]
            if not same_state_bytes(ui,wanted):
                initial_notes.append('actual IC differs from fixed canonical reference bytes' if fixed
                                     else 'actual IC differs from regenerated canonical Fourier state')
            if not fixed and not U.same(cj.get('initial'),initial):
                initial_notes.append('initial metadata differs from independent regenerated state')
            if initial.get('pass_') is not True:
                initial_notes.append('frozen generation physical/CFL gates failed' if fixed
                                     else 'regenerated initial physical/CFL gates failed')
            result['initial']=dict(pass_=not initial_notes,notes=initial_notes,diagnostics=initial)
            if fixed:
                result['initial']['diagnostics_origin']='frozen_generation_metadata'
            notes.extend(initial_notes)
            M0=_initial_mass(canonical,initial)
            first=_state_diagnostics(canonical,gi,mi,ui,pi,ic,M0)
            result['ic']=ic
            gf,mf,uf,pf,end=_load_state(run,cj,canonical,'restart')
            last=_state_diagnostics(canonical,gf,mf,uf,pf,end,M0)
            result['restart']=end
            for label,state in (('initial',ic),('terminal',end)):
                if not (0<=state['divb_rms']<=TOL_DIVB and 0<=state['divb_max']<=TOL_DIVB):
                    notes.append(label+' recovered magnetic divergence exceeds the solenoidal condition')
            tables=table_checks(run,canonical,first,last,initial)
            result['tables']=tables
            notes.extend(tables['notes'])
        result['pass_']=not notes
    except (OSError,ValueError,KeyError,TypeError,AssertionError,S3.MapError,FloatingPointError) as err:
        notes.append('run cannot be checked: '+str(err)[:240])
    return V.jf(result)


def postcheck_output_path(run,out=None,*,reference_manifest=None,reference_sha256=None):
    fixed=reference_mode(reference_manifest,reference_sha256)
    run=Path(run)
    path=Path(out) if out is not None else run/(REFERENCE_POSTCHECK if fixed else LEGACY_POSTCHECK)
    if fixed:
        legacy=run/LEGACY_POSTCHECK
        if path.name==LEGACY_POSTCHECK or path.resolve()==legacy.resolve():
            raise ValueError('reference mode may not write a legacy postcheck name or alias')
        if path.exists() and legacy.exists() and path.samefile(legacy):
            raise ValueError('reference mode may not write a hardlink alias of the legacy postcheck')
    if path.exists() or path.is_symlink():
        raise FileExistsError('postcheck output must be a new file: '+str(path))
    return path


def write_postcheck(result,run,out=None,*,reference_manifest=None,reference_sha256=None):
    fixed=reference_mode(reference_manifest,reference_sha256)
    if fixed:
        if result.get('schema')!=REFERENCE_SCHEMA or result.get('mode')!=REFERENCE_MODE \
                or result.get('input',{}).get('reference',{}).get('manifest_sha256')!=reference_sha256:
            raise ValueError('reference writer requires a matching reference-labelled result')
        _reference_module().read_reference_manifest(reference_manifest,reference_sha256)
    elif result.get('schema') is not None or result.get('mode') is not None:
        raise ValueError('legacy writer cannot write a reference-labelled result')
    out=postcheck_output_path(run,out,reference_manifest=reference_manifest,reference_sha256=reference_sha256)
    payload=json.dumps(V.jf(result),ensure_ascii=False,indent=1)+'\n'
    out.parent.mkdir(parents=True,exist_ok=True)
    with out.open('x') as f:
        f.write(payload)
    return out


def main(argv=None):
    ap=argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('run',type=Path)
    ap.add_argument('--out',type=Path)
    ap.add_argument('--reference-manifest',type=Path)
    ap.add_argument('--reference-sha256')
    a=ap.parse_args(argv)
    reference_mode(a.reference_manifest,a.reference_sha256)
    postcheck_output_path(a.run,a.out,reference_manifest=a.reference_manifest,reference_sha256=a.reference_sha256)
    result=check_run(a.run,reference_manifest=a.reference_manifest,reference_sha256=a.reference_sha256)
    write_postcheck(result,a.run,a.out,reference_manifest=a.reference_manifest,reference_sha256=a.reference_sha256)
    print(a.run.name,result['pass_'],'; '.join(result['notes']))
    return 0 if result['pass_'] else 1


if __name__=='__main__':
    sys.exit(main())
