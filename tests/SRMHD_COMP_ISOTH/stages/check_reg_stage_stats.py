#!/usr/bin/env python3
"""Generate/analyze the isolated native compatibility check for RK-stage stats.

Run Python on TSUBAME, with one BLAS thread. No solver or job is started:
    python -I check_reg_stage_stats.py gen --candidate bin/NAME --candidate-md5 MD5
    python -I check_reg_stage_stats.py analyze [--runs DIR]
    python -I check_reg_stage_stats.py analyze --criteria physical-v2 [--runs DIR]

Four profiles by ref/missing/off/on variants use NP4, ten fixed small steps.
All existing numerical tables and terminal restart files must match the
reference bytewise. stdout and timings are excluded. The sole new output
is checked separately: only explicit ON may emit one exact statistics row.
This validates diagnostic compatibility, not OT accuracy or physical scope.
The default legacy-v1 criterion is unchanged. physical-v2 separates physical
columns from recovery iteration diagnostics, is labelled post-hoc, requires
the preserved legacy summary, and writes only a new, separately named file.
"""
import argparse
import hashlib
import json
import math
import os
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE))
import analyze_ot2d_parent_calib as U  # noqa: E402
import gen_ic as G                     # noqa: E402
import gen_ot2d as O                   # noqa: E402
import srmhd_case as C                 # noqa: E402
import srmhd_reg as R                  # noqa: E402
import srmhd_rhs3d as S3               # noqa: E402
import stop_v2 as V                    # noqa: E402

PROFILES = ('xy_quiet', 'xy_active', 'xyz_active', 'xy_regoff')
VARIANTS = ('ref', 'missing', 'off', 'on')
NPROC, NSTEPS = 4, 10
MPI_DIMS = (2, 2)
REF_EXE = 'bin/calliope_srmhd_v2e'
REF_MD5 = 'ec83c98c0dd532c7cd353c05aea0d23a'
DEFAULT_OUT = HERE.parent / 'runs/ot2d/reg_stats_check'
PROTECTED = tuple(HERE.parent / ('runs/ot2d/' + p) for p in ('calib', 'calib4', 'parent_calib4'))
REG_C2, CFL_REG, DT_FACTOR = 0.5, 2.0, 0.0005
MARKER = 'SRMHD_COMP_ISOTH reg_stage_stats:'
INTEGER = r'(?:0|[1-9][0-9]*)'
REAL = r'[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[EeDd][+-]?[0-9]+)?'
STATS_RE = re.compile(r'^\s*' + re.escape(MARKER) + r' reg_on=([TF]) calls=(' + INTEGER
                      + r') active_calls=(' + INTEGER + r') invalid_calls=(' + INTEGER
                      + r') max_nu_ratio=\s*(' + REAL + r')\s*$')
INT64_MAX = 2**63-1
RE_STEPS = re.compile(r'^\s*# of steps advanced\s+(\d+)\s*$', re.M)
TOL_REL, TOL_TIME_DT, TOL_GEOMETRY = 1e-12, 1e-9, 1e-12
CRITERIA = ('legacy-v1', 'physical-v2')
LEGACY_SUMMARY = 'summary_reg_stage_stats.json'
PHYSICAL_SUMMARY = 'summary_reg_stage_stats_physical_v2.json'
PHYSICAL_COLUMNS = tuple(range(1,24))+(26,27)
PHYSICAL_DEFINITION = dict(
    id='physical-v2', initial_comparison_columns=list(PHYSICAL_COLUMNS),
    rtol=TOL_REL, atol='1e-12*max(abs(reference_M0),abs(reference_E0),1)',
    iteration_columns=dict(nit_max=24,nit_mean=25), iteration_rows='all 11 conservation rows',
    rec_maxit='canonical numerics_parameters:rec_maxit',
    iteration_rules=['integer 0<=nit_max<=rec_maxit', '0<=nit_mean<=nit_max',
                     'nit_mean*ncell is an exact integer', 'nit_mean*ncell>=nit_max'],
    domain='canonical four profiles only; ncell is a power of two; maximum total iterations <2^53',
    unchanged='input, IC, time, finite values, physical state, completion, stage counts and all-column byte comparisons',
    evidence_kind='posthoc_reanalysis',
    limitation='iteration counts do not establish recovery residuals or success without the unchanged completion gates')


def require_criteria(criteria):
    if criteria not in CRITERIA:
        raise ValueError('unknown criteria: '+str(criteria))


def definition_hash():
    payload=json.dumps(PHYSICAL_DEFINITION,sort_keys=True,separators=(',',':')).encode('utf-8')
    return hashlib.sha256(payload).hexdigest()


def legacy_summary_record(root):
    """Read the preserved legacy result; never generate or rewrite it."""
    path=Path(root)/LEGACY_SUMMARY
    raw=path.read_bytes()
    data=json.loads(raw)
    if data.get('schema')!='reg-stage-stats-compatibility-v1' or type(data.get('pass_')) is not bool:
        raise ValueError('physical-v2 requires a preserved legacy-v1 summary with its verdict')
    return dict(filename=LEGACY_SUMMARY,md5=hashlib.md5(raw).hexdigest(),
                sha256=hashlib.sha256(raw).hexdigest(),schema=data['schema'],pass_=data['pass_'])


def physical_conservation_checks(a,reference,cj):
    """Column-specific initial comparison and exact count arithmetic.

    The canonical profile determines ncell and the canonical namelist supplies
    rec_maxit. Count checks apply to every row, without a fitted tolerance or
    an equality requirement against the other recovery implementation.
    """
    canonical=expected_case(cj['profile'],cj['variant'],cj['candidate']['path'],cj['candidate']['md5'])
    ncell=math.prod(canonical['grid'])
    rec_maxit=namelist(canonical)['numerics_parameters']['rec_maxit']
    if ncell<=0 or ncell&(ncell-1) or type(rec_maxit) is not int or rec_maxit<1 or ncell*rec_maxit>=2**53:
        raise ValueError('physical-v2 exact iteration arithmetic is outside the canonical domain')
    ref=np.asarray(reference)
    scale=max(abs(ref[2]),abs(ref[7]),1.)
    columns=np.asarray(PHYSICAL_COLUMNS)-1
    delta=a[0,columns]-ref[columns]
    limits=TOL_REL*np.abs(ref[columns])+TOL_REL*scale
    ok=np.abs(delta)<=limits
    notes=[]
    if not np.all(ok):
        notes.append('initial conservation differs from generated actual state')
    mx,mean=a[:,23],a[:,24]
    integer_max=mx==np.floor(mx)
    max_bounds=(mx>=0)&(mx<=rec_maxit)
    mean_bounds=(mean>=0)&(mean<=mx)
    bounded=max_bounds&mean_bounds
    # Reject out-of-range values before multiplication: a finite corrupted
    # mean can overflow when scaled by ncell. Uncomputed totals serialize null.
    total=np.full(mean.shape,np.nan)
    total[bounded]=mean[bounded]*ncell
    integer_total=np.zeros(mean.shape,dtype=bool)
    integer_total[bounded]=total[bounded]==np.floor(total[bounded])
    total_bounds=np.zeros(mean.shape,dtype=bool)
    total_bounds[bounded]=(total[bounded]>=mx[bounded])&(total[bounded]<2**53)
    count_ok=integer_max&max_bounds&mean_bounds&integer_total&total_bounds
    failed_rows=np.flatnonzero(~count_ok)+1
    if len(failed_rows):
        notes.append('recovery iteration diagnostics violate physical-v2 bounds at row(s): '
                     +','.join(str(i) for i in failed_rows))
    detail=dict(criteria='physical-v2',physical_columns=list(PHYSICAL_COLUMNS),rtol=TOL_REL,
                scale=scale,atol=TOL_REL*scale,
                observed=a[0,columns],reference=ref[columns],delta=delta,
                absolute_tolerance=limits,physical_pass=bool(np.all(ok)),
                iteration_diagnostics=dict(columns=[24,25],ncell=ncell,rec_maxit=rec_maxit,
                    observed_first=a[0,23:25],reference_first=ref[23:25],delta_first=a[0,23:25]-ref[23:25],
                    nit_max=mx,nit_mean=mean,total_iterations=total,
                    integer_max=integer_max,max_bounds=max_bounds,mean_bounds=mean_bounds,
                    integer_total=integer_total,total_bounds=total_bounds,
                    failed_rows=failed_rows,pass_=bool(np.all(count_ok))))
    return notes,detail


def parse_stage_stats(text):
    """Parse exactly one candidate row, preserving int64 counts as Python ints.
    Missing, duplicated, malformed, negative, overflowing or nonfinite values
    raise ValueError. Positive invalid_calls is parsed, then rejected by the
    normal-completion experiment's separate semantic gate.
    """
    rows = [line for line in text.splitlines() if 'reg_stage_stats:' in line]
    if len(rows) != 1:
        raise ValueError('expected exactly one reg_stage_stats row, found %d' % len(rows))
    match = STATS_RE.fullmatch(rows[0])
    if match is None:
        raise ValueError('malformed reg_stage_stats row')
    mode, nc, na, ni, ratio = match.groups()
    calls, active, invalid = int(nc), int(na), int(ni)
    if any(n > INT64_MAX for n in (calls, active, invalid)):
        raise ValueError('stage-stat count exceeds int64')
    if active > calls or invalid > calls:
        raise ValueError('stage-stat subset count exceeds calls')
    value = float(ratio.replace('D', 'E').replace('d', 'e'))
    if not math.isfinite(value) or value < 0:
        raise ValueError('maximum viscosity ratio must be finite and nonnegative')
    return dict(reg_on=mode == 'T', calls=calls, active_calls=active,
                invalid_calls=invalid, max_nu_ratio=value)


def binary_digest(relative):
    p = ROOT / relative
    return O.md5(p) if p.is_file() else None


def candidate_spec(candidate, digest, verify=True, root=None):
    root = ROOT if root is None else Path(root)
    if not isinstance(candidate, str) or not re.fullmatch(r'bin/[A-Za-z0-9_][A-Za-z0-9_.-]*', candidate):
        raise ValueError('candidate must be one relative bin/NAME path without traversal')
    p = Path(candidate)
    if p.is_absolute() or '..' in p.parts or candidate == REF_EXE:
        raise ValueError('candidate must differ from the reference path')
    if any((root / Path(*p.parts[:i])).is_symlink() for i in range(1, len(p.parts)+1)):
        raise ValueError('candidate path may not contain a symlink')
    if (root / candidate).resolve() == (root / REF_EXE).resolve():
        raise ValueError('candidate and reference resolve to the same path')
    if not isinstance(digest, str) or re.fullmatch(r'[0-9a-f]{32}', digest) is None:
        raise ValueError('candidate MD5 must be 32 lowercase hexadecimal characters')
    if verify and binary_digest(candidate) != digest:
        raise ValueError('candidate executable MD5 does not match')
    return dict(path=candidate, md5=digest)


def profile_spec(profile):
    if profile not in PROFILES:
        raise ValueError('unknown profile')
    xyz = profile == 'xyz_active'
    grid = [16, 16, 16] if xyz else [128, 128, 2]
    theta = 0.01 if xyz else O.parameters(0.05)['theta']
    g = G.Grid(*grid)
    ch = 0.05*O.K.hyper_coeff(g)
    b = O.bounds(g)
    dt = DT_FACTOR*min(b['dt_adv'], b['dt_reg'])
    return dict(profile=profile, grid=grid, theta=theta, h=1+4*theta,
                c_h=ch, hyper=S3.hyper(ch), k_c=O.K.kmax_of(g),
                dt=dt, dt_adv=b['dt_adv'], dt_reg=b['dt_reg'], nstep=NSTEPS,
                t_end=NSTEPS*dt, reg_on=profile != 'xy_regoff',
                initial_branch='active' if profile.endswith('active') else 'quiet',
                mpi=dict(dim_decomp=2, dim1=2, iproc=2, jproc=2),
                layout=O.layout_guard(*grid, nproc=NPROC, dims=MPI_DIMS))


def setup(profile):
    spec = profile_spec(profile)
    if profile != 'xyz_active':
        branch = 'active' if profile == 'xy_active' else 'quiet'
        g, m, u, _, _ = O.setup(128, 0.05, branch)
    else:
        g = G.Grid(*spec['grid'])
        center = np.array(g.nl)/2-0.5
        ix, iz, iy = np.meshgrid(np.arange(g.nlx), np.arange(g.nlz), np.arange(g.nly), indexing='ij')
        sphere = (ix-center[0])**2+(iy-center[1])**2+(iz-center[2])**2 <= 3.0**2
        rho = np.exp(1.2*sphere)
        v = tuple(0.05*np.sin(a) for a in (g.Y, g.Z, g.X))
        B = (0.1*np.sin(g.Z), 0.1*np.sin(g.X), 1+0.1*np.sin(g.Y))
        m = R.RegMap(g, spec['theta'], spec['hyper'], **R.parse_cand('RJD'))
        u = m.state(*G.state_from_prim(g, spec['theta'], rho, v, B))
    return g, m, np.asarray(u), inspect_state(profile, g, m, u)


def inspect_state(profile, g, m, u):
    spec, notes = profile_spec(profile), []
    finite = bool(np.isfinite(u).all())
    if not finite:
        return dict(pass_=False, fails=['nonfinite initial Fourier state'], finite=False)
    try:
        p = m.prim(u)
    except (S3.MapError, ValueError) as err:
        return dict(pass_=False, fails=['initial recovery failed: ' + str(err)[:160]], finite=True)
    finite = bool(all(np.isfinite(p[k]).all() for k in ('rho', 'D', 'v', 'B', 'W', 'w')))
    if not finite or not (p['rho'].min() > 0 and p['D'].min() > 0 and np.max(p['W']) >= 1):
        notes.append('initial primitives are nonfinite or nonpositive')
    mo = m.monitors(p)
    if not (mo['divb_rms'] <= TOL_GEOMETRY and mo['divb_max'] <= TOL_GEOMETRY):
        notes.append('initial magnetic divergence exceeds tolerance')
    geometry = dict(divb_rms=float(mo['divb_rms']), divb_max=float(mo['divb_max']))
    if g.nlz == 2:
        geometry.update(inactive_coeff_absmax=float(np.abs(np.asarray(u)[:, :, 1, :]).max()),
                        inactive_real_absmax=float(np.abs(p['w'][:, :, 1, :]-p['w'][:, :, 0, :]).max()),
                        vz_absmax=float(np.abs(p['v'][2]).max()), Bz_absmax=float(np.abs(p['B'][2]).max()))
        if any(v > TOL_GEOMETRY for v in geometry.values()):
            notes.append('initial XY state violates inactive-direction geometry')
    nu = m.viscosity(p)
    ratio = float(nu.max()/(REG_C2*m.Delta))
    if not 0 <= ratio <= 1:
        notes.append('initial viscosity ratio is outside [0,1]')
    if (ratio > 0) != (spec['initial_branch'] == 'active'):
        notes.append('initial sensor does not match prescribed profile')
    if not (0 < spec['dt'] <= min(spec['dt_adv'], spec['dt_reg'])):
        notes.append('initial fixed dt exceeds an advective or regularization bound')
    row = m.cons_row(0., spec['dt'], mo, mo['M'])
    return dict(pass_=not notes, fails=notes, finite=finite, recovery=True,
                rho_min=float(p['rho'].min()), D_min=float(p['D'].min()), W_max=float(p['W'].max()),
                v_max=float(np.sqrt(np.sum(p['v']**2, axis=0)).max()), geometry=geometry,
                initial_nu_ratio=ratio, initial_frac=float(np.count_nonzero(nu > 0)/nu.size),
                dt=spec['dt'], dt_adv=spec['dt_adv'], dt_reg=spec['dt_reg'],
                initial_cons=[float(v) for v in row], mpi_layout=spec['layout']['pass_'])


def expected_case(profile, variant, candidate, candidate_md5):
    if variant not in VARIANTS:
        raise ValueError('unknown binary/flag variant')
    cand = candidate_spec(candidate, candidate_md5, verify=False)
    spec = profile_spec(profile)
    return dict(test='reg_stage_stats_compatibility', performance_only=False, diagnostic_only=True,
                case=profile+'_'+variant, variant=variant, nproc=NPROC,
                candidate=cand, reference=dict(path=REF_EXE, md5=REF_MD5),
                exe=REF_EXE if variant == 'ref' else candidate,
                exe_md5=REF_MD5 if variant == 'ref' else candidate_md5,
                flag=None if variant in ('ref', 'missing') else variant == 'on', **spec)


def namelist(cj):
    g = cj['grid']
    params = dict(mpi=dict(dim_decomp=2, dim1=2), box=dict(nlx=g[0], nly=g[1], nlz=g[2], pruned=False),
                  time=dict(dt=cj['dt'], nstep=NSTEPS), phys=dict(dict(theta=cj['theta']), **cj['hyper']),
                  sr_diag=dict(write_intvl_cons=0., budget=True),
                  diag=dict(write_intvl=0., write_intvl_2D=0., write_intvl_3D=0.), ic=('restart', {}))
    nml = C.make_nml(**params)
    nml['reg_parameters'] = dict(reg_on=cj['reg_on'], reg_C2=REG_C2, cfl_reg=CFL_REG)
    if cj['flag'] is not None:
        nml['reg_parameters']['reg_stage_stats'] = cj['flag']
    return nml


def generate(out, candidate, candidate_md5):
    candidate_spec(candidate, candidate_md5)
    if binary_digest(REF_EXE) != REF_MD5:
        raise ValueError('reference binary MD5 changed')
    out = Path(out).resolve()
    for protected in PROTECTED:
        p = protected.resolve()
        if out == p or p in out.parents:
            raise ValueError('existing calibration paths and descendants are reserved')
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise ValueError('output directory is not empty')
    out.mkdir(parents=True, exist_ok=True)
    paths, gates = [], []
    for profile in PROFILES:
        g, m, u, state = setup(profile)
        if state['pass_'] is not True:
            raise ValueError('static state gates failed: ' + '; '.join(state['fails']))
        for variant in VARIANTS:
            cj = expected_case(profile, variant, candidate, candidate_md5)
            run = out / cj['case']
            nml = namelist(cj)
            C.write_case(str(run), nproc=NPROC, header='native stage-stat compatibility '+cj['case'],
                         mpi=nml['mpi_settings'], box=nml['box_parameters'], time=nml['time_parameters'],
                         phys=nml['physical_parameters'], sr_diag=nml['srmhd_diagnostics'],
                         diag=nml['diagnostics_parameters'], ic=('restart', {}))
            p = run / 'calliope.in'
            p.write_text(p.read_text()+C.render({'reg_parameters':nml['reg_parameters']}))
            G.write_restart(str(run/'ic'), g, u[0], tuple(u[1:4]), tuple(u[4:7]))
            lk, sk, bk, tt = G.read_restart(str(run/'ic'), g)
            readback = np.asarray(m.state(lk, sk, bk))
            times = np.atleast_1d(np.loadtxt(run/'ic/time.dat', skiprows=1))
            exact = bool(tt == 0 and times.shape == (2,) and np.array_equal(times,[0.,0.])
                         and u.shape == readback.shape and u.dtype == readback.dtype and u.tobytes() == readback.tobytes())
            initial = inspect_state(profile,g,m,readback)
            fails = list(initial['fails'])
            if not exact:
                fails.append('IC byte roundtrip failed')
            cj.update(initial=initial, ic_md5=O.hashes(run/'ic'), calliope_in_md5=O.md5(p),
                      gates=dict(pass_=not fails, fails=fails, readback_equal=exact))
            (run/'exe').write_text(cj['exe']+'\n')
            (run/'case.json').write_text(json.dumps(cj,indent=1)+'\n')
            gates.append(dict(case=cj['case'], pass_=not fails, fails=fails))
            paths.append(run)
        del g,m,u,state
    report = dict(schema='reg-stage-stats-inputs-v1', candidate=dict(path=candidate,md5=candidate_md5),
                  reference=dict(path=REF_EXE,md5=REF_MD5), case_count=len(paths), cases=gates,
                  pass_=all(c['pass_'] for c in gates))
    (out/'gates_reg_stage_stats.json').write_text(json.dumps(report,indent=1)+'\n')
    if report['pass_']:
        (out/'cases_reg_stage_stats.txt').write_text(''.join(os.path.relpath(p,ROOT)+'\n' for p in paths))
    return report, paths


def stats_check(text, cj):
    rows = [line for line in text.splitlines() if 'reg_stage_stats:' in line]
    notes, values = [], None
    if cj['flag'] is not True:
        if rows:
            notes.append('disabled/omitted diagnostic unexpectedly emitted a summary')
    else:
        try:
            values = parse_stage_stats(text)
            if values['reg_on'] != cj['reg_on']:
                notes.append('summary reg_on differs from input')
            if cj['reg_on']:
                if values['calls'] != 3*NSTEPS or values['invalid_calls'] != 0:
                    notes.append('summary must contain 30 calls and no invalid calls')
                active = cj['initial_branch'] == 'active'
                if values['active_calls'] != (3*NSTEPS if active else 0):
                    notes.append('summary active-call count differs from prescribed profile')
                ratio = values['max_nu_ratio']
                if not ((0 < ratio <= 1) if active else ratio == 0):
                    notes.append('summary maximum ratio differs from prescribed profile')
            elif any(values[k] != 0 for k in ('calls','active_calls','invalid_calls','max_nu_ratio')):
                notes.append('reg_on=F summary must have all-zero values')
        except ValueError as err:
            notes.append(str(err))
    return dict(pass_=not notes, notes=notes, values=values)


def input_check(run,cj):
    notes, rec = [], {}
    try:
        cand = cj['candidate']
        expected = expected_case(cj['profile'],cj['variant'],cand['path'],cand['md5'])
        for key,value in expected.items():
            if key not in cj or not U.same(cj[key],value):
                notes.append('canonical metadata differs: '+key)
        if run.name != expected['case'] or run.is_symlink():
            notes.append('case directory differs from canonical specification')
        candidate_spec(cand['path'],cand['md5'])
        if binary_digest(REF_EXE) != REF_MD5 or binary_digest(cj['exe']) != cj['exe_md5']:
            notes.append('actual reference/candidate binary MD5 differs')
        if cj.get('gates',{}).get('pass_') is not True or cj.get('gates',{}).get('fails') != [] \
                or cj.get('gates',{}).get('readback_equal') is not True:
            notes.append('recorded generation gate did not pass')
        original = U.parse_namelist((run/'calliope.in').read_text())
        want = U.parse_namelist(C.render(namelist(expected)))
        executed = U.parse_namelist((run/'calliope_run.in').read_text())
        notes.extend(U.input_changes(original,want,set()))
        notes.extend('executed '+n for n in U.input_changes(executed,want,{('terminate','max_wall_time')}))
        wall = executed.get('terminate',{}).get('max_wall_time')
        if isinstance(wall,bool) or not isinstance(wall,(int,float)) or not math.isfinite(wall) or wall <= 0:
            notes.append('executed wall limit is not finite and positive')
        if (run/'nproc').read_text().strip() != str(NPROC) or (run/'exe').read_text().strip() != cj['exe']:
            notes.append('ranks or executable differ')
        hashes = O.hashes(run/'ic')
        if set(hashes) != {n+'.dat' for n in G.NAMES}|{'time.dat'} or hashes != cj.get('ic_md5'):
            notes.append('IC file set or hashes changed')
        if O.md5(run/'calliope.in') != cj.get('calliope_in_md5'):
            notes.append('input hash changed')
        g,m,u,initial = setup(cj['profile'])
        size=g.nkx*g.nkz*g.nky*np.dtype('<c16').itemsize
        if any((run/'ic'/(n+'.dat')).stat().st_size!=size for n in G.NAMES):
            notes.append('IC Fourier files do not each contain exactly one record')
        lk,sk,bk,tt = G.read_restart(str(run/'ic'),g)
        reread = np.asarray(m.state(lk,sk,bk))
        times = np.atleast_1d(np.loadtxt(run/'ic/time.dat',skiprows=1))
        if tt != 0 or times.shape != (2,) or not np.array_equal(times,[0.,0.]) \
                or reread.shape != u.shape or reread.dtype != u.dtype or reread.tobytes() != u.tobytes():
            notes.append('actual IC differs from canonical Fourier state/time')
        if not U.same(cj.get('initial'),initial):
            notes.append('initial diagnostics differ from independent reconstruction')
        rec.update(ic_md5=hashes,binary_md5=binary_digest(cj['exe']),initial=initial)
    except (OSError,ValueError,TypeError,KeyError,AssertionError,S3.MapError) as err:
        notes.append('input cannot be verified: '+str(err)[:180])
    return dict(pass_=not notes,notes=notes,**rec)


def table_checks(run,cj,initial,stats=None,*,criteria='legacy-v1'):
    require_criteria(criteria)
    notes,checks = [],{}
    if any(run.glob('chunk_*')):
        notes.append('chunked run is outside the normal-completion check')
    specs = {'conservation.dat':27,'cfl.dat':7,'budget.dat':22 if cj['reg_on'] else 20}
    if cj['reg_on']:
        specs['reg.dat'] = 6
    elif (run/'reg.dat').exists():
        notes.append('reg.dat exists with reg_on=F')
    for name,cols in specs.items():
        physical_detail=None
        try:
            a = np.atleast_2d(np.loadtxt(run/name))
            nr = NSTEPS+(name=='conservation.dat')
            if a.shape != (nr,cols) or not np.isfinite(a).all():
                notes.append(name+': wrong shape or nonfinite data')
                continue
            if np.max(np.abs(a[:,0]-np.arange(nr)*cj['dt'])) > TOL_TIME_DT*cj['dt']:
                notes.append(name+': wrong time sequence')
            if not np.all(np.abs(a[:,1]-cj['dt'])<=TOL_REL*cj['dt']):
                notes.append(name+': dt is not fixed')
            if name=='cfl.dat':
                if not np.all(np.abs(a[:,2]-cj['dt_adv'])<=TOL_REL*cj['dt_adv']) or not np.all(a[:,1]<=a[:,2]):
                    notes.append('CFL bound differs from active-axis causal bound')
            if name=='reg.dat':
                if not np.all(np.abs(a[:,2]-cj['dt_reg'])<=TOL_REL*cj['dt_reg']) or not np.all(a[:,1]<=a[:,2]):
                    notes.append('regularization bound differs')
                if not np.all((a[:,3]>=0)&(a[:,3]<=1)&(a[:,4]>=0)&(a[:,4]<=1)&(a[:,5]>=0)):
                    notes.append('regularization observations are outside their ranges')
                if cj['initial_branch']=='quiet' and not np.all(a[:,3:6]==0):
                    notes.append('quiet profile has nonzero stage-1 regularization observations')
                if cj['initial_branch']=='active' and not np.all((a[:,3]>0)&(a[:,4]>0)):
                    notes.append('active profile lacks a positive stage-1 observation')
                if stats is not None and np.max(a[:,3])>stats['max_nu_ratio']+TOL_REL:
                    notes.append('all-stage maximum is smaller than a stage-1 observation')
            if name=='conservation.dat':
                want = np.asarray(initial['initial_cons'])
                scale = max(abs(want[2]),abs(want[7]),1.)
                if criteria=='legacy-v1':
                    if not np.allclose(a[0],want,rtol=TOL_REL,atol=TOL_REL*scale):
                        notes.append('initial conservation differs from generated actual state')
                else:
                    physical_notes,physical_detail=physical_conservation_checks(a,want,cj)
                    notes.extend(physical_notes)
                if not (np.all(a[:,17:21]>0) and np.all(a[:,21]>=1) and np.all(a[:,22]<1)):
                    notes.append('conservation density or subluminal-state condition failed')
            checks[name] = dict(rows=nr,columns=cols,md5=O.md5(run/name))
            if physical_detail is not None:
                checks[name]['physical_v2']=physical_detail
        except (OSError,ValueError,IndexError) as err:
            notes.append(name+': cannot read: '+str(err)[:150])
    try:
        hashes = O.hashes(run/'restart')
        if set(hashes) != {n+'.dat' for n in G.NAMES}|{'time.dat'}:
            notes.append('terminal restart file set differs')
        g = G.Grid(*cj['grid'])
        size=g.nkx*g.nkz*g.nky*np.dtype('<c16').itemsize
        if any((run/'restart'/(n+'.dat')).stat().st_size!=size for n in G.NAMES):
            notes.append('terminal Fourier files do not each contain exactly one record')
        lk,sk,bk,tt = G.read_restart(str(run/'restart'),g)
        if not np.isfinite(np.asarray([lk]+list(sk)+list(bk))).all():
            notes.append('terminal restart contains nonfinite state')
        times = np.atleast_1d(np.loadtxt(run/'restart/time.dat',skiprows=1))
        if times.shape != (2,) or not np.all(np.abs(times-cj['t_end'])<=TOL_TIME_DT*cj['dt']):
            notes.append('terminal restart time does not equal ten completed steps')
        checks['restart'] = dict(hashes=hashes,t=tt)
    except (OSError,ValueError,KeyError,IndexError) as err:
        notes.append('terminal restart cannot be verified: '+str(err)[:150])
    return dict(pass_=not notes,notes=notes,checks=checks)


def check_run(run,*,criteria='legacy-v1'):
    require_criteria(criteria)
    run = Path(run)
    try:
        cj = json.loads((run/'case.json').read_text())
        inp = input_check(run,cj)
        notes = list(inp['notes'])
        status = (run/'exit_status').read_text().strip() if (run/'exit_status').is_file() else ''
        text = (run/'calliope.out.std').read_text(errors='replace')
        counts = RE_STEPS.findall(text)
        if status != 'exit 0' or len(counts)!=1 or int(counts[0])!=NSTEPS:
            notes.append('normal ten-step completion is not verified')
        stats = stats_check(text,cj)
        notes.extend(stats['notes'])
        tables = table_checks(run,cj,inp['initial'],stats['values'],criteria=criteria) if inp['pass_'] else dict(pass_=False,notes=['input gate failed'])
        notes.extend(tables['notes'])
        return dict(case=run.name,profile=cj['profile'],variant=cj['variant'],candidate=cj['candidate'],
                    pass_=not notes,notes=notes,input=inp,stats=stats,tables=tables)
    except (OSError,ValueError,TypeError,KeyError) as err:
        return dict(case=run.name,pass_=False,notes=['run cannot be checked: '+str(err)[:180]])


def compare_profile(records):
    notes = []
    if len(records)!=len(VARIANTS) or [r.get('variant') for r in records]!=list(VARIANTS):
        return dict(pass_=False,notes=['profile variants are missing or out of order'])
    if any(r.get('pass_') is not True for r in records):
        notes.append('a profile variant failed its gates')
    first = records[0]
    for other in records[1:]:
        if first.get('input',{}).get('ic_md5')!=other.get('input',{}).get('ic_md5'):
            notes.append('profile IC bytes differ: '+other['case'])
        a,b = first.get('tables',{}).get('checks',{}),other.get('tables',{}).get('checks',{})
        if set(a)!=set(b):
            notes.append('profile numerical output file sets differ: '+other['case'])
            continue
        for key in a:
            field = 'hashes' if key=='restart' else 'md5'
            if a[key].get(field)!=b[key].get(field):
                notes.append('profile numerical bytes differ: %s %s'%(other['case'],key))
    return dict(profile=first.get('profile'),pass_=not notes,notes=notes,cases=[r['case'] for r in records])


def analyze(root,*,criteria='legacy-v1'):
    require_criteria(criteria)
    root = Path(root)
    old=legacy_summary_record(root) if criteria=='physical-v2' else None
    names = [p+'_'+v for p in PROFILES for v in VARIANTS]
    notes=[]
    actual = sorted(p.name for p in root.iterdir() if p.is_dir()) if root.is_dir() else []
    if actual!=sorted(names):
        notes.append('case matrix is missing cases or has extra directories')
    try:
        lines=(root/'cases_reg_stage_stats.txt').read_text().splitlines()
        if [(ROOT/p).resolve() for p in lines]!=[(root/n).resolve() for n in names] or any(not p.strip() for p in lines):
            notes.append('full case path list differs from the prescribed profile/variant order')
    except OSError:
        notes.append('case list is missing')
    cases=[check_run(root/n,criteria=criteria) for n in names]
    candidates=[c.get('candidate') for c in cases]
    if any(c!=candidates[0] for c in candidates):
        notes.append('candidate identity differs within the matrix')
    groups=[compare_profile(cases[i:i+4]) for i in range(0,len(cases),4)]
    result=dict(schema='reg-stage-stats-compatibility-v1',normal_complete_only=True,
                pass_=not notes and all(g['pass_'] for g in groups),notes=notes,cases=cases,profiles=groups,
                interpretation='normal, unchunked ten-step diagnostic compatibility; not evidence for the 2b physical solution')
    if criteria=='physical-v2':
        result.update(schema='reg-stage-stats-compatibility-physical-v2',
                      criteria=dict(id=criteria,definition=PHYSICAL_DEFINITION,sha256=definition_hash()),
                      evidence_kind='posthoc_reanalysis',posthoc_reanalysis=True,legacy_summary=old,
                      interpretation='post-hoc application to the same normal-completion data; '
                                     'the preserved legacy verdict is unchanged; not an independent prospective validation')
    return result


def summary_output_path(root,out=None,*,criteria='legacy-v1'):
    require_criteria(criteria)
    root=Path(root)
    path=Path(out) if out is not None else root/(LEGACY_SUMMARY if criteria=='legacy-v1' else PHYSICAL_SUMMARY)
    if criteria=='physical-v2':
        legacy=root/LEGACY_SUMMARY
        if path.name==LEGACY_SUMMARY or path.resolve()==legacy.resolve():
            raise ValueError('physical-v2 may not write a legacy summary name or alias')
        if path.exists() and legacy.exists() and path.samefile(legacy):
            raise ValueError('physical-v2 may not write a hardlink alias of the legacy summary')
        if path.exists() or path.is_symlink():
            raise FileExistsError('physical-v2 output must be a new file: '+str(path))
    return path


def write_summary(result,root,out=None,*,criteria='legacy-v1'):
    require_criteria(criteria)
    if criteria=='legacy-v1' and result.get('schema')!='reg-stage-stats-compatibility-v1':
        raise ValueError('legacy-v1 writer requires a legacy-v1 result')
    path=summary_output_path(root,out,criteria=criteria)
    if criteria=='physical-v2':
        if result.get('schema')!='reg-stage-stats-compatibility-physical-v2' \
                or result.get('criteria',{}).get('id')!=criteria \
                or result.get('posthoc_reanalysis') is not True:
            raise ValueError('physical-v2 writer requires a labelled post-hoc physical-v2 result')
        if result.get('legacy_summary')!=legacy_summary_record(root):
            raise ValueError('preserved legacy summary changed since the analysis')
    payload=json.dumps(V.jf(result),ensure_ascii=False,indent=1)+'\n'
    path.parent.mkdir(parents=True,exist_ok=True)
    if criteria=='legacy-v1':
        path.write_text(payload)
    else:
        # Exclusive creation also closes the race between path validation and
        # writing. A newly introduced symlink/hardlink is never followed.
        with path.open('x') as handle:
            handle.write(payload)
        if result['legacy_summary']!=legacy_summary_record(root):
            raise ValueError('preserved legacy summary changed while the v2 result was written')
    return path


def main(argv=None):
    ap=argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub=ap.add_subparsers(dest='cmd',required=True)
    gp=sub.add_parser('gen')
    gp.add_argument('--out',type=Path,default=DEFAULT_OUT)
    gp.add_argument('--candidate',required=True)
    gp.add_argument('--candidate-md5',required=True)
    aa=sub.add_parser('analyze')
    aa.add_argument('--runs',type=Path,default=DEFAULT_OUT)
    aa.add_argument('--out',type=Path)
    aa.add_argument('--criteria',choices=CRITERIA,default='legacy-v1')
    a=ap.parse_args(argv)
    if a.cmd=='gen':
        report,paths=generate(a.out,a.candidate,a.candidate_md5)
        print('%d native compatibility inputs; gates %s'%(len(paths),report['pass_']))
        return 0 if report['pass_'] else 1
    summary_output_path(a.runs,a.out,criteria=a.criteria)
    result=analyze(a.runs,criteria=a.criteria)
    write_summary(result,a.runs,a.out,criteria=a.criteria)
    for row in result['profiles']:
        print(row.get('profile'),row['pass_'],'; '.join(row['notes']))
    return 0 if result['pass_'] else 1


if __name__=='__main__':
    sys.exit(main())
