#!/usr/bin/env python3
"""Canonical inputs for the sixteen matched early OT2D comparisons.

Run tests/generation on TSUBAME, not locally. This module never starts a
solver or submits a job. Default production grids are exactly (128,256):
    python -I gen_ot2d_2b.py [--out DIR]
Explicit small-grid fixtures may use --test-grids 16,32. Their manifests
are labelled test_only and bind their actual grid set into the protocol.

API argument order is (code,N,eps,refinement), with code sr/parent and
refinement coarse/half. setup returns (g,m,u,initial). initial contains
the recovered physical diagnostics, actual dt and dt_adv, positive_density,
initial_cfl, finite, recovery, fails/pass_. SR also has dt_reg, dt_over_reg
and initial_cons (27 values at the actual dt). Parent has actual (including
integrals) and speeds in x,y,z order; only x,y enter its CFL. No calibration
time step or calibration phase is copied into the new metadata.

namelist(cj) returns full groups accepted by the existing C/PC renderers.
expected_case contains canonical scalar/input specification, not IC hashes
or measured primitives. generate adds those, the protocol hash and static
gates, and returns (report,paths). case_names follows N descending, eps
ascending, sr/parent, coarse/half. All old run paths and nonempty outputs
are protected. Binary hashes and executable attributes are checked before
creating output. Static success is neither scientific acceptance nor job
authorization; epsilon ratios and sensitivities remain reported_only.
"""
import argparse
import copy
import hashlib
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE))
import gen_ot2d as O                # noqa: E402
import gen_ot2d_parent_calib as Q    # noqa: E402
import srmhd_rhs3d as S3            # noqa: E402

G, PG, C, PC, P, K = O.G, Q.G, O.C, Q.C, Q.P, O.K
md5, hashes = O.md5, O.hashes
SCHEMA = 'ot2d-2b-inputs-v1'
GRIDS, EPS = (128, 256), (0.05, 0.1)
CODES, REFINEMENTS = ('sr', 'parent'), ('coarse', 'half')
FACTORS = dict(coarse=1, half=2)
NPROC, MPI_DIMS = 4, (2, 2)
T_PARENT_END, REG_C2, CFL_REG = 0.25, 0.5, 2.0
SR_EXE = 'bin/calliope_srmhd_v2e_stats_a5a095f'
SR_EXE_MD5 = 'dd5db79236d635ae39363a69367cd8e0'
PARENT_EXE = 'bin/calliope_isoth_tsubame'
PARENT_EXE_MD5 = '7211774cbc643347c031334c6ced5862'
DEFAULT_OUT = HERE.parent / 'runs/ot2d/early2b'
PROTECTED = tuple(HERE.parent / ('runs/ot2d/'+name)
                  for name in ('calib', 'calib4', 'parent_calib4', 'reg_stats_check'))
_PROTOCOL_BASE = dict(
    id='ot2d-2b-reported-only-v1', production_grids=list(GRIDS), eps=list(EPS),
    codes=list(CODES), refinements=list(REFINEMENTS), t_parent_end=T_PARENT_END,
    ordering='N descending; epsilon ascending; sr,parent; coarse,half',
    steps='m=ceil(N/(pi*eps)); nstep=m*factor; factor=1,2',
    time='dt_sr=.25/(eps*m*factor); dt_parent=.25/(m*factor); fixed dt; no chunks',
    mapping='theta=eps^2/(1-4eps^2); h=1/(1-4eps^2); v=eps*u; B=eps*sqrt(h)*Bp',
    initial='rho=1; u=(-sin(y),sin(x),0); Bp=sqrt(.6)*(-sin(y),sin(2*x),0)',
    geometry=dict(box_sides='2*pi', grid='N,N,2', nproc=NPROC, dims=list(MPI_DIMS)),
    fields=['lnrho', 'velocity', 'magnetic'],
    comparison='SR log(recovered rho), v/eps, B/(eps*sqrt(h)); parent log(rho),u,B',
    normalization=dict(lnrho=1., velocity=1., magnetic=math.sqrt(0.6)),
    norms='L2=sqrt(mean(sum components squared)); Linf=max vector length; scalar abs; components same field scale',
    epsilon='R=D_.1/D_.05; p=log2(R); residual=norm(delta_.1-4*delta_.05)/(4*norm(delta_.05))',
    initial_difference='record separately; never subtract unconditionally',
    sensitivity='report q and delta coarse/half differences; no /7 error bound; N sensitivity includes hyper and time',
    hyper='SR eps*cutoff.hyper_coeff(g); parent cutoff.hyper_coeff(g); all seven fields, exponent 4',
    reg=dict(reg_on=True, reg_C2=REG_C2, cfl_reg=CFL_REG, reg_stage_stats=True,
             required='one native row, calls=3*nstep, active_calls=invalid_calls=max_nu_ratio=0'),
    parent='cs2=1,beta0=2,C form; shock/SVV/resistivity/uniform dissipation/forcing=0; no added floor',
    outputs='budget/cons/CFL every step; periodic out3d=0; IC and terminal restart in full precision',
    numerical_checks=dict(time_error_in_dt=1e-9, relative=1e-12,
                          physical_columns='SR 1-23,26-27; nit separate source-derived integer bounds',
                          exact_iteration_domain='two distinct power-of-two grids >=16; integer totals below 2^53'),
    binaries=dict(sr=dict(path=SR_EXE, md5=SR_EXE_MD5), parent=dict(path=PARENT_EXE, md5=PARENT_EXE_MD5)),
    provenance=dict(diagnostic_native_job=9707219, original_legacy_pass=False,
                    diagnostic_reanalysis='physical-v2', evidence_kind='posthoc_reanalysis'),
    classification='reported_only', scientific_verdict='not_assessed',
    signal='no fitted cutoff; exact zero denominator undefined; float64 range failures explicit',
    limitations='two eps do not establish an asymptotic regime; no precision or smoothness pass threshold')


def _N(N):
    if isinstance(N, bool) or not isinstance(N, (int, np.integer)) or N < 16 or int(N)&(int(N)-1):
        raise ValueError('N must be an integer power of two, at least 16')
    return int(N)


def _grids(grids):
    grids = tuple(_N(n) for n in grids)
    if len(grids) != 2 or len(set(grids)) != 2:
        raise ValueError('two different power-of-two grids are required')
    return tuple(sorted(grids))


def protocol_definition(grids=GRIDS):
    actual = _grids(grids)
    out = copy.deepcopy(_PROTOCOL_BASE)
    out.update(actual_grids=list(actual), test_only=actual != GRIDS,
               spatial=dict(coarse_N=min(actual), target_N=max(actual), kz=0,
                            mode_rule='3*abs(kx)<coarse_N and 3*abs(ky)<coarse_N',
                            L2='full complex normalized coefficients; Parseval',
                            Linf='same target grid; not continuous maximum',
                            removed='report high modes and z nonuniformity'))
    return out


PROTOCOL = protocol_definition()


def protocol_sha256(grids=GRIDS):
    raw = json.dumps(protocol_definition(grids), sort_keys=True, separators=(',', ':'), allow_nan=False).encode()
    return hashlib.sha256(raw).hexdigest()


def protocol_hash(grids=GRIDS):
    return protocol_sha256(grids)


def case_name(code, N, eps, refinement):
    N = _N(N)
    if code not in CODES or isinstance(eps, bool) or eps not in EPS or refinement not in REFINEMENTS:
        raise ValueError('unsupported 2b code, epsilon or refinement')
    return '%s_e%s_N%d_%s' % (code, '005' if eps == EPS[0] else '01', N, refinement)


def case_names(grids=GRIDS):
    return [case_name(code, N, eps, refinement) for N in reversed(_grids(grids))
            for eps in EPS for code in CODES for refinement in REFINEMENTS]


def expected_case(code, N, eps, refinement):
    name = case_name(code, N, eps, refinement)
    N, eps = int(N), float(eps)
    factor = FACTORS[refinement]
    m = math.ceil(N/(math.pi*eps))
    nstep = m*factor
    p = O.parameters(eps)
    layout = O.layout_guard(N, N, 2, nproc=NPROC, dims=MPI_DIMS)
    g = G.Grid(N, N, 2)
    ch = K.hyper_coeff(g)*(eps if code == 'sr' else 1.)
    dt_parent = T_PARENT_END/nstep
    dt = T_PARENT_END/(eps*nstep) if code == 'sr' else dt_parent
    return dict(test='OT2D_2b', case=name, code=code, N=N, eps=eps, refinement=refinement,
                factor=factor, m=m, nstep=nstep, dt=dt, dt_parent=dt_parent,
                t_end=T_PARENT_END/eps if code == 'sr' else T_PARENT_END, t_parent_end=T_PARENT_END,
                grid=[N, N, 2], nproc=NPROC, mpi=dict(dim_decomp=2, dim1=2, iproc=2, jproc=2),
                layout=layout, sr_theta=p['theta'], sr_h=p['h'], c_h=ch, hyper=S3.hyper(ch),
                exe=SR_EXE if code == 'sr' else PARENT_EXE,
                exe_md5=SR_EXE_MD5 if code == 'sr' else PARENT_EXE_MD5,
                classification='reported_only', scientific_verdict='not_assessed', expected_out3d_records=0)


def namelist(cj):
    common = dict(mpi=dict(dim_decomp=2, dim1=2),
                  box=dict(nlx=cj['N'], nly=cj['N'], nlz=2, pruned=False),
                  time=dict(dt=cj['dt'], nstep=cj['nstep']),
                  diag=dict(write_intvl=0., write_intvl_2D=0., write_intvl_3D=0.),
                  force=dict(driven=False), ic=('restart', {}))
    if cj['code'] == 'sr':
        nml = C.make_nml(**common, phys=dict(dict(theta=cj['sr_theta']), **cj['hyper']),
                         sr_diag=dict(write_intvl_cons=0., budget=True))
        nml['reg_parameters'] = dict(reg_on=True, reg_C2=REG_C2, cfl_reg=CFL_REG, reg_stage_stats=True)
    elif cj['code'] == 'parent':
        nml = PC.make_nml(**common, phys=dict(dict(beta0=2.), **cj['hyper']),
                          num=dict(formulation="'C'", mass_correction=False, filter_lnrho=False,
                                   filter_mom=True, filter_mag=True),
                          shock=dict(C_shock=0., C_eta=0.), svv=dict(svv_eps0=0.),
                          isoth_diag=dict(write_intvl_cons=0., write_intvl_1D=0., write_intvl_planes=0., budget=True))
    else:
        raise ValueError('unsupported code')
    return nml


def inspect_state(code, g, m, u, cj):
    if code != cj['code']:
        raise ValueError('state code differs from case specification')
    if code == 'sr':
        initial = O.inspect_state(g, m, u, O.primitive_fields(g, cj['eps'], 'quiet'), 'quiet')
        initial['positive_density'] = bool(initial.get('actual', {}).get('rho_min', 0) > 0)
        b = O.bounds(g)
        initial.update(dt_adv=b['dt_adv'], dt_reg=b['dt_reg'], dt_over_reg=cj['dt']/b['dt_reg'])
        initial['initial_cfl'] = bool(0 < cj['dt'] <= min(b['dt_adv'], b['dt_reg']) and b['Delta_equal'])
        if initial['finite'] and initial['recovery']:
            p = m.prim(u)
            mo = m.monitors(p)
            initial['initial_cons'] = [float(x) for x in m.cons_row(0., cj['dt'], mo, mo['M'])]
    elif code == 'parent':
        initial = Q.inspect_state(g, m, u)
        adv = initial.pop('dt_adv0', None)
        for key in ('dt', 'dt_over_adv', 'pass_'):
            initial.pop(key, None)
        initial.update(recovery=initial['finite'] and initial['positive_density'], dt_adv=adv,
                       initial_cfl=bool(adv is not None and 0 < cj['dt'] <= adv))
    else:
        raise ValueError('unsupported code')
    initial.update(dt=cj['dt'], dt_over_adv=cj['dt']/initial['dt_adv'] if initial['dt_adv'] else None)
    if not initial['initial_cfl']:
        initial['fails'].append('actual 2b dt exceeds initial CFL bound')
    initial['pass_'] = bool(not initial['fails'] and initial['finite'] and initial['recovery'] and initial['positive_density'])
    return initial


def setup(code, N, eps, refinement):
    cj = expected_case(code, N, eps, refinement)
    if code == 'sr':
        g, m, u, _, _ = O.setup(N, eps, 'quiet')
        numerical = namelist(cj)['numerics_parameters']
        m.rec_tol, m.rec_maxit = numerical['rec_tol'], numerical['rec_maxit']
    else:
        g, m, u, _ = Q.setup(N)
    return g, m, u, inspect_state(code, g, m, u, cj)


def binary_digest(path):
    file = ROOT/path
    return md5(file) if file.is_file() and os.access(file, os.X_OK) else None


def generate(out=DEFAULT_OUT, grids=GRIDS):
    grids = _grids(grids)
    out = Path(out).resolve()
    for protected in PROTECTED:
        p = protected.resolve()
        if out == p or p in out.parents:
            raise ValueError('existing run path and descendants are reserved')
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise ValueError('output directory exists and is not empty')
    for N in grids:
        expected_case('sr', N, EPS[0], REFINEMENTS[0])
    for path, digest in ((SR_EXE, SR_EXE_MD5), (PARENT_EXE, PARENT_EXE_MD5)):
        if binary_digest(path) != digest:
            raise ValueError('binary MD5 or executable attributes differ: '+path)
    protocol, sha = protocol_definition(grids), protocol_sha256(grids)
    out.mkdir(parents=True, exist_ok=True)
    records, paths, pair_hashes = [], [], {}
    for N in reversed(grids):
        for eps in EPS:
            for code in CODES:
                for refinement in REFINEMENTS:
                    cj = expected_case(code, N, eps, refinement)
                    g, m, u, initial = setup(code, N, eps, refinement)
                    if not initial['pass_']:
                        raise ValueError('initial static gates failed: '+'; '.join(initial['fails']))
                    path = out/cj['case']
                    path.mkdir(exist_ok=False)
                    text = '! OT2D 2b '+cj['case']+'\n'+C.render(namelist(cj))
                    (path/'calliope.in').write_text(text)
                    (path/'nproc').write_text(str(NPROC)+'\n')
                    (path/'exe').write_text(cj['exe']+'\n')
                    writer = G if code == 'sr' else PG
                    writer.write_restart(str(path/'ic'), g, u[0], tuple(u[1:4]), tuple(u[4:7]))
                    lk, sk, bk, tt = writer.read_restart(str(path/'ic'), g)
                    readback = m.state(lk, sk, bk)
                    times = np.atleast_1d(np.loadtxt(path/'ic/time.dat', skiprows=1))
                    exact = bool(tt == 0 and times.shape == (2,) and np.array_equal(times, [0., 0.])
                                 and readback.shape == u.shape and readback.dtype == u.dtype
                                 and readback.tobytes() == u.tobytes())
                    initial = inspect_state(code, g, m, readback, cj)
                    fails = list(initial['fails'])
                    ic_md5 = hashes(path/'ic')
                    file_set = set(ic_md5) == {s+'.dat' for s in writer.NAMES}|{'time.dat'}
                    record_bytes = g.nkx*g.nkz*g.nky*np.dtype('<c16').itemsize
                    one_record = all((path/'ic'/(s+'.dat')).stat().st_size == record_bytes for s in writer.NAMES)
                    key = (code, N, eps)
                    pair_equal = key not in pair_hashes or pair_hashes[key] == ic_md5
                    pair_hashes.setdefault(key, ic_md5)
                    for ok, why in ((exact, 'IC byte roundtrip differs'), (file_set and one_record, 'IC record set or size differs'),
                                    (pair_equal, 'coarse/half IC hashes differ')):
                        if not ok:
                            fails.append(why)
                    cj.update(initial=initial, ic_md5=ic_md5, calliope_in_md5=md5(path/'calliope.in'),
                              protocol_sha256=sha, test_only=protocol['test_only'],
                              gates=dict(finite=initial['finite'], recovery=initial['recovery'],
                                         positive_density=initial['positive_density'], initial_cfl=initial['initial_cfl'],
                                         mpi_layout=cj['layout']['pass_'], readback_equal=exact,
                                         ic_records=file_set and one_record, pair_ic_equal=pair_equal,
                                         pass_=not fails, fails=fails))
                    (path/'case.json').write_text(json.dumps(cj, indent=1, allow_nan=False)+'\n')
                    records.append(dict(case=cj['case'], pass_=not fails, fails=fails))
                    paths.append(path)
                    del g, m, u, initial, readback
    report = dict(schema=SCHEMA, protocol=protocol, protocol_sha256=sha, grids=list(grids), actual_grids=list(grids),
                  test_only=protocol['test_only'], nproc=NPROC, case_count=len(paths), cases=records,
                  pass_=all(r['pass_'] for r in records), failed_cases=[r['case'] for r in records if not r['pass_']],
                  classification='reported_only', scientific_verdict='not_assessed')
    (out/'gates_2b.json').write_text(json.dumps(report, indent=1, allow_nan=False)+'\n')
    if report['pass_']:
        (out/'cases_2b.txt').write_text(''.join(os.path.relpath(p, ROOT)+'\n' for p in paths))
    return report, paths


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--out', type=Path, default=DEFAULT_OUT)
    ap.add_argument('--test-grids', help='explicit test fixtures only, e.g. 16,32')
    args = ap.parse_args(argv)
    try:
        grids = GRIDS if args.test_grids is None else tuple(int(s.strip()) for s in args.test_grids.split(','))
        report, paths = generate(args.out, grids)
    except ValueError as err:
        print(str(err), file=sys.stderr)
        return 1
    print('%d 2b inputs; test_only=%s; static gates %s' % (len(paths), report['test_only'], report['pass_']))
    return 0 if report['pass_'] else 1


if __name__ == '__main__':
    sys.exit(main())
