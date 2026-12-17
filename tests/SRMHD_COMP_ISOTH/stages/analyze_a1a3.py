#!/usr/bin/env python3
"""Check A1-A3 of SRMHD_COMP_ISOTH against the criteria of tests/SRMHD_COMP_ISOTH/README.md (written before
the runs).

    python3 analyze_a1a3.py [--runs DIR] [--out FILE]   (default tests/SRMHD_COMP_ISOTH/runs/a1a3,
                                                          DIR/summary.json)

Reads, for each run directory made by gen_a1a3.py: case.json (and prediction.json of A3), exit_status, ic/
and restart/ (the final state: save_restart always runs at the end), conservation.dat, budget.dat, cfl.dat,
and the absence of recovery_fail_p*.dat and closure_fail_p*.dat. No mpmath (the predictions are in case.json
and prediction.json), so it runs on ps1 as well. Prints one line per case and writes DIR/summary.json; the
exit code is 0 only if every case passes.
"""
import argparse
import glob
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
import gen_ic as G            # noqa: E402

TOL_T = 1e-11          # |tt/(nstep dt) - 1|
TOL_A1 = 1e-12         # A1: fields, conservation.dat, budget.dat
TOL_A2_D = 1e-6        # A2: |c - c_rk|/|c(0)|
RATIO = (7.5, 8.5)     # A2, A3: error ratio for dt/2
FLOOR_A2 = 1e-8        # A2: ratio is checked where the smaller error is >= max(FLOOR_A2, 100 d)
FLOOR_A3 = 1e-10       # A3: ratio is checked where the smaller error is > FLOOR_A3
TOL_A3_HEL = 1e-10     # A3: content outside the helical class / |U_wave|
TOL_A3_PRED = 1e-10    # A3: final state, P, En, int qW, int qWv against prediction.json (the reduced ODE)
TOL_A3_CONS = 1e-12    # A3: M, res_N


# ---------------------------------------------------------------- common

def grid_of(cj):
    return G.Grid(*cj['grid'])


def scale_vec(s):
    """Scales of the 7 fields (lnD, Sx, Sy, Sz, Bx, By, Bz)."""
    return np.array([s[0], s[1], s[1], s[1], s[2], s[2], s[2]])


def fields(path, g):
    lk, sk, bk, tt = G.read_restart(path, g)
    return np.stack((lk,) + tuple(sk) + tuple(bk)), tt


def run_checks(run, cj):
    """Common checks: exit status, final time, no failure files, row counts. Returns (ok, notes, data)."""
    notes = []
    ok = True
    st = (run / 'exit_status').read_text().strip() if (run / 'exit_status').exists() else 'missing'
    if st != 'exit 0':
        return False, ['exit_status: %s' % st], None
    fails = glob.glob(str(run / 'recovery_fail_p*.dat')) + glob.glob(str(run / 'closure_fail_p*.dat'))
    if fails:
        ok = False
        notes.append('failure files: %s' % ' '.join(os.path.basename(f) for f in fails))
    g = grid_of(cj)
    U0, t0 = fields(run / 'ic', g)
    U1, tt = fields(run / 'restart', g)
    n, dt = cj['nstep'], cj['dt']
    dtt = abs(tt/(n*dt) - 1)
    if not dtt <= TOL_T:
        ok = False
        notes.append('tt = %.17g, nstep dt = %.17g' % (tt, n*dt))
    cfl = G.read_table(run / 'cfl.dat')
    if cfl.shape[0] != n:
        ok = False
        notes.append('cfl.dat has %d rows, nstep = %d' % (cfl.shape[0], n))
    if not np.all(cfl[:, 1] == dt):
        ok = False
        notes.append('dt of cfl.dat is not %r' % dt)
    data = dict(g=g, U0=U0, U1=U1, tt=tt, cfl=cfl, nit_max=int(cfl[:, 5].max()), nit_mean=float(cfl[:, 6].mean()),
                vmax=float(cfl[:, 4].max()), Wmax=float(cfl[:, 3].max()))
    for name in ('conservation.dat', 'budget.dat'):
        p = run / name
        data[name] = G.read_table(p) if p.exists() else None
    return ok, notes, data


# ---------------------------------------------------------------- A1

def monitor_uniform(theta, rho, v, B, V):
    """Columns 3-23 and 26-27 of conservation.dat (1-based; 24, 25 = nit are not predicted) for a uniform
    state, from the per-point formulas of get_monitor_sums (advance.F90)."""
    h = 1 + 4*theta
    v = np.asarray(v, float)
    B = np.asarray(B, float)
    v2 = float(v @ v)
    W = 1/math.sqrt(1 - v2)
    D = rho*W
    B2 = float(B @ B)
    vB = float(v @ B)
    E2 = B2*v2 - vB*vB
    Z = h*rho*W*W
    S = (Z + B2)*v - vB*B
    col = {3: D*V, 4: 0.0}
    col.update({5 + i: S[i]*V for i in range(3)})
    col[8] = (h*D*W - theta*D/W + 0.5*(B2 + E2))*V
    col[9] = D*(h*W - 1 - theta/W)*V
    col[10] = 0.5*E2*V
    col[11] = 0.5*B2*V
    col[12] = 0.5*B2*V
    col[13] = 0.0
    col[14] = rho*V
    col[15] = (B2/W**2 + vB*vB)*V
    col[16] = v2*V
    col[17] = W*W*v2*V
    col.update({18: rho, 19: rho, 20: D, 21: D, 22: W, 23: math.sqrt(v2), 26: 0.0, 27: 0.0})
    return col, dict(E=col[8], M=col[3], sS=Z + B2, W=W)


def check_a1(run, cj):
    ok, notes, d = run_checks(run, cj)
    res = dict(case=cj['case'], pass_=False, notes=notes)
    if d is None:
        return res
    g = d['g']
    V = g.Lx*g.Ly*g.Lz
    s = scale_vec(cj['scales'])
    dU = float(np.max(np.abs(d['U1'] - d['U0'])/s[:, None, None, None]))
    res['field'] = dU
    if not dU <= TOL_A1:
        ok = False
        notes.append('fields: max|dU|/s = %.3g' % dU)

    col, q = monitor_uniform(cj['theta'], cj['rho0'], cj['v0'], cj['B0'], V)
    cons = d['conservation.dat']
    n, dt = cj['nstep'], cj['dt']
    colscale = {3: q['M'], 4: 1.0, 5: q['sS']*V, 6: q['sS']*V, 7: q['sS']*V, 14: col[14], 16: V,
                17: q['W']**2*V, 22: q['W'], 23: 1.0, 26: 1.0, 27: 1.0}
    colscale.update({c: q['E'] for c in (8, 9, 10, 11, 12, 13, 15)})
    colscale.update({c: col[c] for c in (18, 19, 20, 21)})
    worst = 0.0
    if cons is None or cons.shape != (n + 1, 27):
        ok = False
        notes.append('conservation.dat: shape %s, expected (%d, 27)' % (None if cons is None else cons.shape, n + 1))
    else:
        tcol = np.abs(cons[:, 0] - dt*np.arange(n + 1)) / (n*dt)
        if not np.all(tcol <= TOL_T) or not np.all(cons[:, 1] == dt):
            ok = False
            notes.append('conservation.dat: t or dt')
        for c, ref in col.items():
            e = float(np.max(np.abs(cons[:, c - 1] - ref))/max(abs(ref), colscale[c]))
            worst = max(worst, e)
            if not e <= TOL_A1:
                ok = False
                notes.append('conservation.dat col %d: %.3g' % (c, e))
    res['cons'] = worst

    bud = d['budget.dat']
    worst = 0.0
    if bud is None or bud.shape != (n, 20):
        ok = False
        notes.append('budget.dat: shape %s, expected (%d, 20)' % (None if bud is None else bud.shape, n))
    else:
        rate = {c: q['M'] for c in (3, 4, 5, 6)}
        rate.update({c: q['E'] for c in (7, 8, 9, 10, 11, 12)})
        rate.update({c: q['sS']*V for c in (13, 14, 15, 16, 17, 18)})
        for c, sc in rate.items():
            e = float(np.max(np.abs(bud[:, c - 1]))*dt/sc)
            worst = max(worst, e)
            if not e <= TOL_A1:
                ok = False
                notes.append('budget.dat col %d: %.3g' % (c, e))
        for c in (19, 20):
            e = float(np.max(np.abs(bud[:, c - 1] - col[8]))/q['E'])
            worst = max(worst, e)
            if not e <= TOL_A1:
                ok = False
                notes.append('budget.dat col %d: %.3g' % (c, e))
    res['budget'] = worst
    res.update(nit_max=d['nit_max'], nit_mean=d['nit_mean'], pass_=ok)
    return res


# ---------------------------------------------------------------- A2

def rk3_factor(z):
    return 1 + z + z*z/2 + z**3/6


def k1(U, g):
    """Fourier coefficients of the 7 fields at (kx, ky, kz) = (1, 0, 0)."""
    assert g.ikx[1] == 1 and g.iky[0] == 0 and g.ikz[0] == 0
    return U[:, 1, 0, 0]


def check_a2_run(run, cj):
    ok, notes, d = run_checks(run, cj)
    res = dict(run=str(run.name), pass_=False, notes=notes)
    if d is None:
        return res, None
    g = d['g']
    s = scale_vec(cj['scales'])
    c0 = k1(d['U0'], g)/s
    c1 = k1(d['U1'], g)/s
    lam, n, dt, tt = cj['lam'], cj['nstep'], cj['dt'], d['tt']
    A_rk = rk3_factor(-1j*lam*dt)**n
    A_ex = np.exp(-1j*lam*tt)
    nc0 = np.linalg.norm(c0)
    dd = float(np.linalg.norm(c1 - c0*A_rk)/nc0)
    e = float(np.linalg.norm(c1 - c0*A_ex)/nc0)
    res.update(d=dd, e=e, e_rk=float(abs(A_rk - A_ex)), nit_max=d['nit_max'])
    if not dd <= TOL_A2_D:
        ok = False
        notes.append('d = %.3g' % dd)
    cons = d['conservation.dat']
    if cons is not None:
        res['dM'] = float(np.max(np.abs(cons[:, 3])))
    res['pass_'] = ok
    return res, d


def ratios(errs, floors):
    """[(e(n)/e(2n), checked)] for consecutive refinements; checked if the smaller error exceeds its floor."""
    out = []
    for (ea, eb), fl in zip(zip(errs[:-1], errs[1:]), floors[1:]):
        r = ea/eb if eb > 0 else float('inf')
        chk = eb >= fl
        out.append((r, chk))
    return out


def check_a2(case_dir, cjs):
    runs = []
    ok = True
    for k in ('n1', 'n2', 'n4'):
        r, _ = check_a2_run(case_dir / k, cjs[k])
        runs.append(r)
        ok &= r['pass_']
    res = dict(case=case_dir.name, mode=cjs['n1']['mode'], lam=cjs['n1']['lam'], runs=runs, notes=[])
    if all('e' in r for r in runs):
        errs = [r['e'] for r in runs]
        floors = [max(FLOOR_A2, 100*r['d']) for r in runs]
        rr = ratios(errs, floors)
        res['ratio'] = [x[0] for x in rr]
        res['ratio_checked'] = [x[1] for x in rr]
        res['ratio_rk'] = [runs[i]['e_rk']/runs[i + 1]['e_rk'] for i in range(2)]
        for x, chk in rr:
            if chk and not RATIO[0] <= x <= RATIO[1]:
                ok = False
                res['notes'].append('ratio %.4g' % x)
    else:
        ok = False
    res['pass_'] = ok
    return res


# ---------------------------------------------------------------- A3

def cp_exact(cj, g, t):
    """Fourier state of the CP Alfven wave at time t (rho = 1, phase x - V t), as gen_a3 writes it at t = 0."""
    th, B0, eta, V = cj['theta'], cj['B0'], cj['eta'], cj['V']
    phi = g.X - V*t
    By, Bz = eta*B0*np.cos(phi), eta*B0*np.sin(phi)
    vy, vz = -V*By/B0, -V*Bz/B0
    lk, sk, bk = G.state_from_prim(g, th, 1.0 + 0*phi, (0*phi, vy, vz), (B0 + 0*phi, By, Bz))
    return np.stack((lk,) + tuple(sk) + tuple(bk))


def helical_residual(U, g, s):
    """Content outside the helical class (scaled): lnD, Sx, Bx at k != 0; S+ = Sy + i Sz and B+ = By + i Bz
    at (kx, ky, kz) != (1, 0, 0)."""
    Us = U/s[:, None, None, None]
    out = 0.0
    for f in (0, 1, 4):
        a = Us[f].copy()
        a[0, 0, 0] = 0
        out += float(np.sum(np.abs(a)**2))
    for fy, fz in ((2, 3), (5, 6)):
        a = Us[fy] + 1j*Us[fz]
        a[1, 0, 0] = 0
        out += float(np.sum(np.abs(a)**2))
    return math.sqrt(out)


def wave_norm(U, s):
    Us = U/s[:, None, None, None]
    a = Us.copy()
    a[:, 0, 0, 0] = 0
    return float(np.sqrt(np.sum(np.abs(a)**2)))


def helical_fields(g, st):
    """Fourier state (7 fields) of (D, Sx, Bx, Re a, Im a, Re b, Im b): D, Sx, Bx uniform, S+ = a e^{ix},
    B+ = b e^{ix} (the class of helical_point in gen_a1a3.py)."""
    D, Sx, Bx, ar, ai, br, bi = st
    ph = np.exp(1j*g.X)
    sp, bp = complex(ar, ai)*ph, complex(br, bi)*ph
    one = np.ones_like(g.X)
    return np.stack([g.fft(f) for f in (math.log(D)*one, Sx*one, sp.real, sp.imag, Bx*one, bp.real, bp.imag)])


def check_a3_run(run, cj):
    ok, notes, d = run_checks(run, cj)
    res = dict(run=str(run.name), pass_=False, notes=notes)
    if d is None:
        return res
    g = d['g']
    s = scale_vec(cj['scales'])
    pr = load(run / 'prediction.json')
    # A3c (analyze_a3b.py): with dissipation the exact wave is not a solution; e is measured from ref_state, the
    # reduced ODE with the damping at a smaller dt, when prediction.json holds it
    Uex = helical_fields(g, pr['ref_state']) if 'ref_state' in pr else cp_exact(cj, g, d['tt'])
    Upr = helical_fields(g, pr['state'])
    nw = wave_norm(Uex, s)

    def dist(U):
        return float(np.sqrt(np.sum(np.abs((U - Uex)/s[:, None, None, None])**2))/nw)
    e, e_pred = dist(d['U1']), dist(Upr)
    dpred = float(np.sqrt(np.sum(np.abs((d['U1'] - Upr)/s[:, None, None, None])**2))/nw)
    hel = helical_residual(d['U1'], g, s)/nw
    res.update(e=e, e_pred=e_pred, d=dpred, helical=hel, nit_max=d['nit_max'], Wmax=d['Wmax'], vmax=d['vmax'])
    if not dpred <= TOL_A3_PRED:
        ok = False
        notes.append('state - prediction %.3g' % dpred)
    if not hel <= TOL_A3_HEL:
        ok = False
        notes.append('helical %.3g' % hel)
    V = g.Lx*g.Ly*g.Lz
    sS = cj['scales'][1]
    n = cj['nstep']
    Sx, En = np.array(pr['Sx'])*V, np.array(pr['En'])*V
    cons = d['conservation.dat']
    if cons is None or cons.shape != (n + 1, 27):
        ok = False
        notes.append('conservation.dat: shape %s' % (None if cons is None else cons.shape,))
    else:
        dM = float(np.max(np.abs(cons[:, 3])))
        dP = float(max(np.max(np.abs(cons[:, 4] - Sx)), np.max(np.abs(cons[:, 5:7]))))/(sS*V)
        dE = float(np.max(np.abs(cons[:, 7] - En)))/abs(En[0])
        res.update(dM=dM, dP=dP, dE=dE, dE_run=float((cons[-1, 7] - cons[0, 7])/cons[0, 7]),
                   div=float(np.max(cons[:, 25])))
        if not dM <= TOL_A3_CONS:
            ok = False
            notes.append('dM %.3g' % dM)
        for name, x in (('P - prediction', dP), ('En - prediction', dE)):
            if not x <= TOL_A3_PRED:
                ok = False
                notes.append('%s %.3g' % (name, x))
    bud = d['budget.dat']
    if bud is None or bud.shape != (n, 20):
        ok = False
        notes.append('budget.dat: shape %s' % (None if bud is None else bud.shape,))
    else:
        rate = sS*V*cj['V']
        qW_pr, qWv_pr = np.array(pr['qW'])*V, np.array(pr['qWvx'])*V
        resN = float(np.max(np.abs(bud[:, 9]))/rate)
        qW = float(np.max(np.abs(bud[:, 8] - qW_pr))/rate)
        qWv = float(max(np.max(np.abs(bud[:, 15] - qWv_pr)), np.max(np.abs(bud[:, 16:18]))))/rate
        dEb = float(max(np.max(np.abs(bud[:, 18] - En[:-1])), np.max(np.abs(bud[:, 19] - En[1:]))))/abs(En[0])
        res.update(resN=resN, qW=qW, qWv=qWv, dE_budget=dEb, q_pred=float(np.max(np.abs(qW_pr))/rate),
                   err_t=float(np.max(np.abs(bud[:, 11]))/rate))
        if not resN <= TOL_A3_CONS:
            ok = False
            notes.append('res_N %.3g' % resN)
        for name, x in (('int qW - prediction', qW), ('int qWv - prediction', qWv),
                        ('E_n of budget.dat - prediction', dEb)):
            if not x <= TOL_A3_PRED:
                ok = False
                notes.append('%s %.3g' % (name, x))
    res['pass_'] = ok
    return res


def check_a3(case_dir, cjs):
    runs = [check_a3_run(case_dir / k, cjs[k]) for k in ('n1', 'n2', 'n4')]
    ok = all(r['pass_'] for r in runs)
    res = dict(case=case_dir.name, runs=runs, notes=[])
    if all('e' in r for r in runs):
        rr = ratios([r['e'] for r in runs], [FLOOR_A3]*3)
        res['ratio'] = [x[0] for x in rr]
        res['ratio_checked'] = [x[1] for x in rr]
        res['ratio_pred'] = [runs[i]['e_pred']/runs[i + 1]['e_pred'] for i in range(2)]
        for x, chk in rr:
            if chk and not RATIO[0] <= x <= RATIO[1]:
                ok = False
                res['notes'].append('ratio %.4g' % x)
    else:
        ok = False
    res['pass_'] = ok
    return res


# ---------------------------------------------------------------- main

def load(p):
    with open(p) as f:
        return json.load(f)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--runs', default=str(REPO / 'tests/SRMHD_COMP_ISOTH/runs/a1a3'))
    ap.add_argument('--out', default=None)
    args = ap.parse_args()
    root = Path(args.runs).resolve()
    out = dict(a1=[], a2=[], a3=[])
    for run in sorted((root / 'a1').iterdir()):
        r = check_a1(run, load(run / 'case.json'))
        out['a1'].append(r)
        print('A1 %-18s %s  field %.2g  cons %.2g  budget %.2g  nit %s %s' % (
            r['case'], 'PASS' if r['pass_'] else 'FAIL', r.get('field', np.nan), r.get('cons', np.nan),
            r.get('budget', np.nan), r.get('nit_max', '-'), '; '.join(r['notes'])))
    for case in sorted((root / 'a2').iterdir()):
        cjs = {k: load(case / k / 'case.json') for k in ('n1', 'n2', 'n4')}
        r = check_a2(case, cjs)
        out['a2'].append(r)
        print('A2 %-26s %s  lam % .6f  d %s  e %s  ratio %s %s' % (
            r['case'], 'PASS' if r['pass_'] else 'FAIL', r['lam'],
            ' '.join('%.1e' % x.get('d', np.nan) for x in r['runs']),
            ' '.join('%.1e' % x.get('e', np.nan) for x in r['runs']),
            ' '.join('%.3f%s' % (x, '' if c else '*') for x, c in zip(r.get('ratio', []), r.get('ratio_checked', []))),
            '; '.join(r['notes'] + sum((x['notes'] for x in r['runs']), []))))
    for case in sorted((root / 'a3').iterdir()):
        cjs = {k: load(case / k / 'case.json') for k in ('n1', 'n2', 'n4')}
        r = check_a3(case, cjs)
        out['a3'].append(r)
        print('A3 %-22s %s  e %s  ratio %s  d %.1e  hel %.1e  resN %.1e  qW %.1e (pred %.1e)  P %.1e  E %.1e %s' % (
            r['case'], 'PASS' if r['pass_'] else 'FAIL',
            ' '.join('%.1e' % x.get('e', np.nan) for x in r['runs']),
            ' '.join('%.3f%s' % (x, '' if c else '*') for x, c in zip(r.get('ratio', []), r.get('ratio_checked', []))),
            *(max(x.get(k, np.nan) for x in r['runs']) for k in ('d', 'helical', 'resN', 'qW', 'q_pred', 'dP', 'dE')),
            '; '.join(r['notes'] + sum((x['notes'] for x in r['runs']), []))))
    npass = {t: sum(r['pass_'] for r in out[t]) for t in out}
    for t in out:
        print('%s: %d/%d PASS' % (t.upper(), npass[t], len(out[t])))
    (Path(args.out) if args.out else root / 'summary.json').write_text(json.dumps(out, indent=1))
    sys.exit(0 if all(npass[t] == len(out[t]) for t in out) else 1)


if __name__ == '__main__':
    main()
