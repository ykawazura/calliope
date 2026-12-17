#!/usr/bin/env python3
"""Checks of srmhd_rhs3d (the numpy copy of the discrete map in three dimensions), without Calliope.

1. On (32, 2, 2), the right-hand side equals cutoff.code_rhs (closure_filter = True), an independent copy of the
   same Fortran lines on the x line, to 1e-13 of the largest coefficient of each field (ln D, S, transverse B; the
   components of S share one normalisation, since the x component is a small difference of terms of the size of
   the y and z components).
2. On 16^3, a smooth oblique state and its cyclic permutation of the axes (x, y, z) -> (y, z, x), with the vector
   components permuted, give right-hand sides that agree after the permutation to 1e-13 (y is the r2c axis, so
   the three directions go through different FFT paths).
3. The A3 CP waves (hot, sigma0 = 1, eta = 0.5 and cold, sigma0 = 100, eta = 0.5) advanced by the map agree with
   gen_a1a3.helical_run (the reduced helical ODE through srmhd_ref) to 1e-10 of the scales.
4. If the local Fortran outputs exist (runs/, not in git), the map reproduces the final restart of A3 hot,
   sigma0 = 1, eta = 0.5, n1, of A3c hot, sigma0 = 10, eta = 2, n1 (hyperdissipation) and of A1 flow_hot_3d
   (16^3, 4 ranks) to 1e-12 of the scales, and the budget.dat columns 8, 9, 16 (stage-weighted rates, no
   differences) to 1e-10 of E/t_end and P_s/t_end.
Exit status 0 if all pass.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'ref'))
import cutoff as K            # noqa: E402
import gen_a1a3 as GA         # noqa: E402
import gen_ic as G            # noqa: E402
import srmhd_ref as R         # noqa: E402
import srmhd_rhs3d as S3      # noqa: E402

RUNS = HERE.parent / 'runs'
results = []


def check(name, value, tol):
    ok = bool(value <= tol)
    results.append(ok)
    print('%-4s %-60s %.3e (tol %.0e)' % ('OK' if ok else 'FAIL', name, value, tol))


def cp_state(tag, sig, eta, g):
    th = K.THETA[tag]
    B0 = math.sqrt(sig*R.enthalpy(th))
    rho, v, B = R.cp_alfven_fields(th, 1.0, B0, eta, g.X)
    return th, B0, G.state_from_prim(g, th, rho, v, B)


def test_code_rhs():
    g = G.Grid(32, 2, 2)
    for tag, sig, eta in (('hot', 10, 1.0), ('cold', 100, 0.5)):
        th, B0, (lk, sk, bk) = cp_state(tag, sig, eta, g)
        # compressive perturbation so that div(D v), grad rho and q are not 0
        x = g.X
        lk = lk + g.fft(0.05*np.cos(x) + 0.02*np.sin(3*x))
        sk = (sk[0] + g.fft(0.1*np.sin(2*x))*g.mask, sk[1], sk[2])
        m = S3.Map(g, th)
        u = m.state(lk, sk, bk)
        p = m.prim(u)
        r = m.rhs(p)
        w = p['w']
        Y = [w[0][:, 0, 0], w[1][:, 0, 0], w[2][:, 0, 0], w[3][:, 0, 0], w[5][:, 0, 0], w[6][:, 0, 0]]
        ref = K.code_rhs(Y, th, float(w[4][0, 0, 0]), g, closure_filter=True)
        mine = [r['exp'][0]] + [r['exp'][n]*m.mask for n in (1, 2, 3, 5, 6)]
        err = 0.0
        for fld in ((0,), (1, 2, 3), (4, 5)):
            norm = max(float(np.max(np.abs(ref[i]))) for i in fld)
            for i in fld:
                err = max(err, float(np.max(np.abs(mine[i][:, 0, 0] - ref[i])))/norm)
        # the y, z coefficients must be 0 (uniform in y, z) and Bx is unchanged
        off = max(float(np.max(np.abs(r['exp'][n][:, 1:, :]))) + float(np.max(np.abs(r['exp'][n][:, :, 1:])))
                  for n in range(7))
        check('1. code_rhs %s s%d eta%g: rel diff' % (tag, sig, eta), err, 1e-13)
        check('1. code_rhs %s s%d eta%g: y, z coefficients and dBx/dt' % (tag, sig, eta),
              off + float(np.max(np.abs(r['exp'][4]))), 1e-13)


def oblique_prim(g, th):
    """A smooth oblique state on g (|k_d| <= 1): rho, v (div v != 0), B = B0 + curl A, max |v| about 0.6."""
    X, Y, Z = g.X, g.Y, g.Z
    rho = np.exp(0.2*np.cos(X + Y) + 0.1*np.sin(Y - Z + 0.3))
    v = (0.3*np.sin(Y + 0.1) + 0.2*np.cos(X - Z),
         0.25*np.sin(Z + 0.7) + 0.15*np.cos(X + Y + Z),
         0.3*np.cos(X + 0.4) - 0.1*np.sin(Y + Z))
    B = (1.0 + 0.3*np.cos(Y + Z), 0.8 + 0.3*np.sin(Z - X), 0.6 + 0.3*np.cos(X - Y))
    return rho, v, B


def test_permutation():
    g = G.Grid(16, 16, 16)
    th = 1.0
    rho, v, B = oblique_prim(g, th)

    def perm(f):
        # G(x1, x2, x3) = F(x2, x3, x1); real arrays are [ix, iz, iy]: G[a, b, c] = F[c, a, b]
        return np.ascontiguousarray(np.transpose(f, (1, 2, 0)))

    def permv(c):
        # vector components: G_x = F_z, G_y = F_x, G_z = F_y (at the permuted point)
        return (perm(c[2]), perm(c[0]), perm(c[1]))
    m = S3.Map(g, th, dissip=S3.hyper(K.hyper_coeff(g)))
    u1 = m.state(*G.state_from_prim(g, th, rho, v, B))
    u2 = m.state(*G.state_from_prim(g, th, perm(rho), permv(v), permv(B)))
    p1, p2 = m.prim(u1), m.prim(u2)
    r1, r2 = m.rhs(p1), m.rhs(p2)
    f1 = [g.ifft(r1['exp'][n]) for n in range(7)]
    f2 = [g.ifft(r2['exp'][n]) for n in range(7)]
    want = [perm(f1[0])] + list(permv(f1[1:4])) + list(permv(f1[4:7]))
    err = max(float(np.max(np.abs(a - b))/np.max(np.abs(a))) for a, b in zip(want, f2))
    check('2. cyclic permutation of the axes: rhs rel diff', err, 1e-13)
    # one step with the integrating factor, the filter and div_free
    o1 = m.run(u1, 0.02, 2)
    o2 = m.run(u2, 0.02, 2)
    s1 = [g.ifft(o1['u'][n]) for n in range(7)]
    s2 = [g.ifft(o2['u'][n]) for n in range(7)]
    want = [perm(s1[0])] + list(permv(s1[1:4])) + list(permv(s1[4:7]))
    err = max(float(np.max(np.abs(a - b))/np.max(np.abs(a))) for a, b in zip(want, s2))
    check('2. cyclic permutation: state after 2 steps rel diff', err, 1e-13)
    # scalar columns of conservation.dat (3, 8-24) are invariant; the momentum columns 5-7 permute. Column 25 (mean
    # number of recovery iterations) is only printed: rounding at the convergence test moves single points by one
    # iteration. Columns 26, 27 (div B) are round-off.
    c1, c2 = o1['cons'], o2['cons']
    cerr = max(float(np.max(np.abs(c1[:, j] - c2[:, j]))/np.max(np.abs(c1[:, j])))
               for j in [2] + list(range(7, 24)) if np.max(np.abs(c1[:, j])) > 0)
    perr = float(np.max(np.abs(c2[:, 4:7] - c1[:, [6, 4, 5]]))/np.max(np.abs(c1[:, 4:7])))
    print('     column 25 (mean iterations) differs at %d iteration-points of %d'
          % (round(float(np.max(np.abs(c1[:, 24] - c2[:, 24])))*g.nlx*g.nly*g.nlz), g.nlx*g.nly*g.nlz))
    check('2. cyclic permutation: conservation.dat columns 3, 8-24 rel diff', cerr, 1e-12)
    check('2. cyclic permutation: momentum columns permuted rel diff', perr, 1e-12)


def test_helical():
    g = G.Grid(32, 2, 2)
    for tag, sig, eta, n in (('hot', 1, 0.5, 60), ('cold', 100, 0.5, 60)):
        th, B0, (lk, sk, bk) = cp_state(tag, sig, eta, g)
        V = R.cp_alfven_speed(th, 1.0, B0, eta)
        dt = (2.5*math.pi/V)/math.ceil((2.5*math.pi/V)/((g.Lx/g.nlx)/4))
        pred = GA.helical_run(th, GA.helical_state(lk, sk, bk), dt, n)
        m = S3.Map(g, th)
        out = m.run(m.state(lk, sk, bk), dt, n)
        u = out['u']
        st = GA.helical_state(u[0], u[1:4], u[4:7])
        mine = np.array([st[0], st[1], st[2], st[3].real, st[3].imag, st[4].real, st[4].imag])
        W = 1/math.sqrt(1 - (V*eta)**2)
        s = GA.scales(th, 1.0, np.array([0.0, V*eta, 0.0]), np.array([B0, eta*B0, 0.0]))
        sc = np.array([s[0], s[1], s[2], s[1], s[1], s[2], s[2]])
        err = float(np.max(np.abs(mine - np.array(pred['state']))/sc))
        check('3. A3 %s s%d eta%g, %d steps: map vs helical_run' % (tag, sig, eta, n), err, 1e-10)
        # the map keeps the helical class: every other coefficient stays at round-off
        u2 = u.copy()
        u2[0, 0, 0, 0] = 0
        u2[1, 0, 0, 0] = 0
        u2[4, 0, 0, 0] = 0
        for f in (2, 3, 5, 6):
            u2[f, 1, 0, 0] = 0
            u2[f, -1, 0, 0] = 0
        check('3. A3 %s: coefficients outside the helical class / W' % tag, float(np.max(np.abs(u2)))/W/max(s), 1e-12)


def test_fortran():
    cases = [RUNS / 'a1a3/a3/cp_hot_s1_eta0.5/n1', RUNS / 'a3b/a3c/cp_hot_s10_eta2/n1',
             RUNS / 'a1a3/a1/flow_hot_3d']
    for d in cases:
        if not (d / 'restart' / 'time.dat').exists():
            print('SKIP 4. %s (no local output)' % d)
            continue
        c = json.load(open(d / 'case.json'))
        g = G.Grid(*c['grid'])
        lk, sk, bk, _ = G.read_restart(str(d / 'ic'), g)
        m = S3.Map(g, c['theta'], dissip=c.get('dissipation'))
        out = m.run(m.state(lk, sk, bk), c['dt'], c['nstep'])
        lf, sf, bf, tt = G.read_restart(str(d / 'restart'), g)
        uf = m.state(lf, sf, bf)
        s = c['scales']
        sc = [s[0]] + [s[1]]*3 + [s[2]]*3
        err = max(float(np.max(np.abs(out['u'][n] - uf[n])))/sc[n] for n in range(7))
        check('4. Fortran %s: final state' % d.relative_to(RUNS), err, 1e-12)
        check('4. Fortran %s: tt' % d.relative_to(RUNS), abs(out['t'] - tt), 1e-12)
        con = G.read_table(str(d / 'conservation.dat'))
        T = c['nstep']*c['dt']
        vol = g.Lx*g.Ly*g.Lz
        E_s = abs(con[0, 7])/T
        P_s = s[1]*vol/T
        if (d / 'budget.dat').exists() and c.get('budget', True) and len(out['budget']):
            bud = G.read_table(str(d / 'budget.dat'))
            e8 = float(np.max(np.abs(out['budget'][:, 7:9] - bud[:, 7:9])))/E_s
            e16 = float(np.max(np.abs(out['budget'][:, 15:18] - bud[:, 15:18])))/P_s
            check('4. Fortran %s: budget columns 8, 9' % d.relative_to(RUNS), e8, 1e-10)
            check('4. Fortran %s: budget columns 16-18' % d.relative_to(RUNS), e16, 1e-10)
        cols = [2, 7, 8, 9, 10, 13, 14, 15, 16, 17, 18, 19, 20, 21]
        ec = max(float(np.max(np.abs(out['cons'][:, j] - con[:, j]))/max(np.max(np.abs(con[:, j])), 1e-300))
                 for j in cols if np.max(np.abs(con[:, j])) > 0)
        check('4. Fortran %s: conservation.dat (M, E, energies, extrema)' % d.relative_to(RUNS), ec, 1e-12)


def main():
    test_code_rhs()
    test_permutation()
    test_helical()
    test_fortran()
    n_fail = results.count(False)
    print('%d checks, %d failed' % (len(results), n_fail))
    return 1 if n_fail else 0


if __name__ == '__main__':
    sys.exit(main())
