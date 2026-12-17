#!/usr/bin/env python3
"""Inputs of A1-A3 of SRMHD_COMP_ISOTH: uniform states (A1), linear plane waves (A2) and the nonlinear
circularly polarized Alfven wave (A3). The criteria are in tests/SRMHD_COMP_ISOTH/README.md (written before
the runs); analyze_a1a3.py applies them.

    python3 gen_a1a3.py [--out DIR]     (default tests/SRMHD_COMP_ISOTH/runs/a1a3)

writes DIR/<test>/<case>[/n<k>]/{calliope.in, nproc, ic/, case.json} and DIR/cases.txt (run directories
relative to the root of the repository, by decreasing cost, for CASEFILE of job.pbs-ps-fes-dev).
case.json holds the state and the predictions (eigenvalue and eigenvector of A2, phase speed of A3). An A3
run also gets prediction.json: the reduced ODE of the helical class advanced by the time scheme of the code
(helical_run), i.e. the final state and the columns of budget.dat and conservation.dat that the run must give.
Needs tests/SRMHD_COMP_ISOTH/ref/srmhd_ref.py (mpmath), so it runs on the local machine.

Scales of the code variables (lnD, S, B): s = (1, Z0 + B0^2, sqrt(Z0 + B0^2)), Z0 = h rho0 W0^2.
"""
import argparse
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'ref'))
import gen_ic as G            # noqa: E402
import srmhd_case as C        # noqa: E402
import srmhd_ref as R         # noqa: E402

THETA = {'hot': 1.0, 'cold': 0.01}
CFL = 0.5
N1D = 32
EPS = 1e-5                      # A2 amplitude (largest component of r relative to the scale of P)
LAM_MIN = 0.1                   # A2: t_end = PHASE/max(|lambda|, LAM_MIN)
# lambda t_end of A2 and V t_end of A3. Not a multiple of pi: after a whole period, a wave that runs the wrong
# way at the right speed would be back in place, and the check would not see the direction.
PHASE = 2.5*math.pi
RES_TOL = 1e-12                 # A2: |A r - lambda r|/|r| at generation


def dt_adv(g):
    """cfl/sum_d(1/dl_d) over the active directions (nl > 2), as advance.F90."""
    s = sum(n/L for n, L in ((g.nlx, g.Lx), (g.nly, g.Ly), (g.nlz, g.Lz)) if n > 2)
    return CFL/s


def scales(theta, rho, v, B):
    h = R.enthalpy(theta)
    W2 = 1/(1 - float(np.dot(v, v)))
    Z0 = h*rho*W2
    sS = Z0 + float(np.dot(B, B))
    return [1.0, sS, math.sqrt(sS)]


def b2_factor(v, bhat):
    """b^2/|B|^2 of a uniform state with field along bhat: 1/W^2 + (v.bhat)^2."""
    return (1 - float(np.dot(v, v))) + float(np.dot(v, bhat))**2


def write_run(path, g, nproc, dt, nstep, theta, lk, sk, bk, info, cons_intvl, budget, header, phys=None):
    """phys: further entries of &physical_parameters (the dissipation of A3c), default none."""
    assert dt < dt_adv(g), (path, dt, dt_adv(g))
    C.write_case(path, nproc=nproc, header=header,
                 box=dict(nlx=g.nlx, nly=g.nly, nlz=g.nlz),
                 time=dict(dt=dt, nstep=nstep), phys=dict(dict(theta=theta), **(phys or {})),
                 sr_diag=dict(write_intvl_cons=cons_intvl, budget=budget), ic=('restart', {}))
    G.write_restart(os.path.join(path, 'ic'), g, lk, sk, bk)
    info = dict(info, grid=[g.nlx, g.nly, g.nlz], nproc=nproc, dt=dt, nstep=nstep)
    with open(os.path.join(path, 'case.json'), 'w') as f:
        json.dump(info, f, indent=1)
    return nstep*g.ntot


# ---------------------------------------------------------------- A1

def a1_states():
    """(name, theta, rho0, v0, B0): hot sigma0 = 10 at rest with an oblique field; W = 2 along (1,1,1) with
    b^2 = sigma0 w0 (hot and cold); W = 2 with B = 0."""
    bhat = np.array([1.0, 2.0, 3.0])/math.sqrt(14)
    v2 = math.sqrt(3)/2*np.ones(3)/math.sqrt(3)
    out = [('rest_hot', 1.0, 1.0, np.zeros(3), math.sqrt(10*R.enthalpy(1.0))*bhat)]
    for tag in ('hot', 'cold'):
        th = THETA[tag]
        out.append(('flow_' + tag, th, 1.0, v2, math.sqrt(10*R.enthalpy(th)/b2_factor(v2, bhat))*bhat))
    out.append(('flow_B0', 1.0, 1.0, v2, np.zeros(3)))
    return out


def gen_a1(out):
    runs = []
    dt, nstep = 0.05, 200
    for name, th, rho, v, B in a1_states():
        for gname, g, nproc in (('1d', G.Grid(N1D, 2, 2), 1), ('3d', G.Grid(16, 16, 16), 4)):
            lk, sk, bk = G.state_from_prim(g, th, rho, tuple(v), tuple(B))
            path = out / 'a1' / ('%s_%s' % (name, gname))
            info = dict(test='A1', case=path.name, theta=th, rho0=rho, v0=list(v), B0=list(B),
                        scales=scales(th, rho, v, B))
            cost = write_run(path, g, nproc, dt, nstep, th, lk, sk, bk, info, 0.0, True,
                             'A1 %s: uniform state, %d steps of dt = %g' % (path.name, nstep, dt))
            runs.append((cost, path))
    return runs


# ---------------------------------------------------------------- A2

def mode_select(theta, rho, v, B):
    """Eigenvalues (sorted) and eigenvectors along x of the comoving-bath system, with |A r - lam r|/|r|."""
    P = np.array([[rho], [v[0]], [v[1]], [v[2]], [B[1]], [B[2]]], dtype=float)
    M, N = R.jacobians(theta, P, B[0], 'comoving')
    A = np.linalg.solve(M[0], N[0])
    lam, r = np.linalg.eig(A)
    assert np.max(np.abs(lam.imag)) <= 1e-12*np.max(np.abs(lam)), lam
    order = np.argsort(lam.real)
    lam, r = lam.real[order], r[:, order]
    vec, res = [], []
    for k in range(6):
        x = r[:, k]
        x = x*np.exp(-1j*np.angle(x[np.argmax(np.abs(x))]))     # largest component real
        x = x.real
        vec.append(x)
        res.append(float(np.linalg.norm(A @ x - lam[k]*x)/np.linalg.norm(x)))
    return lam, vec, res


def a2_cases():
    """(name, theta, rho0, v0, B0, index of the mode in sorted lambda, label, analytic speed or None)."""
    cases = []
    for tag in ('hot', 'cold'):
        th = THETA[tag]
        h = R.enthalpy(th)
        for sig in (1, 10, 100):
            Bm = math.sqrt(sig*h)
            vA2 = R.alfven_speed2(sig)
            for ang in (30, 60, 90):
                a = math.radians(ang)
                B = np.array([math.cos(a), math.sin(a), 0.0])*Bm
                if ang == 90:
                    B[0] = 0.0
                slow, fast = R.magnetosonic_speeds(th, sig, a)
                modes = [(5, 'Fp', fast)] if ang == 90 else \
                        [(4, 'Ap', math.sqrt(vA2)*math.cos(a)), (5, 'Fp', fast), (3, 'Sp', slow)]
                for idx, lab, c in modes:
                    cases.append(('static_%s_s%d_a%d_%s' % (tag, sig, ang, lab), th, 1.0, np.zeros(3), B,
                                  idx, lab, c))
        # B0 // v0 // x, W0 = 2, comoving sigma = b^2/w0 = 10 (b^2 = B^2): relativistic composition
        v0 = math.sqrt(3)/2
        v = np.array([v0, 0.0, 0.0])
        B = np.array([math.sqrt(10*h), 0.0, 0.0])
        a, vA = math.sqrt(R.sound_speed2(th)), math.sqrt(R.alfven_speed2(10))
        comp = lambda u: (u + v0)/(1 + u*v0)                       # noqa: E731
        for lab, c in (('soundm', comp(-a)), ('soundp', comp(a)), ('alfvenm', comp(-vA)), ('alfvenp', comp(vA))):
            cases.append(('par_%s_%s' % (tag, lab), th, 1.0, v, B, None, lab, c))
        # v0 // (1,1,1), W0 = 2, B0 at 45 deg in the x-y plane, b^2 = 0.75 Bm^2 = 10 w0
        v = math.sqrt(3)/2*np.ones(3)/math.sqrt(3)
        bhat = np.array([1.0, 1.0, 0.0])/math.sqrt(2)
        B = math.sqrt(10*h/b2_factor(v, bhat))*bhat
        for idx in range(6):
            cases.append(('obl_%s_m%d' % (tag, idx), th, 1.0, v, B, idx, 'm%d' % idx, None))
    return cases


def gen_a2(out):
    runs = []
    for name, th, rho, v, B, idx, lab, c in a2_cases():
        lam, vec, res = mode_select(th, rho, v, B)
        if idx is None:                         # parallel case: the eigenvalue nearest to the composition
            idx = int(np.argmin(np.abs(lam - c)))
        if c is not None:
            assert abs(lam[idx] - c) <= 1e-12, (name, lam[idx], c)
        assert res[idx] <= RES_TOL, (name, res[idx])
        s = scales(th, rho, v, B)
        r = vec[idx]
        ps = np.array([rho, 1, 1, 1, s[2], s[2]])
        r = r/np.max(np.abs(r/ps))
        g = G.Grid(N1D, 2, 2)
        cx = np.cos(g.X)
        rho_x = rho + EPS*r[0]*cx
        v_x = tuple(v[i] + EPS*r[1 + i]*cx for i in range(3))
        B_x = (B[0] + 0*cx, B[1] + EPS*r[4]*cx, B[2] + EPS*r[5]*cx)
        lk, sk, bk = G.state_from_prim(g, th, rho_x, v_x, B_x)
        lm = float(lam[idx])
        t_end = PHASE/max(abs(lm), LAM_MIN)
        n0 = math.ceil(t_end/((g.Lx/g.nlx)/4))
        for k in (1, 2, 4):
            n = k*n0
            dt = t_end/n
            path = out / 'a2' / name / ('n%d' % k)
            info = dict(test='A2', case=name, run=path.name, theta=th, rho0=rho, v0=list(v), B0=list(B),
                        scales=s, mode=lab, index=idx, lam=lm, lam_all=list(map(float, lam)),
                        analytic=c, residual=res[idx], r=list(map(float, r)), eps=EPS, t_end=t_end, n0=n0)
            cost = write_run(path, g, 1, dt, n, th, lk, sk, bk, info, t_end/20, False,
                             'A2 %s: mode %s, lambda = %.17g, %d steps of dt = t_end/%d' % (name, lab, lm, n, n))
            runs.append((cost, path))
    return runs


# ---------------------------------------------------------------- A3

# Weights of L(u0), L(u1), L(u2) in a step of eSSPIFRK3 without dissipation (advance_common.F90):
# u1 = u0 + 2/3 dt L0, u2 = 2/3 u0 + 1/3 u1 + 4/9 dt L1, u^{n+1} = 37/64 u0 + 5/32 dt L0 + 27/64 u2 + 9/16 dt L2
# = u0 + dt (L0/4 + 3 L1/16 + 9 L2/16). stage_budget (advance.F90) sums the stage rates with the same weights.
B_RK = (0.25, 0.1875, 0.5625)


def helical_point(th, st, bath=True):
    """Right-hand side of the code restricted to the helical class, at x = 0.

    st = (D, Sx, Bx, a, b): D, Sx, Bx uniform, S+ = Sy + i Sz = a e^{ix}, B+ = By + i Bz = b e^{ix}. The recovery
    gives uniform rho, W, v_x and v+ = c e^{ix}, so q is uniform, every product has |k| <= 2 (no aliasing at
    N = 32, the 2/3 filter keeps k = 1), and the class is invariant:
        dD/dt = 0, dBx/dt = 0, dSx/dt = q W v_x,
        da/dt = -i (T^xy + i T^xz) + q W c,  db/dt = -i [(v_x By - Bx v_y) + i (v_x Bz - Bx v_z)],
    with q from the closure of advance.F90 (grad rho = 0, dD/dt = 0, R = -div T without q, dB/dt above).
    q = 0 when S+ and B+ are parallel (a/b real), which the exact wave keeps and a Runge-Kutta stage does not.
    bath = False drops q (for the dry run of the analysis). Returns (dst/dt, q W, q W v_x, En), En the energy
    density of energy_point (srmhd_recovery.F90)."""
    D, Sx, Bx, a, b = st
    S = (Sx, a.real, a.imag)
    B = (Bx, b.real, b.imag)
    r = R.recover(th, D, S, B)
    if not r['ok']:
        raise RuntimeError('recovery failed in the A3 prediction at %r' % (st,))
    rho, v, W = r['rho'], r['v'], r['W']
    F = R.flux_x(th, rho, v, B)
    t = complex(F[2], F[3])
    c = complex(v[1], v[2])
    bdot = -1j*complex(F[5], F[6])
    q = 0.0
    if bath:
        rD, rS, rB = R.drho_dU(th, rho, v, B, W=W)
        Rs = (0.0, (-1j*t).real, (-1j*t).imag)
        Bd = (0.0, bdot.real, bdot.imag)
        q = -th*W*(R.dot(rS, Rs) + R.dot(rB, Bd))/(1 + th*W*W*R.dot(v, rS))
    Z = R.enthalpy(th)*D*W
    B2, SB = R.dot(B, B), R.dot(S, B)
    En = Z - th*D/W + B2 - 0.5*(B2/(W*W) + SB*SB/(Z*Z))
    return (0.0, q*W*v[0], 0.0, -1j*t + q*W*c, bdot), q*W, q*W*v[0], En


def helical_state(lk, sk, bk):
    """(D, Sx, Bx, a, b) of a Fourier state in the helical class (f_k = FFT(f)/N, e^{ix} at kx index 1)."""
    return (math.exp(lk[0, 0, 0].real), float(sk[0][0, 0, 0].real), float(bk[0][0, 0, 0].real),
            complex(sk[1][1, 0, 0] + 1j*sk[2][1, 0, 0]), complex(bk[1][1, 0, 0] + 1j*bk[2][1, 0, 0]))


def helical_run(th, st0, dt, n, bath=True, damp=None):
    """n steps of eSSPIFRK3 of helical_point from st0, the prediction of an A3 run. Returns a dict, per unit
    volume: state = final (D, Sx, Bx, Re a, Im a, Re b, Im b); per step (rows of budget.dat) qW and qWvx = the
    stage values weighted with B_RK (columns 9 and 16; 17 and 18 are 0); per row of conservation.dat (n + 1,
    the state before each step and the final one) Sx and En (columns 5 and 8; 6 and 7 are 0).
    damp = (r_S, r_B): damping rates of the integrating factor at k = 1 (S+ and B+; D, Sx, Bx are at k = 0),
    in the form of eSSPIFRK1-3 (advance_common.F90, stage times 0, 2/3 dt, 2/3 dt). None: no dissipation (the
    arithmetic of A3, unchanged)."""
    st = tuple(st0)
    out = dict(qW=[], qWvx=[], Sx=[], En=[])
    if damp is not None:
        def ef(tau):
            return (1.0, 1.0, 1.0, math.exp(-damp[0]*tau), math.exp(-damp[1]*tau))
        e1, e3, e32 = ef(2/3*dt), ef(dt), ef(dt/3)
    for _ in range(n):
        k0, w0, wv0, e0 = helical_point(th, st, bath)
        if damp is None:
            u1 = tuple(x + 2/3*dt*y for x, y in zip(st, k0))
        else:
            u1 = tuple(e*(x + 2/3*dt*y) for e, x, y in zip(e1, st, k0))
        k1, w1, wv1, _ = helical_point(th, u1, bath)
        if damp is None:
            u2 = tuple(2/3*x + 1/3*y + 4/9*dt*z for x, y, z in zip(st, u1, k1))
        else:
            u2 = tuple(2/3*e*x + 1/3*y + 4/9*dt*z for e, x, y, z in zip(e1, st, u1, k1))
        k2, w2, wv2, _ = helical_point(th, u2, bath)
        out['Sx'].append(st[1])
        out['En'].append(e0)
        out['qW'].append(B_RK[0]*w0 + B_RK[1]*w1 + B_RK[2]*w2)
        out['qWvx'].append(B_RK[0]*wv0 + B_RK[1]*wv1 + B_RK[2]*wv2)
        if damp is None:
            st = tuple(37/64*x + 5/32*dt*y + 27/64*z + 9/16*dt*w for x, y, z, w in zip(st, k0, u2, k2))
        else:
            st = tuple(e*(37/64*x + 5/32*dt*y) + f*(27/64*z + 9/16*dt*w)
                       for e, f, x, y, z, w in zip(e3, e32, st, k0, u2, k2))
    out['Sx'].append(st[1])
    out['En'].append(helical_point(th, st, bath)[3])
    D, Sx, Bx, a, b = st
    out['state'] = [float(D), float(Sx), float(Bx), a.real, a.imag, b.real, b.imag]
    return out


def gen_a3(out):
    runs = []
    for tag in ('hot', 'cold'):
        th = THETA[tag]
        h = R.enthalpy(th)
        for sig in (1, 10, 100):
            B0 = math.sqrt(sig*h)
            for eta in (0.5, 1.0, 2.0):
                V = R.cp_alfven_speed(th, 1.0, B0, eta)
                assert V*eta < 1, (tag, sig, eta, V)
                g = G.Grid(N1D, 2, 2)
                rho_x, v_x, B_x = R.cp_alfven_fields(th, 1.0, B0, eta, g.X)
                lk, sk, bk = G.state_from_prim(g, th, rho_x, v_x, B_x)
                W0 = 1/math.sqrt(1 - (V*eta)**2)
                vmax = [0.0, V*eta, 0.0]
                Bmax = [B0, eta*B0, 0.0]
                s = scales(th, 1.0, np.array(vmax), np.array(Bmax))
                t_end = PHASE/V
                n0 = math.ceil(t_end/((g.Lx/g.nlx)/4))
                name = 'cp_%s_s%d_eta%g' % (tag, sig, eta)
                for k in (1, 2, 4):
                    n = k*n0
                    dt = t_end/n
                    path = out / 'a3' / name / ('n%d' % k)
                    info = dict(test='A3', case=name, run=path.name, theta=th, rho0=1.0, B0=B0, eta=eta,
                                sigma0=sig, V=V, W0=W0, scales=s, t_end=t_end, n0=n0)
                    cost = write_run(path, g, 1, dt, n, th, lk, sk, bk, info, 0.0, True,
                                     'A3 %s: CP Alfven wave, V = %.17g, %d steps of dt = t_end/%d'
                                     % (name, V, n, n))
                    with open(path / 'prediction.json', 'w') as f:
                        json.dump(helical_run(th, helical_state(lk, sk, bk), dt, n), f)
                    runs.append((cost, path))
    return runs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default=str(REPO / 'tests/SRMHD_COMP_ISOTH/runs/a1a3'))
    args = ap.parse_args()
    out = Path(args.out).resolve()
    if out.exists() and any(out.iterdir()):
        sys.exit('%s exists and is not empty' % out)
    runs = gen_a1(out) + gen_a2(out) + gen_a3(out)
    runs.sort(key=lambda x: -x[0])
    rel = [os.path.relpath(p, REPO) for _, p in runs]
    (out / 'cases.txt').write_text('\n'.join(rel) + '\n')
    steps = {}
    for cost, p in runs:
        t = os.path.relpath(p, out).split(os.sep)[0]
        steps.setdefault(t, [0, 0, 0])
        cj = json.load(open(p / 'case.json'))
        steps[t][0] += 1
        steps[t][1] += cj['nstep']
        steps[t][2] += cost
    for t, (n, s, c) in sorted(steps.items()):
        print('%s: %d runs, %d steps, %.3g cell-steps' % (t, n, s, c))
    print('%d runs in %s' % (len(runs), out / 'cases.txt'))


if __name__ == '__main__':
    main()
