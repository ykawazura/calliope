#!/usr/bin/env python3
"""numpy copy of the discrete map of MHD_COMP_ISOTH for A4b of SRMHD_COMP_ISOTH (the non-relativistic limit).

Only the path of A4b is copied: C_shock = svv_eps0 = C_eta = 0 (no shock viscosity, no SVV, no shock
resistivity), formulation 'C', mass_correction = F, filters (filter_lnrho, filter_mom, filter_mag) = (F, T, T),
hyperdissipation in the integrating factor. From src/model/MHD_COMP_ISOTH/advance.F90:
    continuity  N(ln rho) = F(-F^-1(i k_d . m_k mfilt)/rho)
    momentum    N(m_i)    = -i k_d,j F(rho u_i u_j - B_i B_j + ptot delta_ij),  ptot = beta0/2 rho + B^2/2
    induction   N(B)      = -i k_d x F(B x u)
    eSSPIFRK3 with apply_filter after each stage, div_free after the step, the initial condition filtered once,
    integrating factor exp(-(coeff k^2/k2_max + coeff_h (k^2/k2_max)^nexp) t) with
    ln rho <- (lmd, lmd_h), m <- (nu, nu_h), B <- (eta, eta_h),
    dt_adv = cfl/sum_d max(|u_d| + c_f,d)/dl_d with c_f,d^2 = (a + va2 + sqrt((a + va2)^2 - 4 a B_d^2/rho))/2,
    a = beta0/2, va2 = |B|^2/rho (advance.F90:786-797, 855-880; dt_visc is infinite on this path).
The time stepper, the filters, div_free and the wavenumbers are those of srmhd_rhs3d.Map, which match the parent
(the same grid.F90 and dealias.F90; k_d of the parent zero the Nyquist mode as srmhd_util does).

The parent gen_ic.py and isoth_case.py (tests/MHD_COMP_ISOTH/stages) are loaded under the names PG and PC,
since the name gen_ic is taken by the module of SRMHD_COMP_ISOTH.

    python3 isoth_rhs3d.py         # self-check (about 10 s)
"""
import importlib.util
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
PARENT = REPO / 'tests' / 'MHD_COMP_ISOTH' / 'stages'
sys.path.insert(0, str(HERE))
import gen_ic as G            # noqa: E402
import srmhd_rhs3d as S3      # noqa: E402


def _load(name, alias):
    spec = importlib.util.spec_from_file_location(alias, PARENT / (name + '.py'))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


PG = _load('gen_ic', 'isoth_gen_ic')        # parent gen_ic: write_restart, read_restart, state_from_real
PC = _load('isoth_case', 'isoth_case')      # parent isoth_case: write_case


class ParentMap(S3.Map):
    """The map of MHD_COMP_ISOTH on the path above; a state u is (ln rho, mx, my, mz, Bx, By, Bz) in Fourier."""

    def __init__(self, g, cs2va2, dissip, filters=(False, True, True)):
        super().__init__(g, 0.0, dissip, filters)
        self.cs2va2 = float(cs2va2)
        self.dl = (g.Lx/g.nlx, g.Ly/g.nly, g.Lz/g.nlz)

    def prim(self, u):
        w = self.real(u)
        rho = np.exp(w[0])
        m, B = w[1:4], w[4:7]
        return dict(u=u, w=w, rho=rho, v=m/rho, B=B)

    def rhs(self, p):
        g, u = self.g, p['u']
        rho, v, B = p['rho'], p['v'], p['B']
        F, Fi = g.fft, g.ifft
        kd = (self.kxd, self.kyd, self.kzd)
        ds = Fi(1j*(kd[0]*u[1] + kd[1]*u[2] + kd[2]*u[3])*self.mfilt)
        ptot = self.cs2va2*rho + 0.5*(B[0]**2 + B[1]**2 + B[2]**2)
        T = {}
        for i in range(3):
            for j in range(i, 3):
                T[i, j] = F(rho*v[i]*v[j] - B[i]*B[j] + (ptot if i == j else 0.0))
                T[j, i] = T[i, j]
        E = (B[1]*v[2] - B[2]*v[1], B[2]*v[0] - B[0]*v[2], B[0]*v[1] - B[1]*v[0])
        Ek = [F(e) for e in E]
        nlS = [-1j*(kd[0]*T[i, 0] + kd[1]*T[i, 1] + kd[2]*T[i, 2]) for i in range(3)]
        nlB = [-1j*(kd[1]*Ek[2] - kd[2]*Ek[1]), -1j*(kd[2]*Ek[0] - kd[0]*Ek[2]), -1j*(kd[0]*Ek[1] - kd[1]*Ek[0])]
        return dict(exp=np.array([F(-ds/rho)] + nlS + nlB))

    def speeds(self, p):
        """max(|u_d| + c_f,d) for d = x, y, z (columns 5-7 of cfl.dat)."""
        rho, v, B = p['rho'], p['v'], p['B']
        a = self.cs2va2
        va2 = (B[0]**2 + B[1]**2 + B[2]**2)/rho
        out = []
        for d in range(3):
            cf2 = 0.5*(a + va2 + np.sqrt(np.maximum(0.0, (a + va2)**2 - 4*a*B[d]**2/rho)))
            out.append(float((np.abs(v[d]) + np.sqrt(cf2)).max()))
        return np.array(out)

    def dt_adv(self, p, cfl=0.5):
        return cfl/sum(s/dl for s, dl in zip(self.speeds(p), self.dl))

    def run(self, u0, dt, nstep, keep=None):
        """nstep steps from u0 (filtered once, as init). Returns u (final state), dt_adv (nstep + 1 values, at the
        start of each step and at the end), speeds (first and last, columns 5-7 of cfl.dat), kept."""
        u = self.filter_state(np.asarray(u0, dtype=complex))
        keep = set(keep or ())
        dts, kept, sp = [], {}, []
        for istep in range(nstep + 1):
            if istep in keep:
                kept[istep] = u.copy()
            p = self.prim(u)
            dts.append(self.dt_adv(p))
            if istep in (0, nstep):
                sp.append(self.speeds(p))
            if istep == nstep:
                break
            u, _ = self.step(p, 0.0, dt, budget=False)
        return dict(u=u, dt_adv=np.array(dts), speeds=np.array(sp), kept=kept)


def hat_ic(g):
    """Primitive fields of A4b in hat units: ln rho, u, B with |k_d| <= 1 (B = (1, 1, 1)/sqrt(3) + curl A)."""
    X, Y, Z = g.X, g.Y, g.Z
    lnr = 0.3*np.cos(X + Y + 0.2) + 0.2*np.sin(Y - Z + 0.5)
    v = (0.3*np.sin(Y + 0.1) + 0.2*np.cos(X - Z), 0.25*np.sin(Z + 0.7) + 0.15*np.cos(X + Y + Z),
         0.3*np.cos(X + 0.4) - 0.1*np.sin(Y + Z))
    b0 = np.ones(3)/math.sqrt(3)
    Ak = [g.fft(0.3*np.cos(Y + Z + 0.3)), g.fft(0.3*np.sin(X - Z + 1.1)), g.fft(0.3*np.cos(X + Y + 0.6))]
    k = (g.kx, g.ky, g.kz)
    curl = [g.ifft(1j*(k[1]*Ak[2] - k[2]*Ak[1])), g.ifft(1j*(k[2]*Ak[0] - k[0]*Ak[2])),
            g.ifft(1j*(k[0]*Ak[1] - k[1]*Ak[0]))]
    return lnr, v, tuple(b0[i] + curl[i] for i in range(3))


def prim_diff(g, psr, ppa, eps):
    """Delta of A4b: max over the grid of |ln rho_SR - ln rho_P|, |v_SR/eps - u_P|, |B_SR/eps - B_P|."""
    d = [float(np.abs(np.log(psr['rho']) - np.log(ppa['rho'])).max()),
         max(float(np.abs(psr['v'][i]/eps - ppa['v'][i]).max()) for i in range(3)),
         max(float(np.abs(psr['B'][i]/eps - ppa['B'][i]).max()) for i in range(3))]
    return max(d), d


# ---------------------------------------------------------------- self-check

def _check():
    ok = True

    def rep(name, val, tol):
        nonlocal ok
        good = val <= tol
        ok = ok and good
        print('%-58s %.3e  (<= %.0e)  %s' % (name, val, tol, 'OK' if good else 'FAIL'))

    # 1. the parent Grid is the SR Grid
    g = G.Grid(16, 16, 16)
    gp = PG.Grid(16, 16, 16)
    d = max(float(np.abs(getattr(g, a) - getattr(gp, a)).max())
            for a in ('kx', 'ky', 'kz', 'mask', 'X', 'Y', 'Z'))
    rep('parent Grid = SR Grid (k, mask, X)', d, 0.0)
    m = ParentMap(g, 0.5, S3.hyper(1.0))
    d = max(float(np.abs(a - b).max()) for a, b in ((m.kxd, gp.kxd), (m.kyd, gp.kyd), (m.kzd, gp.kzd)))
    rep('ParentMap k_d = parent Grid k_d', d, 0.0)

    # 2. a uniform state stays fixed, and dt_adv is the formula
    a, rho0, u0, B0 = 0.5, 1.3, np.array([0.1, -0.2, 0.15]), np.array([0.3, 0.4, -0.5])
    one = np.ones(g.X.shape)
    lk, mk, bk = PG.state_from_real(g, math.log(rho0)*one, tuple(c*one for c in u0), tuple(c*one for c in B0))
    U = m.state(lk, mk, bk)
    out = m.run(U, 0.01, 3)
    rep('uniform state after 3 steps, max|dU|', float(np.abs(out['u'] - U).max()), 1e-14)
    va2 = (B0**2).sum()/rho0
    cf = [math.sqrt(0.5*(a + va2 + math.sqrt((a + va2)**2 - 4*a*B0[d]**2/rho0))) for d in range(3)]
    dt_ex = 0.5/sum((abs(u0[d]) + cf[d])/(2*math.pi/16) for d in range(3))
    rep('uniform dt_adv / formula - 1', abs(out['dt_adv'][0]/dt_ex - 1), 1e-14)

    # 3. the right-hand side is the eps -> 0 limit of the SR one: N_SR(ln D)/eps, N_SR(S)/eps^2, N_SR(B)/eps^2
    g = G.Grid(32, 32, 32)
    lnr, vh, Bh = hat_ic(g)
    rho = np.exp(lnr)
    th_hat = 0.5
    mp = ParentMap(g, th_hat, None)
    rp = mp.rhs(mp.prim(mp.state(*PG.state_from_real(g, lnr, vh, Bh))))['exp']
    for eps in (1e-2, 1e-3):
        msr = S3.Map(g, eps**2*th_hat, None)
        lk, sk, bk = G.state_from_prim(g, eps**2*th_hat, rho, tuple(eps*c for c in vh), tuple(eps*c for c in Bh))
        rs = msr.rhs(msr.prim(msr.state(lk, sk, bk)))['exp']
        sc = np.array([eps] + [eps**2]*6)[:, None, None, None]
        rel = [float(np.abs(rs[s]/sc[s] - rp[s]).max()/np.abs(rp[s]).max()) for s in (slice(0, 1), slice(1, 4),
                                                                                       slice(4, 7))]
        print('  eps %.0e: relative difference ln rho %.2e, m %.2e, B %.2e' % (eps, *rel))
        if eps == 1e-3:
            rep('rhs: SR at eps = 1e-3 vs parent (relative, max of 3)', max(rel), 1e-4)
    return ok


if __name__ == '__main__':
    sys.exit(0 if _check() else 1)
