#!/usr/bin/env python3
"""numpy copy of the discrete map of SRMHD_COMP_ISOTH in three dimensions (the predictions of A4 and A5).

The right-hand side, the time step and the diagnostics are copied from src/model/SRMHD_COMP_ISOTH:
    recover_point, drho_dU_point, energy_point, dE_dU_point      srmhd_recovery.F90
    get_nonlinear_terms (steps 1-9; closure filters 582-587)      advance.F90:366-665
    solve (eSSPIFRK3, filter after each stage, div_free after the step, monitors at the last step)
                                                                  advance.F90:106-235, advance_common.F90:25-51
    init_work_fields (the initial condition filtered once, kd2_max) advance.F90:246-355
    get_monitor_sums, stage_budget, write_budget, get_divb_err, div_free   advance.F90:837-1235
and the wavenumbers of grid.F90 (grid k with the Nyquist mode, k2_max = sum_d max k_d^2), dealias.F90 (2/3 mask)
and srmhd_util (derivative wavenumbers k_d with the Nyquist mode set to 0) through gen_ic.Grid.

Normalization and layout as gen_ic: real arrays (nlx, nlz, nly), Fourier arrays (nkx, nkz, nky) with
f_k = FFT(f)/(nlx nly nlz); a state u is an array (7, nkx, nkz, nky) of (ln D, Sx, Sy, Sz, Bx, By, Bz).
The recovery is the safeguarded Newton of recover_point with its convergence tests, vectorized; any failure
(no convergence, non-finite output, |v| >= 1) or a closure failure (den <= 0, q non-finite) raises MapError
instead of the abort of the code.

    m = Map(g, theta, dissip=hyper(g, c_h))
    out = m.run(u0, dt, nstep)       # out['u'], out['budget'] (rows of budget.dat), out['cons']
"""
import math

import numpy as np

EPS = np.finfo(float).eps
TINY = np.finfo(float).tiny
B_RK = (0.25, 0.1875, 0.5625)          # b_rk of advance.F90:70
NF = 7
ILND, ISX, IBX = 0, 1, 4


class MapError(RuntimeError):
    pass


def hyper(c_h, nexp=4):
    """Dissipation of the rule of A3c: nu_h = eta_h = lmd_h = c_h, exponents nexp, nu = eta = lmd = 0."""
    return dict(nu=0.0, eta=0.0, lmd=0.0, nu_h=c_h, eta_h=c_h, lmd_h=c_h,
                nu_h_exp=nexp, eta_h_exp=nexp, lmd_h_exp=nexp)


def recover(h, D, S, B, tol=1e-14, maxit=100):
    """recover_point vectorized: (rho, v, W, nit, ok) at every point."""
    hD = h*D
    B2 = B[0]*B[0] + B[1]*B[1] + B[2]*B[2]
    SB = S[0]*B[0] + S[1]*B[1] + S[2]*B[2]
    S2 = S[0]*S[0] + S[1]*S[1] + S[2]*S[2]
    pos = B2 > 0
    Bs = np.where(pos, B2, 1.0)
    cx = S[1]*B[2] - S[2]*B[1]
    cy = S[2]*B[0] - S[0]*B[2]
    cz = S[0]*B[1] - S[1]*B[0]
    sp2 = np.where(pos, SB*SB/Bs, 0.0)
    sn2 = np.where(pos, (cx*cx + cy*cy + cz*cz)/Bs, S2)
    lo = sp2/(hD*hD)
    hi = (sp2 + sn2)/(hD*hD)
    y = lo.copy()
    nit = np.zeros(D.shape, dtype=np.int64)
    conv = hi <= lo
    done = conv.copy()
    with np.errstate(divide='ignore', invalid='ignore'):
        for _ in range(maxit):
            act = ~done
            if not act.any():
                break
            Z = hD*np.sqrt(1.0 + y)
            t1 = y/(1.0 + y)
            t2 = sp2/(Z*Z)
            t3 = sn2/((Z + B2)*(Z + B2))
            g = t1 - t2 - t3
            dg = 1.0/((1.0 + y)*(1.0 + y)) + Z/(1.0 + y)*(sp2/(Z*Z*Z) + sn2/((Z + B2)*(Z + B2)*(Z + B2)))
            scale = t1 + t2 + t3
            res = np.where(scale > 0, np.abs(g)/np.where(scale > 0, scale, 1.0), 0.0)
            c1 = act & (res <= 4.0*EPS)
            conv |= c1
            done |= c1
            a2 = act & ~c1
            neg = g < 0
            lo = np.where(a2 & neg, np.maximum(lo, y), lo)
            hi = np.where(a2 & ~neg, np.minimum(hi, y), hi)
            yn = y - g/dg
            yn = np.where((yn >= lo) & (yn <= hi), yn, 0.5*(lo + hi))
            nit += a2
            dy = np.abs(yn - y)
            y = np.where(a2, yn, y)
            c2 = a2 & (dy <= tol*y)
            conv |= c2
            done |= c2
    W = np.sqrt(1.0 + y)
    Z = hD*W
    vB = SB/Z
    v = np.array([(S[i] + vB*B[i])/(Z + B2) for i in range(3)])
    rho = D/W
    ok = conv & np.isfinite(rho) & np.isfinite(W) & np.all(np.isfinite(v), axis=0)
    ok &= (v[0]*v[0] + v[1]*v[1] + v[2]*v[2]) < 1.0
    return rho, v, W, nit, ok


def drho_dU(h, rho, v, B, W):
    """drho_dU_point."""
    v2 = v[0]*v[0] + v[1]*v[1] + v[2]*v[2]
    vB = v[0]*B[0] + v[1]*B[1] + v[2]*B[2]
    B2 = B[0]*B[0] + B[1]*B[1] + B[2]*B[2]
    W2 = W*W
    D = rho*W
    Z = h*D*W
    fy = 0.5*((Z + B2)/(W2*W2) + (Z*v2 + vB*vB)/W2)
    c = rho/(2.0*W2*fy)
    dD = 1.0/W + c*(v2 + vB*vB/Z)*Z/D
    dS = np.array([-c*(v[i] + vB*B[i]/Z) for i in range(3)])
    dB = np.array([c*(2.0*v2*B[i] + vB*vB*B[i]/Z - vB*(2.0*Z + B2)*v[i]/Z) for i in range(3)])
    return dD, dS, dB


def energy(theta, D, S, B, W):
    """energy_point."""
    Z = (1 + 4*theta)*D*W
    B2 = B[0]*B[0] + B[1]*B[1] + B[2]*B[2]
    SB = S[0]*B[0] + S[1]*B[1] + S[2]*B[2]
    return Z - theta*D/W + B2 - 0.5*(B2/(W*W) + SB*SB/(Z*Z))


def dE_dU(theta, rho, v, B, W):
    """dE_dU_point."""
    h = 1 + 4*theta
    vB = v[0]*B[0] + v[1]*B[1] + v[2]*B[2]
    rD, rS, rB = drho_dU(h, rho, v, B, W)
    eD = h/W - theta*rD
    eS = np.array([v[i] - theta*rS[i] for i in range(3)])
    eB = np.array([B[i]/(W*W) + vB*v[i] - theta*rB[i] for i in range(3)])
    return eD, eS, eB


class Map:
    """The discrete map of the code on grid g (gen_ic.Grid) for temperature theta.

    dissip: dict of nu, nu_h, nu_h_exp, eta, eta_h, eta_h_exp, lmd, lmd_h, lmd_h_exp (missing: 0, exponent 4).
    filters: (filter_lnD, filter_mom, filter_mag), default (F, T, T) as params.F90."""

    NBGT = 8    # entries of stage_budget (srmhd_reg.RegMap adds 2)

    def __init__(self, g, theta, dissip=None, filters=(False, True, True), rec_tol=1e-14, rec_maxit=100):
        self.g = g
        self.theta = float(theta)
        self.h = 1 + 4*self.theta
        self.rec_tol, self.rec_maxit = rec_tol, rec_maxit
        d = dict(nu=0.0, nu_h=0.0, nu_h_exp=4, eta=0.0, eta_h=0.0, eta_h_exp=4, lmd=0.0, lmd_h=0.0, lmd_h_exp=4)
        d.update(dissip or {})
        self.dissip = d
        self.dcoef = [d['lmd']] + [d['nu']]*3 + [d['eta']]*3
        self.dcoef_h = [d['lmd_h']] + [d['nu_h']]*3 + [d['eta_h']]*3
        self.dcoef_exp = [int(d['lmd_h_exp'])] + [int(d['nu_h_exp'])]*3 + [int(d['eta_h_exp'])]*3
        self.dissip_on = any(abs(c) > 0 for c in self.dcoef + self.dcoef_h)
        self.filt_on = [filters[0]] + [filters[1]]*3 + [filters[2]]*3
        self.filters = tuple(filters)
        shape = (g.nkx, g.nkz, g.nky)
        one = np.ones(shape)
        self.mask = g.mask*one
        self.lfilt = self.mask if filters[0] else one
        self.mfilt = self.mask if filters[1] else one
        self.bfilt = self.mask if filters[2] else one

        def kd(k, ik, n):
            return np.where(np.abs(ik) == n//2, 0.0, k.ravel()).reshape(k.shape)
        self.kxd = kd(g.kx, g.ikx, g.nlx)
        self.kyd = kd(g.ky, g.iky, g.nly)
        self.kzd = kd(g.kz, g.ikz, g.nlz)
        self.kx, self.ky, self.kz = g.kx*one, g.ky*one, g.kz*one
        self.k2_max = float(np.max(np.abs(g.kx))**2 + np.max(np.abs(g.ky))**2 + np.max(np.abs(g.kz))**2)
        k2r = (self.kx**2 + self.ky**2 + self.kz**2)/self.k2_max
        self.rate = np.array([self.dcoef[n]*k2r + self.dcoef_h[n]*k2r**self.dcoef_exp[n] for n in range(NF)])
        kept = self.mfilt > 0
        self.kd2_max = float(sum(np.max((k*one)[kept]**2) for k in (self.kxd, self.kyd, self.kzd)))
        self.dV = g.dV

    # ---------------------------------------------------------------- state operations

    def filter_state(self, u):
        """apply_filter."""
        u = u.copy()
        for n in range(NF):
            if self.filt_on[n]:
                u[n] = u[n]*self.mask
        return u

    def div_free(self, u):
        """div_free on (Bx, By, Bz) with the grid k and k2inv (0 at k = 0)."""
        u = u.copy()
        k2 = self.kx**2 + self.ky**2 + self.kz**2
        k2inv = np.where(k2 > 0, 1.0/np.where(k2 > 0, k2, 1.0), 0.0)
        nb = -1j*(self.kx*u[4] + self.ky*u[5] + self.kz*u[6])*k2inv
        u[4] = u[4] - 1j*self.kx*nb
        u[5] = u[5] - 1j*self.ky*nb
        u[6] = u[6] - 1j*self.kz*nb
        return u

    def state(self, lk, sk, bk):
        return np.array([lk] + list(sk) + list(bk))

    def real(self, u):
        return np.array([self.g.ifft(u[n]) for n in range(NF)])

    # ---------------------------------------------------------------- right-hand side

    def prim(self, u):
        """Steps 1-2: real fields and the recovery."""
        w = self.real(u)
        D = np.exp(w[0])
        S, B = w[1:4], w[4:7]
        rho, v, W, nit, ok = recover(self.h, D, S, B, self.rec_tol, self.rec_maxit)
        if not ok.all():
            raise MapError('recovery failed at %d points' % int((~ok).sum()))
        return dict(u=u, w=w, D=D, S=S, B=B, rho=rho, v=v, W=W, nit=nit)

    def rhs(self, p):
        """Steps 6-9 of get_nonlinear_terms at the primitives p: exp_terms (unfiltered), int qW, int qWv."""
        g, th, h = self.g, self.theta, self.h
        D, rho, v, W, B = p['D'], p['rho'], p['v'], p['W'], p['B']
        Z = h*D*W
        E = (B[1]*v[2] - B[2]*v[1], B[2]*v[0] - B[0]*v[2], B[0]*v[1] - B[1]*v[0])
        pt = th*rho + 0.5*(E[0]**2 + E[1]**2 + E[2]**2 + B[0]**2 + B[1]**2 + B[2]**2)
        F = g.fft
        T = {}
        for i in range(3):
            for j in range(i, 3):
                T[i, j] = F(Z*v[i]*v[j] - E[i]*E[j] - B[i]*B[j] + (pt if i == j else 0.0))
                T[j, i] = T[i, j]
        Ek = [F(e) for e in E]
        kd = (self.kxd, self.kyd, self.kzd)
        nlS = [-1j*(kd[0]*T[i, 0] + kd[1]*T[i, 1] + kd[2]*T[i, 2]) for i in range(3)]
        nlB = [-1j*(kd[1]*Ek[2] - kd[2]*Ek[1]), -1j*(kd[2]*Ek[0] - kd[0]*Ek[2]), -1j*(kd[0]*Ek[1] - kd[1]*Ek[0])]
        Dv = [F(D*v[i]) for i in range(3)]
        rk = F(rho)
        Fi = g.ifft
        ddv = Fi(1j*(kd[0]*Dv[0] + kd[1]*Dv[1] + kd[2]*Dv[2])*self.lfilt)
        gr = [Fi(1j*kd[i]*rk*self.mfilt) for i in range(3)]
        Rr = [Fi(a*self.mfilt) for a in nlS]
        Bd = [Fi(a*self.bfilt) for a in nlB]
        rD, rS, rB = drho_dU(h, rho, v, B, W)
        num = (-rD*ddv + rS[0]*Rr[0] + rS[1]*Rr[1] + rS[2]*Rr[2] + rB[0]*Bd[0] + rB[1]*Bd[1] + rB[2]*Bd[2]
               + v[0]*gr[0] + v[1]*gr[1] + v[2]*gr[2])
        den = 1.0 + th*W*W*(v[0]*rS[0] + v[1]*rS[1] + v[2]*rS[2])
        q = -th*W*num/den
        if not ((den > 0).all() and np.isfinite(q).all()):
            raise MapError('closure failed')
        qWv = [q*W*v[i] for i in range(3)]
        exp_terms = np.array([F(-ddv/D)] + [nlS[i] + F(qWv[i]) for i in range(3)] + nlB)
        return dict(exp=exp_terms, qW=float(np.sum(q*W))*self.dV,
                    qWv=np.array([float(np.sum(a)) for a in qWv])*self.dV, q=q)

    # ---------------------------------------------------------------- diagnostics

    def monitors(self, p):
        """get_monitor_sums and get_divb_err at the primitives p: the 25 values of columns 3, 5-27 of
        conservation.dat (column 4 needs M0), as a dict."""
        th, h, dV = self.theta, self.h, self.dV
        D, W, rho, v, S, B = p['D'], p['W'], p['rho'], p['v'], p['S'], p['B']
        v2 = v[0]**2 + v[1]**2 + v[2]**2
        B2 = B[0]**2 + B[1]**2 + B[2]**2
        vB = v[0]*B[0] + v[1]*B[1] + v[2]*B[2]
        ncell = self.g.ntot
        sB = [float(np.sum(B[i])) for i in range(3)]
        m = dict(M=float(np.sum(D))*dV, P=np.array([float(np.sum(S[i])) for i in range(3)])*dV,
                 E=float(np.sum(energy(th, D, S, B, W)))*dV,
                 Efl=float(np.sum(D*(h*W - 1.0 - th/W)))*dV,
                 EE=float(np.sum(0.5*(B2*v2 - vB*vB)))*dV, EB=float(np.sum(0.5*B2))*dV,
                 EBm=0.5*dV*(sB[0]**2 + sB[1]**2 + sB[2]**2)/ncell,
                 rho=float(np.sum(rho))*dV, b2=float(np.sum(B2/(W*W) + vB*vB))*dV,
                 v2=float(np.sum(v2))*dV, u2=float(np.sum(W*W*v2))*dV,
                 rho_min=float(rho.min()), rho_max=float(rho.max()), D_min=float(D.min()), D_max=float(D.max()),
                 W_max=float(W.max()), v_max=float(np.sqrt(v2).max()),
                 nit_max=float(p['nit'].max()), nit_mean=float(np.sum(p['nit']))/ncell)
        m['EdB'] = m['EB'] - m['EBm']
        u = p['u']
        gd = self.g.ifft(1j*(self.kxd*u[4] + self.kyd*u[5] + self.kzd*u[6])*self.bfilt)
        kn = math.sqrt(max(self.kd2_max, TINY))
        m['divb_rms'] = math.sqrt(float(np.sum(gd**2))/max(float(np.sum(B2)), TINY))/kn
        m['divb_max'] = float(np.max(np.abs(gd)))/max(math.sqrt(float(np.max(B2))), TINY)/kn
        return m

    def cons_row(self, tt, dt, m, M0):
        """One row of conservation.dat (27 columns)."""
        return [tt, dt, m['M'], (m['M'] - M0)/M0, *m['P'], m['E'], m['Efl'], m['EE'], m['EB'], m['EBm'], m['EdB'],
                m['rho'], m['b2'], m['v2'], m['u2'], m['rho_min'], m['rho_max'], m['D_min'], m['D_max'],
                m['W_max'], m['v_max'], m['nit_max'], m['nit_mean'], m['divb_rms'], m['divb_max']]

    def stage_budget(self, p, r):
        """stage_budget: (dM/dt_N, dM/dt_diss, eps_N, int qW, eps_diss, int qWv (3))."""
        g = self.g
        gr = np.array([g.ifft((self.mask if self.filt_on[n] else 1.0)*r['exp'][n]) for n in range(NF)])
        D, W, rho, v, B = p['D'], p['W'], p['rho'], p['v'], p['B']
        eD, eS, eB = dE_dU(self.theta, rho, v, B, W)

        def eps(f):
            return float(np.sum(D*eD*f[0] + eS[0]*f[1] + eS[1]*f[2] + eS[2]*f[3]
                                + eB[0]*f[4] + eB[1]*f[5] + eB[2]*f[6]))
        sm = [float(np.sum(D*gr[0])), 0.0, eps(gr), 0.0]
        if self.dissip_on:
            fr = np.array([g.ifft(-self.rate[n]*p['u'][n]) for n in range(NF)])
            sm[1] = float(np.sum(D*fr[0]))
            sm[3] = eps(fr)
        sm = [s*self.dV for s in sm]
        return np.array([sm[0], sm[1], sm[2], r['qW'], sm[3], *r['qWv']])

    @staticmethod
    def budget_row(t, dt, m0, m1, bgt):
        """write_budget: one row of budget.dat (20 columns) from the monitors at both ends of the step."""
        dMa = (m1['M'] - m0['M'])/dt
        dEa = (m1['E'] - m0['E'])/dt
        dPa = (m1['P'] - m0['P'])/dt
        return [t, dt, dMa, bgt[0], bgt[1], dMa - bgt[0] - bgt[1], dEa, bgt[2], bgt[3], bgt[2] - bgt[3], bgt[4],
                dEa - bgt[2] - bgt[4], *dPa, *bgt[5:8], m0['E'], m1['E']]

    # ---------------------------------------------------------------- time step

    def step(self, p0, tsc, dt, budget=True):
        """One step of solve from the primitives p0 of u0 (stage 1). Returns (unew, bgt)."""
        u0 = p0['u']
        r0 = self.rhs(p0)
        bgt = np.zeros(self.NBGT)
        if budget:
            bgt = bgt + B_RK[0]*self.stage_budget(p0, r0)
        i0 = -self.rate*tsc
        i1 = -self.rate*(tsc + 2.0/3.0*dt)
        i3 = -self.rate*(tsc + dt)
        u1 = np.exp(i1 - i0)*(u0 + 2.0/3.0*dt*r0['exp'])
        u1 = self.filter_state(u1)
        p1 = self.prim(u1)
        r1 = self.rhs(p1)
        if budget:
            bgt = bgt + B_RK[1]*self.stage_budget(p1, r1)
        u2 = 2.0/3.0*np.exp(i1 - i0)*u0 + 1.0/3.0*u1 + 4.0/9.0*dt*r1['exp']
        u2 = self.filter_state(u2)
        p2 = self.prim(u2)
        r2 = self.rhs(p2)
        if budget:
            bgt = bgt + B_RK[2]*self.stage_budget(p2, r2)
        unew = (np.exp(i3 - i0)*(37.0/64.0*u0 + 5.0/32.0*dt*r0['exp'])
                + np.exp(i3 - i1)*(27.0/64.0*u2 + 9.0/16.0*dt*r2['exp']))
        unew = self.filter_state(unew)
        return self.div_free(unew), bgt

    def run(self, u0, dt, nstep, tt=0.0, tsc=0.0, budget=True, keep=None):
        """nstep steps from u0 as a run of the code (initial condition filtered once). Returns a dict: u (final
        state), budget (nstep rows of budget.dat), cons (nstep + 1 rows of conservation.dat, one per step and the
        final state; the code writes a subset of them when write_intvl_cons > 0), kept (states at the step
        numbers in keep, before the step), t (final tt)."""
        u = self.filter_state(np.asarray(u0, dtype=complex))
        rows_b, rows_c, kept = [], [], {}
        keep = set(keep or ())
        prev = None
        M0 = None
        for istep in range(nstep + 1):
            if istep in keep:
                kept[istep] = u.copy()
            p = self.prim(u)
            m = self.monitors(p)
            if M0 is None:
                M0 = m['M']
            if prev is not None and budget:
                rows_b.append(self.budget_row(prev[0], dt, prev[1], m, prev[2]))
            rows_c.append(self.cons_row(tt, dt, m, M0))
            if istep == nstep:
                break
            unew, bgt = self.step(p, tsc, dt, budget)
            prev = (tt, m, bgt)
            u = unew
            tt = tt + dt
            tsc = tsc + dt
        return dict(u=u, budget=np.array(rows_b), cons=np.array(rows_c), kept=kept, t=tt)


# ---------------------------------------------------------------- spectra of a state

def shell_inf(g):
    """|k|_inf in units of the box wavenumber (integer) on the Fourier grid (lx = ly = lz = 1)."""
    return np.maximum(np.maximum(np.abs(g.ikx).reshape(-1, 1, 1), np.abs(g.ikz).reshape(1, -1, 1)),
                      g.iky.reshape(1, 1, -1))


def hermitian_weight(g):
    """Weight of each stored coefficient in Parseval's sum over the full grid (y is the r2c direction)."""
    w = np.full((g.nkx, g.nkz, g.nky), 2.0)
    w[:, :, 0] = 1.0
    if g.nly % 2 == 0:
        w[:, :, -1] = 1.0
    return w


def layer_energy(g, u, scales):
    """sum over the fields of |u_n/s_n|^2 per layer |k|_inf = 0, 1, ... (Parseval weights), the 7 fields scaled
    by scales = (s_lnD, s_S, s_B)."""
    s = [scales[0]] + [scales[1]]*3 + [scales[2]]*3
    e = sum(np.abs(u[n]/s[n])**2 for n in range(NF))*hermitian_weight(g)
    kinf = shell_inf(g)
    return np.bincount(kinf.ravel(), weights=e.ravel())
