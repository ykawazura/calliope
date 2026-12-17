#!/usr/bin/env python3
"""Linear stability of the circularly polarized (CP) Alfven wave of A3 under the 2/3 mask of the code: the
truncation instability at the cutoff, its growth rate for the time scheme of the code, the eigenvector that
seeds it (A3b), and the hyperdissipation that removes it (the rule for A4-A6, checked by A3c).

    python3 cutoff.py          prints the cutoff growth rates of the 18 A3 cases at N = 32, 64, 128
    python3 cutoff.py --closure-filter     the same with the closure filters of the code (see below)

Model (moved from the scratch analysis of 2026-12-02, which matched the growth measured in the six failing A3
runs to 1e-3). Wave frame xi = x - V t; reference quasi-linear form P_t = -M^{-1} N P_x (ref/srmhd_ref.py,
comoving bath) in the primitives P = (rho, vx, vy, vz, By, Bz). The background P0(xi) rotates (vy, vz) and
(By, Bz) about x. A perturbation dP = Rot(xi) dQ e^{ik xi} obeys dQ_t = L(k) dQ, L(k) = A + Bm (Gm + ik).
In the evolved variables Y = (ln D, Sx, Sy, Sz, By, Bz) and the circular basis C = (ln D, Sx, S+, S-, B+, B-)
(S+- = Sy +- i Sz), block k has the lab wavenumbers m = (k, k, k+1, k-1, k+1, k-1). The mask of the code
removes S and B at |m| > kmax (filter_mom = filter_mag = T) and keeps ln D (filter_lnD = F); it acts as a
projection of the state and of the right-hand side. Intermediate quantities are not masked in the model.

Lab frame: the Fourier coefficient of component j is c_j = q_j e^{-i m_j V t} (q the wave-frame amplitude), so
c' = L_lab(t) c, L_lab(t) = D(t) L_C D(t)^{-1} - i M V, D(t) = diag(e^{-i m V t}), M = diag(m). One step of
eSSPIFRK3 (stage times 0, 2/3 dt, 2/3 dt; integrating factor for the damping rates r_j) gives Phi_lab, and
c(n dt) = D(n dt) (D(dt)^{-1} Phi_lab)^n c(0). The discrete growth rate is ln|mu|/dt, mu the largest
eigenvalue of Phi_hat = D(dt)^{-1} Phi_lab; it tends to the semi-discrete rate max Re eig(L_C) as dt -> 0.

Closure filters (closure_filter=True, default False; added 2026-12-03 after A3b(ii), job 523254). The code filters
the inputs of the closure of q (advance.F90:582-587): R = -div T and grad rho with the filter of S, Bdot with that
of B, and div(D v) not (filter_lnD = F). In block kmax this zeroes R_+ and Bdot_+ at kmax + 1, which the model
above keeps and couples into q at kmax through the background. The effect scales with Theta: the measured cutoff
rate of hot, sigma0 = 10, eta = 1 was 15% (N = 32) and 10% (N = 64) below the model, cold within 7.6e-4. With
closure_filter=True, the blocks k >= kmax (the only ones with a component or a closure input beyond kmax) are taken
from code_block, the right-hand side of the code copied to numpy and linearized by central differences; the
blocks k <= kmax - 1 are those of the model. The default path is the model used for the A3b predictions.
"""
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'ref'))
import gen_ic as G            # noqa: E402
import srmhd_ref as R         # noqa: E402

THETA = {'hot': 1.0, 'cold': 0.01}
A3_CASES = [(tag, sig, eta) for tag in ('hot', 'cold') for sig in (1, 10, 100) for eta in (0.5, 1.0, 2.0)]
# the six A3 cases that failed on the cutoff instability (2026-12-03)
A3_FAILED = [('cold', 100, 0.5), ('cold', 10, 0.5), ('cold', 10, 1.0),
             ('cold', 1, 0.5), ('cold', 1, 1.0), ('cold', 1, 2.0)]
ALPHA = 1.0                    # rule: damping rate alpha k_c at |k| = k_c
NEXP = 4                       # rule: rate ~ (k^2/k2_max)^NEXP

Gm = np.zeros((6, 6))
Gm[2, 3], Gm[3, 2], Gm[4, 5], Gm[5, 4] = -1, 1, -1, 1
Tc = np.zeros((6, 6), complex)
Tc[0, 0] = Tc[1, 1] = 1
Tc[2, 2], Tc[2, 3] = 1, 1j
Tc[3, 2], Tc[3, 3] = 1, -1j
Tc[4, 4], Tc[4, 5] = 1, 1j
Tc[5, 4], Tc[5, 5] = 1, -1j
NAMES = ('lnD', 'Sx', 'S+', 'S-', 'B+', 'B-')
FILTERED = (False, True, True, True, True, True)


def case_name(tag, sig, eta):
    return 'cp_%s_s%d_eta%g' % (tag, sig, eta)


def _f(P, Px, th, B0, V):
    M, N = R.jacobians(th, P[:, None], B0, 'comoving')
    return -np.linalg.solve(M[0], (N[0] - V*M[0]) @ Px)


def _Y(P, th, B0):
    D, S, _ = R.prim_to_cons(th, P[0], P[1:4], np.array([B0, P[4], P[5]]), np.sqrt)
    return np.array([np.log(D), S[0], S[1], S[2], P[4], P[5]])


def _jac(fun, P0):
    cols = []
    for j in range(6):
        h = 1e-7*max(1.0, abs(P0[j]))
        p, m = P0.copy(), P0.copy()
        p[j] += h
        m[j] -= h
        cols.append((fun(p) - fun(m))/(2*h))
    return np.array(cols).T


class Wave:
    """The CP wave of A3 (rho0 = 1, B0 = sqrt(sigma0 h), amplitude eta) and its linear operator."""

    def __init__(self, tag, sig, eta):
        self.tag, self.sig, self.eta = tag, sig, eta
        self.name = case_name(tag, sig, eta)
        th = self.theta = THETA[tag]
        B0 = self.B0 = math.sqrt(sig*R.enthalpy(th))
        V = self.V = R.cp_alfven_speed(th, 1.0, B0, eta)
        rho, v, B = R.cp_alfven_fields(th, 1.0, B0, eta, np.array([0.0]))
        P0 = np.array([rho[0], v[0][0], v[1][0], v[2][0], B[1][0], B[2][0]])
        Px0 = Gm @ P0
        self.residual = float(np.max(np.abs(_f(P0, Px0, th, B0, V))))
        A = _jac(lambda p: _f(p, Px0, th, B0, V), P0)
        M, N = R.jacobians(th, P0[:, None], B0, 'comoving')
        Bm = -np.linalg.solve(M[0], N[0] - V*M[0])
        J = _jac(lambda p: _Y(p, th, B0), P0)
        self._T = Tc @ J            # P -> C
        self._Ti = np.linalg.inv(J) @ np.linalg.inv(Tc)
        self._A, self._Bm = A, Bm

    def block(self, k, kmax):
        """Masked block k in the circular basis: (L restricted to the kept components, their lab wavenumbers,
        their indices in C)."""
        L = self._T @ (self._A + self._Bm @ (Gm + 1j*k*np.eye(6))) @ self._Ti
        m = np.array([k, k, k + 1, k - 1, k + 1, k - 1])
        keep = [i for i in range(6) if not (FILTERED[i] and abs(m[i]) > kmax)]
        return L[np.ix_(keep, keep)], m[keep], keep


def kmax_of(g):
    """Largest kept |k_x| of the 2/3 mask of the grid (lx = 1)."""
    return int(round(np.max(np.abs(g.kx[:, 0, 0])[g.mask[:, 0, 0] > 0])))


def k2max_of(g):
    """k2_max of grid.F90: sum over the directions of max |k_d|^2."""
    return float(np.max(g.kx**2) + np.max(g.ky**2) + np.max(g.kz**2))


def kcut_of(g):
    """k_c of the rule: over the active directions (nl > 2), the smallest largest kept |k_d|."""
    out = []
    for n, k, L in ((g.nlx, g.kx, g.Lx), (g.nly, g.ky, g.Ly), (g.nlz, g.kz, g.Lz)):
        if n > 2:
            a = np.abs(k).ravel()
            out.append(float(np.max(a[a < 2*np.pi*(n//2)/L*2/3])))
    return min(out)


def hyper_coeff(g, alpha=ALPHA, nexp=NEXP):
    """nu_h = eta_h = lmd_h of the rule: rate c_h (k^2/k2_max)^nexp equals alpha k_c at |k| = k_c."""
    kc = kcut_of(g)
    return alpha*kc*(k2max_of(g)/kc**2)**nexp


def rate_fn(g, alpha=ALPHA, nexp=NEXP):
    """Damping rate of the integrating factor (get_imp_terms_tintg) at the 1D lab wavenumber m, all fields."""
    ch, k2 = hyper_coeff(g, alpha, nexp), k2max_of(g)
    return lambda m: ch*(np.asarray(m, float)**2/k2)**nexp


def _recover_line(th, D, S, B, nit=80):
    """srmhd_ref.recover (the safeguarded Newton of srmhd_recovery.F90) vectorized over the grid, with a fixed
    number of iterations instead of the convergence test. Returns (rho, v, W)."""
    hD = R.enthalpy(th)*D
    B2 = B[0]**2 + B[1]**2 + B[2]**2
    SB = S[0]*B[0] + S[1]*B[1] + S[2]*B[2]
    c = (S[1]*B[2] - S[2]*B[1], S[2]*B[0] - S[0]*B[2], S[0]*B[1] - S[1]*B[0])
    sp2, sn2 = SB*SB/B2, (c[0]**2 + c[1]**2 + c[2]**2)/B2
    lo, hi = sp2/hD**2, (sp2 + sn2)/hD**2
    y = lo.copy()
    for _ in range(nit):
        Z = hD*np.sqrt(1 + y)
        g = y/(1 + y) - sp2/Z**2 - sn2/(Z + B2)**2
        dg = 1/(1 + y)**2 + (Z/(2*(1 + y)))*(2*sp2/Z**3 + 2*sn2/(Z + B2)**3)
        lo = np.where(g < 0, np.maximum(lo, y), lo)
        hi = np.where(g > 0, np.minimum(hi, y), hi)
        yn = y - g/dg
        yn = np.where((lo <= yn) & (yn <= hi), yn, 0.5*(lo + hi))
        y = np.where(hi > lo, yn, lo)
    W = np.sqrt(1 + y)
    Z = hD*W
    vB = SB/Z
    return D/W, tuple((S[i] + vB*B[i])/(Z + B2) for i in range(3)), W


def code_rhs(Y, th, B0, g, closure_filter=True):
    """Right-hand side of get_nonlinear_terms (advance.F90, steps 1-8, no dissipation) on the x line of grid g, as
    Fourier coefficients normalized as the code, for Y = (ln D, Sx, Sy, Sz, By, Bz) with Bx = B0. closure_filter
    filters the closure inputs as the code (advance.F90:582-587); the right-hand sides of S and B are projected
    by the filter in both cases (the code filters the state after each stage)."""
    lnD, Sx, Sy, Sz, By, Bz = Y
    D = np.exp(lnD)
    S, B = (Sx, Sy, Sz), (B0 + 0*lnD, By, Bz)
    rho, v, W = _recover_line(th, D, S, B)
    Z = R.enthalpy(th)*D*W
    E = (B[1]*v[2] - B[2]*v[1], B[2]*v[0] - B[0]*v[2], B[0]*v[1] - B[1]*v[0])
    pt = th*rho + 0.5*sum(e*e + b*b for e, b in zip(E, B))
    T = [Z*v[0]*v[i] - E[0]*E[i] - B[0]*B[i] + (pt if i == 0 else 0) for i in range(3)]
    n = g.nlx
    kd = np.where(g.ikx == n//2, 0.0, g.kx[:, 0, 0])       # derivative wavenumber, Nyquist set to 0
    filt = g.mask[:, 0, 0]
    mf = filt if closure_filter else 1.0

    def F(a):
        return np.fft.fft(a)/n

    def Fi(a):
        return np.real(np.fft.ifft(a*n))
    nlS = [-1j*kd*F(a) for a in T]
    nlB = [0*kd, 1j*kd*F(E[2]), -1j*kd*F(E[1])]
    ddv = Fi(1j*kd*F(D*v[0]))
    grx = Fi(1j*kd*F(rho)*mf)
    Rr = [Fi(a*mf) for a in nlS]
    Bd = [Fi(a*mf) for a in nlB]
    rD, rS, rB = R.drho_dU(th, rho, v, B, W)
    num = -rD*ddv + sum(rS[i]*Rr[i] for i in range(3)) + sum(rB[i]*Bd[i] for i in range(3)) + v[0]*grx
    q = -th*W*num/(1 + th*W*W*(v[0]*rS[0] + v[1]*rS[1] + v[2]*rS[2]))
    out = [nlS[i] + F(q*W*v[i]) for i in range(3)] + [nlB[1], nlB[2]]
    return [F(-ddv/D)] + [a*filt for a in out]


def code_block(w, N, k, closure_filter=True, eps=1e-7):
    """Block k >= 2 in the circular basis and the wave frame from code_rhs, linearized by central differences
    about the exact CP wave at t = 0: (L_C, lab wavenumbers, kept indices, largest response outside block k and its
    conjugate). Blocks 0 and 1 hold m = 0 components, which a real-field linearization mixes with the conjugate
    block. With closure_filter = False, L_C equals Wave.block to about 1e-6."""
    if k < 2:
        raise ValueError('code_block needs k >= 2')
    g = G.Grid(N, 2, 2)
    kmax = kmax_of(g)
    x = g.X[:, 0, 0]
    rho, v, B = R.cp_alfven_fields(w.theta, 1.0, w.B0, w.eta, x)
    D, S, _ = R.prim_to_cons(w.theta, rho, v, B)
    Y0 = np.array([np.log(D), S[0], S[1], S[2], B[1], B[2]])
    m = np.array([k, k, k + 1, k - 1, k + 1, k - 1])
    keep = [i for i in range(6) if not (FILTERED[i] and abs(m[i]) > kmax)]
    L = np.zeros((len(keep), len(keep)), complex)
    leak = 0.0
    for jj, j in enumerate(keep):
        cvec = np.zeros(6, complex)
        cvec[j] = 1.0
        dY = np.array([a[:, 0, 0] for a in mode_fields(g, cvec, m, list(range(6)))])
        rp = code_rhs(Y0 + eps*dY, w.theta, w.B0, g, closure_filter)
        rm = code_rhs(Y0 - eps*dY, w.theta, w.B0, g, closure_filter)
        d = [(a - b)/(2*eps) for a, b in zip(rp, rm)]
        circ = [d[0], d[1], d[2] + 1j*d[3], d[2] - 1j*d[3], d[4] + 1j*d[5], d[4] - 1j*d[5]]
        for ii, i in enumerate(keep):
            L[ii, jj] = 2*circ[i][m[i] % N]
        for i in range(6):
            a = circ[i].copy()
            a[m[i] % N] = 0
            a[(-m[i] + (0 if i < 2 else (2 if i in (2, 4) else -2))) % N] = 0
            leak = max(leak, float(np.max(np.abs(a))))
    return L + 1j*w.V*np.diag(m[keep]), m[keep], keep, leak


def blocks(N):
    """Block indices k >= 0 that hold more than ln D alone (blocks k < 0 are the complex conjugates of blocks
    -k with S+ and S- swapped and have the same rates; blocks k >= kmax + 2 keep ln D only and are neutral)."""
    kmax = kmax_of(G.Grid(N, 2, 2))
    return kmax, range(0, kmax + 2)


def block_of(w, N, k, kmax, closure_filter=False):
    """Wave.block, or with closure_filter, code_block for k >= kmax."""
    if closure_filter and k >= kmax:
        return code_block(w, N, k)[:3]
    return w.block(k, kmax)


def gamma_sd(w, N, rate=None, closure_filter=False):
    """Semi-discrete growth rate: max over the blocks of max Re eig(L - diag(rate(m))). Returns (gamma, k)."""
    kmax, ks = blocks(N)
    best = None
    for k in ks:
        L, m, _ = block_of(w, N, k, kmax, closure_filter)
        if rate is not None:
            L = L - np.diag(rate(m))
        g = float(np.max(np.linalg.eigvals(L).real))
        if best is None or g > best[0]:
            best = (g, k)
    return best


def step_map(w, L, m, dt, rate=None):
    """Phi_hat = D(dt)^{-1} Phi_lab of one eSSPIFRK3 step (advance_common.F90) of c' = L_lab(t) c with the
    integrating factor E(tau) = diag(exp(-rate(m) tau))."""
    n = len(m)
    I = np.eye(n)
    r = np.zeros(n) if rate is None else rate(m)

    def D(t):
        return np.diag(np.exp(-1j*m*w.V*t))

    def E(t):
        return np.diag(np.exp(-r*t))

    def Llab(t):
        return D(t) @ L @ np.linalg.inv(D(t)) - 1j*w.V*np.diag(m)
    K0 = Llab(0.0)
    U1 = E(2/3*dt) @ (I + 2/3*dt*K0)
    U2 = 2/3*E(2/3*dt) + 1/3*U1 + 4/9*dt*Llab(2/3*dt) @ U1
    Phi = E(dt) @ (37/64*I + 5/32*dt*K0) + E(dt/3) @ (27/64*U2 + 9/16*dt*Llab(2/3*dt) @ U2)
    return np.linalg.inv(D(dt)) @ Phi


def gamma_disc(w, N, dt, rate=None, closure_filter=False):
    """Discrete growth rate: max over the blocks of ln|mu|/dt, mu the eigenvalues of Phi_hat. Returns
    (gamma, k, eigenvector in the lab frame at t = 0 (kept components), lab wavenumbers, kept indices)."""
    kmax, ks = blocks(N)
    best = None
    for k in ks:
        L, m, keep = block_of(w, N, k, kmax, closure_filter)
        mu, vec = np.linalg.eig(step_map(w, L, m, dt, rate))
        i = int(np.argmax(np.abs(mu)))
        g = math.log(abs(mu[i]))/dt
        if best is None or g > best[0]:
            best = (g, k, vec[:, i], m, keep)
    return best


def mode_fields(g, vec, m, keep):
    """Real fields (ln D, Sx, Sy, Sz, By, Bz) on the grid of Re[sum_j c_j e^{i m_j x}] in the circular basis:
    Y = Tc^{-1} C, i.e. Sy = (S+ + S-)/2, Sz = (S+ - S-)/(2i), the same for B."""
    x = g.X
    C = [np.zeros_like(x, dtype=complex) for _ in range(6)]
    for c, mj, j in zip(vec, m, keep):
        C[j] = C[j] + c*np.exp(1j*mj*x)
    lnD, Sx = C[0].real, C[1].real
    Sy, Sz = ((C[2] + C[3])/2).real, ((C[2] - C[3])/(2j)).real
    By, Bz = ((C[4] + C[5])/2).real, ((C[4] - C[5])/(2j)).real
    return lnD, Sx, Sy, Sz, By, Bz


def rho_series(w, g, dt, n, vec, m, keep, mu):
    """rho_max - rho_min on the grid at steps 0..n of the mode vec (the eigenvector of Phi_hat in the lab frame at
    t = 0, eigenvalue mu), linear in its amplitude. The state at step i is mu^i D(t_i) vec, since
    Phi_lab(t_i) = D(t_i) Phi_lab(0) D(t_i)^{-1}; rho is the linearized recovery (srmhd_ref.drho_dU) about the CP
    wave at t_i. The background rho is uniform, so the spread is that of the mode alone."""
    m = np.asarray(m, dtype=float)
    vec = np.asarray(vec)
    x = g.X[:, 0, 0]
    out = np.empty(n + 1)
    for i in range(n + 1):
        t = i*dt
        f = [a[:, 0, 0] for a in mode_fields(g, mu**i*np.exp(-1j*m*w.V*t)*vec, m, keep)]
        rho, v, B = R.cp_alfven_fields(w.theta, 1.0, w.B0, w.eta, x - w.V*t)
        dr = np.empty(len(x))
        for j in range(len(x)):
            vj, Bj = tuple(float(a[j]) for a in v), tuple(float(a[j]) for a in B)
            W = 1/math.sqrt(1 - sum(a*a for a in vj))
            gD, gS, gB = R.drho_dU(w.theta, float(rho[j]), vj, Bj, W)
            dr[j] = (gD*rho[j]*W*f[0][j] + gS[0]*f[1][j] + gS[1]*f[2][j] + gS[2]*f[3][j]
                     + gB[1]*f[4][j] + gB[2]*f[5][j])
        out[i] = dr.max() - dr.min()
    return out


def main():
    cf = '--closure-filter' in sys.argv[1:]
    print('%-20s %9s %9s %9s   %s' % ('case', 'N=32', 'N=64', 'N=128', 'gamma_sd/k_c, block k; rule (alpha=1, k^8)'))
    for c in A3_CASES:
        w = Wave(*c)
        row, dam = [], []
        for N in (32, 64, 128):
            g = G.Grid(N, 2, 2)
            gs, k = gamma_sd(w, N, closure_filter=cf)
            gd, kd = gamma_sd(w, N, rate_fn(g), closure_filter=cf)
            row.append('%7.4f@%d' % (gs, k))
            dam.append('%.3f/%.4f' % (gs/kcut_of(g), gd))
        print('%-20s %s   %s' % (w.name, ' '.join(row), ' '.join(dam)))


if __name__ == '__main__':
    main()
