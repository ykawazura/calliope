#!/usr/bin/env python3
"""Reference formulas of SRMHD_COMP_ISOTH: special-relativistic isothermal ideal MHD (c = 1, Heaviside-Lorentz).

EOS (the only one): Theta = p/rho constant, Gamma = 4/3, so eps = 3 Theta, h = 1 + 4 Theta, w = rho h, p = Theta rho.
Primitive variables (rho, v, B), conserved variables (D, S, B):
    W = 1/sqrt(1 - v.v), E = -v x B, Z = w W^2 = h D W,
    D = rho W, S = w W^2 v + E x B = (Z + B^2) v - (v.B) B.
Fluxes in the direction x:
    D v_x,  T^{xi} = w W^2 v_x v_i - E_x E_i - B_x B_i + delta_{xi} (p + (E^2 + B^2)/2),
    B: v_x B - B_x v (curl form; the x component is 0).
Heat bath (comoving frame): div_mu T^{mu nu} = q u^nu with q = Theta rho div_mu u^mu = -Theta W (d_t rho + v.grad rho),
so d_t S + div T = q W v and d_t En + div S = q W with the lab-frame energy En = w W^2 - p + (E^2 + B^2)/2.
The 'lab' bath (d_t S + div T = 0, only the energy exchanged) is kept for comparison of the hyperbolicity.

Linear speeds of a uniform state at rest: a^2 = Theta/h (isothermal sound speed), v_A^2 = sigma/(1 + sigma),
sigma = B^2/w, and V^4 - V^2 [v_A^2 + a^2 (1 - v_A^2 sin^2 th)] + v_A^2 a^2 cos^2 th = 0 (magnetosonic).

Recovery (D, S, B) -> (rho, v): with y = u^2 = W^2 - 1 and S = S_par + S_perp (parallel and normal to B),
    v_par = S_par/Z, v_perp = S_perp/(Z + B^2), so
    G(y) = y/(1 + y) - S_par^2/Z^2 - S_perp^2/(Z + B^2)^2 = 0,  Z = h D sqrt(1 + y).
G is increasing and concave in y, G(a) <= 0 <= G(b) with a = S_par^2/(h D)^2, b = S^2/(h D)^2, so the root is
unique and the Newton iteration from a converges monotonically. G = f/(Z + B^2)^2 with
f = (Z + B^2)^2 v^2 - S^2 - (S.B)^2 (2 Z + B^2)/Z^2; f cancels for v parallel to B when B^2 >> Z, G does not.

    python3 srmhd_ref.py speeds              # linear speeds of the hot and cold cases
    python3 srmhd_ref.py scan --n 45000      # hyperbolicity of the comoving and lab baths on random states
    python3 srmhd_ref.py vectors FILE        # test vectors for the Fortran recovery (tests/SRMHD_COMP_ISOTH/unit)
"""
import argparse
import json
import math

import mpmath as mp
import numpy as np


# ---------------------------------------------------------------- EOS

def enthalpy(theta):
    return 1 + 4*theta


def sound_speed2(theta):
    """Isothermal sound speed squared a^2 = (dp/drho)/h = Theta/h (not Theta/(1 + 3 Theta); see the README)."""
    return theta/enthalpy(theta)


def alfven_speed2(sigma):
    return sigma/(1 + sigma)


def magnetosonic_speeds(theta, sigma, angle):
    """(slow, fast) phase speeds of a uniform state at rest; angle between k and B in radians."""
    a2, va2 = sound_speed2(theta), alfven_speed2(sigma)
    c2, s2 = math.cos(angle)**2, math.sin(angle)**2
    b = va2 + a2*(1 - va2*s2)
    disc = math.sqrt(max(b*b - 4*va2*a2*c2, 0.0))
    return math.sqrt(max((b - disc)/2, 0.0)), math.sqrt((b + disc)/2)


# ---------------------------------------------------------------- vectors (generic: numpy real/complex or mpmath)

def dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]


def cross(a, b):
    return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])


def prim_to_cons(theta, rho, v, B, sqrt=np.sqrt):
    """(D, S, En) of (rho, v, B); v and B are 3-tuples. Works for complex input (complex-step derivatives)."""
    h = enthalpy(theta)
    W = 1/sqrt(1 - dot(v, v))
    Z = h*rho*W*W
    B2, vB = dot(B, B), dot(v, B)
    S = tuple((Z + B2)*v[i] - vB*B[i] for i in range(3))
    E = tuple(-c for c in cross(v, B))
    En = Z - theta*rho + (dot(E, E) + B2)/2
    return rho*W, S, En


def flux_x(theta, rho, v, B, sqrt=np.sqrt):
    """Flux in x of (D, S, B) (7 components; the B_x flux is 0)."""
    h = enthalpy(theta)
    W = 1/sqrt(1 - dot(v, v))
    w, p = h*rho, theta*rho
    E = tuple(-c for c in cross(v, B))
    pt = p + (dot(E, E) + dot(B, B))/2
    T = tuple(w*W*W*v[0]*v[i] - E[0]*E[i] - B[0]*B[i] + (pt if i == 0 else 0) for i in range(3))
    return (rho*W*v[0],) + T + (0*rho, v[0]*B[1] - B[0]*v[1], v[0]*B[2] - B[0]*v[2])


# ---------------------------------------------------------------- recovery

def _split(S, B):
    """S_par^2 and S_perp^2 relative to B (all of S is 'perp' if B = 0, with B^2 = 0 the formula is the same)."""
    B2 = dot(B, B)
    if B2 > 0:
        SB = dot(S, B)
        c = cross(S, B)
        return SB*SB/B2, dot(c, c)/B2
    return 0*B2, dot(S, S)


def recover(theta, D, S, B, tol=1e-14, maxit=100):
    """float64 safeguarded Newton on G(y) (the algorithm of srmhd_recovery.F90).
    Returns dict(rho, v, W, y, nit, res, ok)."""
    h = enthalpy(theta)
    eps = np.finfo(float).eps
    if not (np.isfinite(D) and D > 0 and all(np.isfinite(S)) and all(np.isfinite(B))):
        return dict(ok=False, code=1)
    hD = h*D
    sp2, sn2 = _split(S, B)
    B2 = dot(B, B)
    lo, hi = sp2/hD**2, (sp2 + sn2)/hD**2
    y, nit, res, ok = lo, 0, 0.0, False

    def G(y):
        Z = hD*math.sqrt(1 + y)
        t1, t2, t3 = y/(1 + y), sp2/Z**2, sn2/(Z + B2)**2
        dG = 1/(1 + y)**2 + (Z/(2*(1 + y)))*(2*sp2/Z**3 + 2*sn2/(Z + B2)**3)
        return t1 - t2 - t3, dG, t1 + t2 + t3

    if hi <= lo:
        ok, y = True, lo
    else:
        while nit < maxit:
            g, dg, scale = G(y)
            res = abs(g)/scale if scale > 0 else 0.0
            if res <= 4*eps:
                ok = True
                break
            if g < 0:
                lo = max(lo, y)
            else:
                hi = min(hi, y)
            yn = y - g/dg
            if not (lo <= yn <= hi):
                yn = 0.5*(lo + hi)
            nit += 1
            dy = abs(yn - y)
            y = yn
            if dy <= tol*y:
                g, dg, scale = G(y)
                res = abs(g)/scale if scale > 0 else 0.0
                ok = True
                break
    W = math.sqrt(1 + y)
    Z = hD*W
    vB = dot(S, B)/Z
    v = tuple((S[i] + vB*B[i])/(Z + B2) for i in range(3))
    return dict(rho=D/W, v=v, W=W, y=y, nit=nit, res=res, ok=ok)


def recover_mp(theta, D, S, B, dps=50):
    """High-precision recovery (mpmath, Newton from the left end of the bracket on the concave G)."""
    with mp.workdps(dps):
        th = mp.mpf(theta)
        D = mp.mpf(D)
        S = tuple(mp.mpf(s) for s in S)
        B = tuple(mp.mpf(b) for b in B)
        hD = (1 + 4*th)*D
        sp2, sn2 = _split(S, B)
        B2 = dot(B, B)
        y = sp2/hD**2
        for _ in range(400):
            Z = hD*mp.sqrt(1 + y)
            g = y/(1 + y) - sp2/Z**2 - sn2/(Z + B2)**2
            dg = 1/(1 + y)**2 + (Z/(2*(1 + y)))*(2*sp2/Z**3 + 2*sn2/(Z + B2)**3)
            dy = -g/dg
            y += dy
            if abs(dy) <= mp.mpf(10)**(-(dps - 8))*max(y, mp.mpf(10)**(-(dps - 8))):
                break
        else:
            raise RuntimeError('recover_mp did not converge')
        W = mp.sqrt(1 + y)
        Z = hD*W
        vB = dot(S, B)/Z
        v = tuple((S[i] + vB*B[i])/(Z + B2) for i in range(3))
        return D/W, v, y


# ---------------------------------------------------------------- characteristic speeds

def _cs(theta, P, Bx, which):
    """U(P) or F(P) along x for P = (rho, vx, vy, vz, By, Bz) of shape (6, n), complex allowed."""
    rho, v, B = P[0], (P[1], P[2], P[3]), (Bx + 0*P[0], P[4], P[5])
    if which == 'U':
        D, S, _ = prim_to_cons(theta, rho, v, B)
        return np.array([D, S[0], S[1], S[2], P[4], P[5]])
    f = flux_x(theta, rho, v, B)
    return np.array([f[0], f[1], f[2], f[3], f[5], f[6]])


def jacobians(theta, P, Bx, bath='comoving'):
    """M, N of M d_t P + N d_x P = 0 along x (shape (n, 6, 6)) by complex-step derivatives.
    bath='comoving' moves q W v = -Theta W^2 v (d_t rho + v_x d_x rho) to the left side; 'lab' omits it."""
    P = np.asarray(P, dtype=float)
    n = P.shape[1]
    hstep = 1e-30
    UP = np.empty((n, 6, 6))
    FP = np.empty((n, 6, 6))
    for k in range(6):
        Pc = P.astype(complex)
        Pc[k] += 1j*hstep
        UP[:, :, k] = (_cs(theta, Pc, Bx, 'U').imag/hstep).T
        FP[:, :, k] = (_cs(theta, Pc, Bx, 'F').imag/hstep).T
    if bath == 'comoving':
        W2 = 1/(1 - P[1]**2 - P[2]**2 - P[3]**2)
        s = np.zeros((n, 6))
        s[:, 1:4] = P[1:4].T
        UP[:, :, 0] += (theta*W2)[:, None]*s
        FP[:, :, 0] += (theta*W2*P[1])[:, None]*s
    elif bath != 'lab':
        raise ValueError(bath)
    return UP, FP


def char_speeds(theta, P, Bx, bath='comoving'):
    """Eigenvalues (n, 6) of M^{-1} N along x."""
    M, N = jacobians(theta, P, Bx, bath)
    return np.linalg.eigvals(np.linalg.solve(M, N))


def eigensystem(theta, rho, v, B, bath='comoving'):
    """Eigenvalues (6,) and right eigenvectors (6, 6) in P = (rho, vx, vy, vz, By, Bz) of one state along x."""
    P = np.array([[rho], [v[0]], [v[1]], [v[2]], [B[1]], [B[2]]], dtype=float)
    M, N = jacobians(theta, P, B[0], bath)
    lam, r = np.linalg.eig(np.linalg.solve(M[0], N[0]))
    return lam, r


def random_states(n, seed, thetas=(0.01, 1.0, 100.0), sigma=(0.1, 1e4), u=(1e-3, 32.0), rho=(1e-3, 1e3)):
    """Random (theta, rho, v, B) with log-uniform rho, sigma = B^2/(rho h) and |u|, isotropic directions."""
    rng = np.random.default_rng(seed)
    th = rng.choice(np.array(thetas), n)
    r = 10**rng.uniform(*np.log10(rho), n)
    sg = 10**rng.uniform(*np.log10(sigma), n)
    um = 10**rng.uniform(*np.log10(u), n)

    def unit():
        x = rng.normal(size=(3, n))
        return x/np.linalg.norm(x, axis=0)

    uvec = um*unit()
    W = np.sqrt(1 + um**2)
    v = uvec/W
    B = np.sqrt(sg*r*enthalpy(th))*unit()
    return th, r, v, B


def scan_hyperbolicity(n, seed=20261202):
    """max |Im lambda| and max |lambda| over random states for the two baths (states rotated so that k = x)."""
    th, r, v, B = random_states(n, seed)
    out = {}
    for bath in ('comoving', 'lab'):
        im = np.zeros(n)
        mx = np.zeros(n)
        for t in np.unique(th):
            m = th == t
            P = np.array([r[m], v[0][m], v[1][m], v[2][m], B[1][m], B[2][m]])
            lam = char_speeds(t, P, B[0][m], bath)  # Bx as an array, one value per state
            im[m] = np.max(np.abs(lam.imag), axis=1)
            mx[m] = np.max(np.abs(lam), axis=1)
        bad = np.nonzero(im > 1e-10)[0]
        out[bath] = dict(n=int(n), n_complex=int(len(bad)), max_imag=float(im.max()), max_abs=float(mx.max()),
                         complex_states=[dict(theta=float(th[i]), rho=float(r[i]), v=v[:, i].tolist(),
                                              B=B[:, i].tolist(), imag=float(im[i])) for i in bad[:10]])
    return out


# ---------------------------------------------------------------- exact circularly polarized Alfven wave

def cp_alfven_speed(theta, rho, B0, eta):
    """Phase speed V of the exact CP Alfven wave B = B0 (1, eta cos phi, eta sin phi), v_perp = -V B_perp/B0,
    phi = k (x - V t), uniform rho (q = 0): eta^2 B0^2 V^4 - (w + B0^2 (1 + eta^2)) V^2 + B0^2 = 0 (smaller root)."""
    w = enthalpy(theta)*rho
    b = w + B0*B0*(1 + eta*eta)
    if eta == 0:
        return math.sqrt(B0*B0/b)
    x = 2*B0*B0/(b*(1 + math.sqrt(1 - (2*eta*B0*B0/b)**2)))
    return math.sqrt(x)


def cp_alfven_fields(theta, rho, B0, eta, phi):
    """(rho, v, B) of the CP wave at phase phi (array)."""
    V = cp_alfven_speed(theta, rho, B0, eta)
    By, Bz = eta*B0*np.cos(phi), eta*B0*np.sin(phi)
    z = 0*phi
    return rho + z, (z, -V*By/B0, -V*Bz/B0), (B0 + z, By, Bz)


# ---------------------------------------------------------------- derivatives of rho(D, S, B)

def drho_dU(theta, rho, v, B, W=None):
    """Analytic d rho/d(D, S, B) at a recovered state (implicit-function theorem on
    f(y; D, S, B) = (Z + B^2)^2 y/(1 + y) - S^2 - (S.B)^2 (2 Z + B^2)/Z^2 = 0, Z = h D W, y = W^2 - 1).
    At the root, with vB = v.B and all terms divided by 2 (Z + B^2):
        f_S = -(v + vB B/Z), f_B = 2 v^2 B + vB^2 B/Z - vB (2 Z + B^2) v/Z, f_Z = v^2 + vB^2/Z,
        f_y = [(Z + B^2)/W^4 + (Z v^2 + vB^2)/W^2]/2,
    dy/dX = -f_X/f_y (f_D = f_Z Z/D), dW = dy/(2 W), rho = D/W.
    Pass W = sqrt(1 + y) of the recovery when it is known: 1/(1 - v^2) loses about W^2 eps.
    Returns (d rho/dD, d rho/dS (3), d rho/dB (3))."""
    h = enthalpy(theta)
    v2, vB, B2 = dot(v, v), dot(v, B), dot(B, B)
    if W is None:
        W = 1/math.sqrt(1 - v2)
    W2 = W*W
    D = rho*W
    Z = h*D*W
    fy = ((Z + B2)/W2**2 + (Z*v2 + vB*vB)/W2)/2
    fS = [-(v[i] + vB*B[i]/Z) for i in range(3)]
    fB = [2*v2*B[i] + vB*vB*B[i]/Z - vB*(2*Z + B2)*v[i]/Z for i in range(3)]
    fD = (v2 + vB*vB/Z)*Z/D
    c = -(rho/W)/(2*W)/(-fy)  # d rho/dX = -(rho/W) dW/dX = -(rho/W) (-f_X/f_y)/(2 W)
    return 1/W + c*fD, [c*a for a in fS], [c*a for a in fB]


def drho_dU_cs(theta, rho, v, B):
    """The same derivatives from the inverse of the complex-step Jacobian d(D, S, B)/d(rho, v, B) (7 x 7)."""
    P0 = np.array([rho, *v, *B], dtype=float)
    J = np.empty((7, 7))
    hstep = 1e-30
    for k in range(7):
        P = P0.astype(complex)
        P[k] += 1j*hstep
        D, S, _ = prim_to_cons(theta, P[0], tuple(P[1:4]), tuple(P[4:7]))
        J[:, k] = np.array([D, *S, *P[4:7]]).imag/hstep
    row = np.linalg.inv(J)[0]
    return row[0], list(row[1:4]), list(row[4:7])


def bath_coefficient(theta, rho, v, B):
    """1 + Theta W^2 v.(d rho/dS), the factor of q in the per-point closure of the comoving bath."""
    _, dS, _ = drho_dU(theta, rho, v, B)
    return 1 + theta*dot(v, dS)/(1 - dot(v, v))


def drho_dU_mp(theta, D, S, B, dps=60):
    """d rho/d(D, S, B) by central differences of the high-precision recovery."""
    with mp.workdps(dps):
        X = [mp.mpf(D)] + [mp.mpf(s) for s in S] + [mp.mpf(b) for b in B]
        out = []
        for k in range(7):
            step = mp.mpf(10)**(-(dps//3))*max(abs(X[k]), mp.mpf(1))
            Xp, Xm = list(X), list(X)
            Xp[k] += step
            Xm[k] -= step
            rp = recover_mp(theta, Xp[0], Xp[1:4], Xp[4:7], dps=dps)[0]
            rm = recover_mp(theta, Xm[0], Xm[1:4], Xm[4:7], dps=dps)[0]
            out.append(float((rp - rm)/(2*step)))
        return out


def energy_mp(theta, D, S, B, dps=60):
    """Lab-frame energy En = w W^2 - p + (E^2 + B^2)/2 of the high-precision recovery (primitive form)."""
    with mp.workdps(dps):
        rho, v, _ = recover_mp(theta, D, S, B, dps=dps)
        return prim_to_cons(mp.mpf(theta), rho, v, tuple(mp.mpf(b) for b in B), sqrt=mp.sqrt)[2]


def energy_dU_mp(theta, D, S, B, dps=60):
    """En and dEn/d(D, S, B) by central differences of energy_mp. Returns 8 floats."""
    with mp.workdps(dps):
        X = [mp.mpf(D)] + [mp.mpf(s) for s in S] + [mp.mpf(b) for b in B]
        out = [float(energy_mp(theta, X[0], X[1:4], X[4:7], dps=dps))]
        for k in range(7):
            step = mp.mpf(10)**(-(dps//3))*max(abs(X[k]), mp.mpf(1))
            Xp, Xm = list(X), list(X)
            Xp[k] += step
            Xm[k] -= step
            ep = energy_mp(theta, Xp[0], Xp[1:4], Xp[4:7], dps=dps)
            em = energy_mp(theta, Xm[0], Xm[1:4], Xm[4:7], dps=dps)
            out.append(float((ep - em)/(2*step)))
        return out


def special_states():
    """Edge cases: rest, B = 0, v parallel and normal to B, tiny and large u, high sigma."""
    out = []
    for th in (0.01, 1.0, 100.0):
        h = enthalpy(th)
        for sig in (0.1, 10.0, 1e4):
            Bm = math.sqrt(sig*h)
            for (u, vdir, Bdir) in ((0.0, (1, 0, 0), (0, 0, 1)), (1e-8, (1, 0, 0), (0, 0, 1)),
                                    (1e-3, (0, 0, 1), (0, 0, 1)), (1.0, (0, 0, 1), (0, 0, 1)),
                                    (1.0, (1, 0, 0), (0, 0, 1)), (32.0, (0, 0, 1), (0, 0, 1)),
                                    (32.0, (1, 0, 0), (0, 0, 1)), (3.0, (0.6, 0, 0.8), (0, 0, 1))):
                W = math.sqrt(1 + u*u)
                out.append((th, 1.0, tuple(u/W*c for c in vdir), tuple(Bm*c for c in Bdir)))
        out.append((th, 1.0, (0.3, -0.2, 0.1), (0.0, 0.0, 0.0)))
    return out


def vector_states(n_random, seed=20261203):
    th, r, v, B = random_states(n_random, seed)
    states = [(float(th[i]), float(r[i]), tuple(v[:, i]), tuple(B[:, i])) for i in range(n_random)]
    return special_states() + states


def cons_rounded(theta, rho, v, B):
    """(D, S, B) computed in mpmath from the primitives and rounded to float64 (exact input of the recovery)."""
    with mp.workdps(50):
        D, S, _ = prim_to_cons(mp.mpf(theta), mp.mpf(rho), tuple(mp.mpf(c) for c in v),
                               tuple(mp.mpf(c) for c in B), sqrt=mp.sqrt)
        return float(D), tuple(float(s) for s in S), tuple(float(b) for b in B)


def write_vectors(path, n_random=200):
    """One line per state: theta D S(3) B(3) | rho u(3) y | drho/dD drho/dS(3) drho/dB(3) | En dEn/dD dEn/dS(3) dEn/dB(3).
    The reference columns come from the mpmath recovery of the float64 input (dps 50; derivatives and En dps 60)."""
    rows = []
    for th, rho, v, B in vector_states(n_random):
        D, S, Bf = cons_rounded(th, rho, v, B)
        with mp.workdps(50):
            rr, vr, yr = recover_mp(th, D, S, Bf)
            W = mp.sqrt(1 + yr)
            u = [float(W*c) for c in vr]
        rows.append([th, D, *S, *Bf, float(rr), *u, float(yr), *drho_dU_mp(th, D, S, Bf),
                     *energy_dU_mp(th, D, S, Bf)])
    np.savetxt(path, np.array(rows), fmt='%.17e',
               header='theta D Sx Sy Sz Bx By Bz | rho ux uy uz y | drho/dD drho/dS(3) drho/dB(3)'
                      ' | En dEn/dD dEn/dS(3) dEn/dB(3)')
    return len(rows)


# ---------------------------------------------------------------- command line

def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = ap.add_subparsers(dest='cmd', required=True)
    sub.add_parser('speeds')
    p = sub.add_parser('scan')
    p.add_argument('--n', type=int, default=45000)
    p.add_argument('--seed', type=int, default=20261202)
    p = sub.add_parser('vectors')
    p.add_argument('path')
    p.add_argument('--n', type=int, default=200)
    a = ap.parse_args()
    if a.cmd == 'speeds':
        out = {}
        for name, th in (('hot', 1.0), ('cold', 0.01)):
            for sig in (1.0, 10.0, 100.0):
                h = enthalpy(th)
                slow, fast = magnetosonic_speeds(th, sig, math.pi/2)
                out['%s_sigma%g' % (name, sig)] = dict(theta=th, h=h, B0sq=sig*h, beta0=2*th/(sig*h),
                                                       a=math.sqrt(sound_speed2(th)),
                                                       vA=math.sqrt(alfven_speed2(sig)), vf_perp=fast)
        print(json.dumps(out, indent=1))
    elif a.cmd == 'scan':
        print(json.dumps(scan_hyperbolicity(a.n, a.seed), indent=1))
    else:
        print(write_vectors(a.path, a.n), 'states written to', a.path)


if __name__ == '__main__':
    main()
