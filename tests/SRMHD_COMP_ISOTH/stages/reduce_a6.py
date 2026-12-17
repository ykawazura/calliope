#!/usr/bin/env python3
"""Reduce the out3d records of an A6 run of SRMHD_COMP_ISOTH (decaying turbulence) to RUN/reduced_a6.npz, so that
only it leaves TSUBAME. The criteria that use it are in tests/SRMHD_COMP_ISOTH/README.md (### A6 減衰乱流（TSUBAME）).

    python3 reduce_a6.py RUN [RUN ...]

RUN holds case.json (grid, theta) and the out3d records, read as reduce_out3d.py reads them (the records of
chunk_<k>/out3d first; a record whose t equals that of the record before it is dropped, and the number dropped is
stored). Each record u = (ln D, S, B)_k is taken to real space and recovered at every grid point with
srmhd_rhs3d.recover (tol 1e-14, maxit 100, as calliope.in of gen_a6.py). Stored for each record r:
  t[r], layer, spec2d, low   as reduced.npz of reduce_out3d.py (conserved fields, Reducer)
  play[r, q, l]              sum over |k|_inf = l of |c|^2 with the Parseval weights, for the quantities q of
  pspec[r, q, i, j]          PNAMES; pspec is the same sum over round(sqrt(kx^2 + ky^2)) = i and |kz| = j (B0 is along
                             z). lnrho = FFT(ln rho); vc and vs = the compressive and solenoidal parts of FFT(v)
                             (Helmholtz projection with the grid k, as div_free: vc = k (k.v)/|k|^2, vs = v - vc,
                             the mean k = 0 in vs), summed over the three components; Bpar = B_z, Bperp = (B_x, B_y)
                             summed (the stored coefficients of B). With these weights the sum over all l is the
                             volume mean of the square (Parseval), so chi = E_vc/(E_vc + E_vs) over any set of
                             layers follows from play.
  mon[r, m]                  srmhd_rhs3d.Map.monitors of the record for the names MONS (the columns of
                             conservation.dat at the same state, for a check of the reduction)
  pt[r, m]                   pointwise extremes PTS over the grid:
                               rho_min, rho_max; divv_min, divv_max (div v = IFFT(i k_d.FFT(v)), the derivative
                               wavenumbers of the code, Nyquist 0); Ms_max = max |v|/a (a^2 = Theta/h);
                               Mf_max = max |v|/c_f; us_max = max u/u_s and uf_max = max u/u_f with u = W|v|,
                               u_s = a/sqrt(1 - a^2), u_f = c_f/sqrt(1 - c_f^2); gap_min = min (1 - |v|)(1 - c_f)/
                               (1 + |v| c_f) = min (1 - bound), bound = (|v| + c_f)/(1 + |v| c_f); W_max; nit_max.
                             c_f is the comoving fast speed across B, the largest over the directions:
                             c_f^2 = v_A^2 + a^2 (1 - v_A^2), v_A^2 = b^2/(rho h + b^2), b^2 = B^2/W^2 + (v.B)^2.
                             bound is the relativistic sum of |v| and c_f, an upper bound of |lambda| along any
                             direction.
  top_idx[r, k, 3], top_prim[r, k, 7], top_gap[r, k]
                             the NTOP cells of smallest gap (largest bound), sorted: (ix, iy, iz), (rho, v, B), gap
  shk_idx, shk_div, shk_n, shk_off, shk_c, shk_m, shk_p   ([r, k, ...], k < NSHK)
                             the NSHK cells of smallest div v, sorted: (ix, iy, iz), div v, n = grad ln rho/
                             |grad ln rho| (spectral, k_d), the integer offset o = rint(2 n) (cells along x, y, z;
                             |o| >= 1 since max |n_d| >= 1/sqrt 3), and (rho, v, B) at the cell, at the cell - o and
                             at the cell + o (periodic). n and o are 0 where |grad ln rho| <= TOL_GRAD (no direction).
  nfail[r]                   points where the recovery failed; if nfail > 0 the primitive quantities of the record are
                             nan (the code stops at the first failure, so a record of a run should have nfail = 0).
and n_dropped, K, NTOP, NSHK, TOL_GRAD, PNAMES, MONS, PTS. Only numpy (and gen_ic, srmhd_rhs3d, reduce_out3d of this
folder) is needed, so it runs on TSUBAME; analyze_a6.py computes the exact characteristic speeds of the stored states
with tests/SRMHD_COMP_ISOTH/ref/srmhd_ref.py (mpmath) on the local machine.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gen_ic as G             # noqa: E402
import reduce_out3d as RO      # noqa: E402
import srmhd_rhs3d as S3       # noqa: E402

NTOP = 64
NSHK = 16
TOL_GRAD = 1e-8     # |grad ln rho| below which n is undefined (roundoff of a uniform rho is below 1e-12)
REC_TOL, REC_MAXIT = 1e-14, 100
PNAMES = ('lnrho', 'vc', 'vs', 'Bpar', 'Bperp')
MONS = ('M', 'E', 'Efl', 'EB', 'EBm', 'EdB', 'rho', 'b2', 'v2', 'u2', 'divb_rms', 'divb_max')
PTS = ('rho_min', 'rho_max', 'divv_min', 'divv_max', 'Ms_max', 'Mf_max', 'us_max', 'uf_max', 'gap_min', 'W_max',
       'nit_max')


def helmholtz(g, vk):
    """(vc, vs) of the Fourier velocity vk (3, nkx, nkz, nky) with the grid k (k = 0 in vs)."""
    k = (g.kx, g.ky, g.kz)
    k2 = g.kx**2 + g.ky**2 + g.kz**2
    k2inv = np.where(k2 > 0, 1.0/np.where(k2 > 0, k2, 1.0), 0.0)
    kv = (k[0]*vk[0] + k[1]*vk[1] + k[2]*vk[2])*k2inv
    vc = np.array([k[i]*kv for i in range(3)])
    return vc, vk - vc


def fast_speed(theta, rho, v, B, W):
    """(a, c_f) at every point: the comoving sound speed and the fast speed across B."""
    h = 1 + 4*theta
    a2 = theta/h
    vB = v[0]*B[0] + v[1]*B[1] + v[2]*B[2]
    b2 = (B[0]**2 + B[1]**2 + B[2]**2)/W**2 + vB**2
    va2 = b2/(rho*h + b2)
    return np.sqrt(a2), np.sqrt(va2 + a2*(1 - va2))


class ReducerA6:
    def __init__(self, g, theta):
        self.g = g
        self.theta = float(theta)
        self.red = RO.Reducer(g)
        self.map = S3.Map(g, theta)

    def sums(self, cs):
        """(layer, spec2d) of sum over the components cs of |c|^2 with the Parseval weights."""
        r = self.red
        e = (sum(np.abs(c)**2 for c in cs)*r.w).ravel()
        return (np.bincount(r.kinf, weights=e, minlength=r.nl),
                np.bincount(r.flat2, weights=e, minlength=r.npe*r.npa).reshape(r.npe, r.npa))

    def __call__(self, u):
        g, th = self.g, self.theta
        out = dict(zip(('layer', 'spec2d', 'low'), self.red(u)))
        m = self.map
        w = m.real(u)
        D = np.exp(w[0])
        S, B = w[1:4], w[4:7]
        rho, v, W, nit, ok = S3.recover(m.h, D, S, B, REC_TOL, REC_MAXIT)
        nfail = int((~ok).sum())
        nl, npe, npa = self.red.nl, self.red.npe, self.red.npa
        nan = np.nan
        out.update(nfail=nfail, play=np.full((len(PNAMES), nl), nan), pspec=np.full((len(PNAMES), npe, npa), nan),
                   mon=np.full(len(MONS), nan), pt=np.full(len(PTS), nan),
                   top_idx=np.zeros((NTOP, 3), int), top_prim=np.full((NTOP, 7), nan), top_gap=np.full(NTOP, nan),
                   shk_idx=np.zeros((NSHK, 3), int), shk_div=np.full(NSHK, nan), shk_n=np.full((NSHK, 3), nan),
                   shk_off=np.zeros((NSHK, 3), int), shk_c=np.full((NSHK, 7), nan), shk_m=np.full((NSHK, 7), nan),
                   shk_p=np.full((NSHK, 7), nan))
        if nfail:
            return out
        lr = np.log(rho)
        lk = g.fft(lr)
        vk = np.array([g.fft(c) for c in v])
        vc, vs = helmholtz(g, vk)
        for q, cs in enumerate(([lk], vc, vs, [u[6]], [u[4], u[5]])):
            out['play'][q], out['pspec'][q] = self.sums(cs)
        mo = m.monitors(dict(u=u, w=w, D=D, S=S, B=B, rho=rho, v=v, W=W, nit=nit))
        out['mon'] = np.array([mo[k] for k in MONS])
        div = g.ifft(1j*(m.kxd*vk[0] + m.kyd*vk[1] + m.kzd*vk[2]))
        vabs = np.sqrt(v[0]**2 + v[1]**2 + v[2]**2)
        a, cf = fast_speed(th, rho, v, B, W)
        uu = W*vabs
        gap = (1 - vabs)*(1 - cf)/(1 + vabs*cf)
        out['pt'] = np.array([rho.min(), rho.max(), div.min(), div.max(), (vabs/a).max(), (vabs/cf).max(),
                              (uu*np.sqrt(1 - a**2)/a).max(), (uu*np.sqrt(1 - cf**2)/cf).max(), gap.min(),
                              W.max(), nit.max()], float)
        prim = np.concatenate([rho[None], v, B])            # (7, nlx, nlz, nly)
        shape = rho.shape

        def xyz(flat):
            """(ix, iy, iz) of flat indices of the (nlx, nlz, nly) arrays."""
            ix, iz, iy = np.unravel_index(flat, shape)
            return np.stack([ix, iy, iz], axis=-1)

        def at(idx):
            return prim[:, idx[:, 0], idx[:, 2], idx[:, 1]].T

        f = gap.ravel()
        top = np.argpartition(f, NTOP)[:NTOP]
        top = top[np.argsort(f[top], kind='stable')]
        ti = xyz(top)
        out.update(top_idx=ti, top_prim=at(ti), top_gap=f[top])
        f = div.ravel()
        shk = np.argpartition(f, NSHK)[:NSHK]
        shk = shk[np.argsort(f[shk], kind='stable')]
        si = xyz(shk)
        gl = np.array([g.ifft(1j*k*lk).ravel()[shk] for k in (m.kxd, m.kyd, m.kzd)]).T   # (NSHK, 3): x, y, z
        gn = np.sqrt((gl**2).sum(1))
        val = gn > TOL_GRAD
        n = np.where(val[:, None], gl/np.where(val, gn, 1.0)[:, None], 0.0)
        off = np.rint(2*n).astype(int)
        N = np.array([g.nlx, g.nly, g.nlz])
        out.update(shk_idx=si, shk_div=f[shk], shk_n=n, shk_off=off, shk_c=at(si), shk_m=at((si - off) % N),
                   shk_p=at((si + off) % N))
        return out


KEYS = ('layer', 'spec2d', 'low', 'play', 'pspec', 'mon', 'pt', 'top_idx', 'top_prim', 'top_gap', 'shk_idx',
        'shk_div', 'shk_n', 'shk_off', 'shk_c', 'shk_m', 'shk_p', 'nfail')


def pack(t, recs):
    """reduced_a6.npz contents from the times and the reduced records, dropping a record whose time equals that of
    the record before it (reduce_out3d.pack)."""
    t = np.array(t)
    keep = np.concatenate([[True], t[1:] != t[:-1]]) if len(t) else np.zeros(0, bool)
    out = {k: np.array([r[k] for r in recs])[keep] for k in KEYS}
    out.update(t=t[keep], n_dropped=int((~keep).sum()), K=RO.K, NTOP=NTOP, NSHK=NSHK, TOL_GRAD=TOL_GRAD,
               PNAMES=np.array(PNAMES), MONS=np.array(MONS), PTS=np.array(PTS))
    return out


def reduce_run(run):
    run = Path(run)
    cj = json.load(open(run / 'case.json'))
    g = G.Grid(*cj['grid'])
    red = ReducerA6(g, cj['theta'])
    t, recs = [], []
    for d in RO.out3d_dirs(run):
        td = np.atleast_2d(np.loadtxt(d / 'time.dat'))[:, 0]
        fs = [RO.read_records(d / (name + '.dat'), g, len(td)) for name in G.NAMES]
        for r in range(len(td)):
            t.append(td[r])
            recs.append(red(np.array([f[r] for f in fs])))
    out = pack(t, recs)
    np.savez_compressed(run / 'reduced_a6.npz', **out)
    return out


def main():
    for run in sys.argv[1:]:
        t0 = time.time()
        o = reduce_run(run)
        print('%s: %d records (%d dropped), nfail %d, t = %s, %.1f s'
              % (run, len(o['t']), o['n_dropped'], int(o['nfail'].sum()), ' '.join('%.6g' % x for x in o['t']),
                 time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
