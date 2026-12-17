#!/usr/bin/env python3
"""Causes of the stops of A6 (tests/SRMHD_COMP_ISOTH/README.md, #### 停止の原因の切り分け): for each stopped rerun RUN,
the failure points of the code, indicators of every out3d record at a set of focus cells, and a replay of the steps
before the stop with the numpy map of the code. Writes RUN/diag_stop_a6.npz. Only numpy and the modules of this
folder are needed (check_stop_a6, gen_ic, reduce_a6, reduce_out3d, srmhd_rhs3d; none is changed), so it runs on
TSUBAME; analyze_stop_a6.py applies the rules on the local machine.

    python3 diag_stop_a6.py RUN [RUN ...]

The README states the criteria; this docstring states how they are computed.
  failure points  calliope.out.std and RUN/{recovery,closure}_fail_p*.dat, parsed as analyze_a6.stop_info parses
                  them (the regular expressions are copied: analyze_a6 needs mpmath, which TSUBAME lacks). The
                  listed points of the stop step (at most 100 rows per rank in the files, 20 "invalid state" lines
                  per rank), 1-based (ix, iy, iz) as the code prints them, stored 0-based.
  records         RO.out3d_dirs and RO.read_records, a record whose t equals that of the record before it dropped
                  (reduce_a6.pack); n = rint(t/dt) is the time index (step n + 1 starts from it).
  judged          a record whose real fields pass check_state (finite, |ln D| <= S_ABORT, advance.F90:414) and are
                  recovered at every point (srmhd_rhs3d.recover, reduce_a6.REC_TOL and REC_MAXIT).
  clusters        single linkage of the failure points with the periodic Chebyshev distance <= CHEB, largest first
                  (NCLUS kept); the representative of a cluster is its cell of smallest gap = 1 - bound in the last
                  judged record (a fixed cell).
  foci            per judged record: NDYN dynamic cells (argmax W, argmin rho, argmin D, argmin div v), then the
                  representatives.
  per focus       pv: PV at the cell (sigma = b^2/(rho h), b^2 = B^2/W^2 + (v.B)^2; c_f and gap as reduce_a6; div v
                  spectral with the derivative wavenumbers, as reduce_a6);
                  cuts: CUTS along x, y, z over +-HALF_CUT cells (periodic);
                  J[axis, q]: max |difference of adjacent cells| of ln rho, ln D, ln W (JQ) within +-HALF_J;
                  NX[axis]: sign changes of the adjacent differences d_j of ln D within +-HALF_J, the d_j with
                  |d_j| <= TOL_EXT max|d_j| left out;
                  HP: var over the (2 HALF_CUBE + 1)^3 cube of the field with only |k|_inf > k_c//2 kept, over var of
                  the field on the cube (ln D: the stored coefficients, all modes; v: 3 components summed; Bperp:
                  B_x, B_y summed);
                  RAT: min of div v over the +-HALF_RAT cube over the min of div v on the grid (0 if that is >= 0);
                  DEV: ln D and ln W at the cell minus their medians on the cube.
  replay          DiagMap (check_stop_a6.CheckedMap, Map.step unchanged) from the latest judged record with
                  n <= S - BEFORE (else n <= S - 1), with dt, c_h (exponent 4) and the filters (F, T, T) of the run
                  and tsc of time.dat, to the stop of the map or the end of step S + AFTER. Each stage logs the grid
                  max W, min D, min rho with their cells, and RV at the representatives and at the stage's argmax W:
                  q, den = 1 + Theta W^2 v.drho/dS, num = -q den/(Theta W), d(ln D)/dt (exp term, and the
                  dissipation -rate u separately), and the projections on v/|v| of S and of the three parts of dS/dt:
                  flux = IFFT(filter (exp - FFT(q W v))), heat = IFFT(filter FFT(q W v)), diss = IFFT(-rate u).
                  The rows of the map (stage 1) are compared with the rows of conservation.dat of the same t in the
                  columns of check_stop_a6.COLS, and the state with the records in between (relative L2 per field,
                  Parseval weights). At a stop, the failing points of the map (all of them) and their overlap with the
                  points of the code (same cell; Chebyshev distance <= CHEB) are stored. A closure stop of the map
                  locates only the points with den <= 0 (a non-finite q is not located; no stop of the code was one).
  cons            the rows of RUN/conservation.dat (the growth of max W per step and per time, (d), and the check of
                  the replay).
Cells are stored 0-based as (ix, iy, iz); real arrays are (nlx, nlz, nly).
"""
import json
import math
import re
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check_stop_a6 as CS     # noqa: E402
import gen_ic as G             # noqa: E402
import reduce_a6 as RA         # noqa: E402
import reduce_out3d as RO      # noqa: E402
import srmhd_rhs3d as S3       # noqa: E402

S_ABORT = 100.0
CHEB = 2
NCLUS = 8
DYN = ('W_max', 'rho_min', 'D_min', 'divv_min')
NDYN = len(DYN)
HALF_CUT, HALF_J, HALF_CUBE, HALF_RAT = 8, 4, 4, 2
TOL_EXT = 1e-2
BEFORE, AFTER = 4, 2
PV = ('D', 'W', 'rho', 'vabs', 'u', 'sigma', 'cf', 'gap', 'divv')
CUTS = ('lnD', 'lnW', 'lnrho', 'vx', 'vy', 'vz', 'Bx', 'By', 'Bz', 'divv')
JQ = ('rho', 'D', 'W')
HP = ('lnD', 'v', 'Bperp')
GLOB = ('rho_min', 'W_max', 'D_min', 'divv_min', 'gap_min', 'nit_max')
RV = ('D', 'rho', 'W', 'vabs', 'Sabs', 'sigma', 'q', 'den', 'num', 'dlnD', 'dlnD_diss', 'Spar', 'flux_par',
      'heat_par', 'diss_par')
RG = ('W_max', 'D_min', 'rho_min')
FAIL_COLS = dict(recovery=('D', 'Sabs', 'Babs', 'W'), closure=('D', 'den', 'q', 'W'),
                 invalid_state=('value', '-', '-', '-'), check_state=('lnD', '-', '-', '-'), other=('-',)*4)
# rules (README)
J_A, RATIO_A, NEXT_A = 1.0, 0.5, 2
RHO_B = 1e-2
NEXT_C, HP_C = 4, 0.05
R_RES, R_GRID = 0.6, 0.9

# ---------------------------------------------------------------- failure points (copied from analyze_a6)

RE_ABORT = re.compile(r'\[proc\s+\d+\] ABORT: (.*\S)')
RE_REC = re.compile(r'recovery failed at\s+(\d+) points \(step\s+(\d+), stage\s+(\d+)\)')
RE_CLO = re.compile(r'closure of q failed at\s+(\d+) points \(step\s+(\d+), stage\s+(\d+)\)')
RE_BAD = re.compile(r'invalid state at t =\s*(\S+), step\s+(\d+), stage\s+(\d+): (\w+)\(ix, iy, iz\) = '
                    r'\(\s*(-?\d+),\s*(-?\d+),\s*(-?\d+)\) =\s*(\S+)')
RE_NBAD = re.compile(r'\]\s+(\d+) invalid values on this rank')
RE_TRAIL = re.compile(r'#\s+(\d+) failures on this rank')
NONFINITE = 'non-finite value or |ln D| > s_abort'


def stdout_of(run):
    p = run / 'calliope.out.std'
    return p.read_text(errors='replace') if p.exists() else ''


def fail_rows(run, pattern):
    """Rows (token lists) and the sum of the trailing counts of the failure files of the run directory."""
    rows, total, files = [], 0, sorted(run.glob(pattern))
    for f in files:
        for ln in f.read_text().splitlines():
            m = RE_TRAIL.search(ln)
            if m:
                total += int(m.group(1))
            elif ln.strip() and not ln.startswith('#'):
                rows.append(ln.split())
    return rows, total, len(files)


def failure_points(run):
    """dict(cause, step, stage, n_points, n_listed, cells (k, 3) 1-based (ix, iy, iz), vals (k, 4) of FAIL_COLS)."""
    text = stdout_of(run)
    msgs = sorted({m.group(1) for m in RE_ABORT.finditer(text)})
    for cause, rx, pat in (('recovery', RE_REC, 'recovery_fail_p*.dat'), ('closure', RE_CLO, 'closure_fail_p*.dat')):
        ms = [m for m in (rx.search(x) for x in msgs) if m]
        if not ms:
            continue
        npts, step, stage = (int(x) for x in ms[0].groups())
        rows, total, _ = fail_rows(run, pat)
        rows = [r for r in rows if int(r[0]) == step]
        if cause == 'recovery':
            vals = [[float(r[11]), math.sqrt(sum(float(x)**2 for x in r[12:15])),
                     math.sqrt(sum(float(x)**2 for x in r[15:18])), math.sqrt(1 + float(r[18]))] for r in rows]
        else:
            vals = [[float(r[10]), float(r[8]), float(r[9]), float(r[12])] for r in rows]
        return dict(cause=cause, step=step, stage=stage, n_points=npts, n_listed=len(rows),
                    cells=np.array([[int(x) for x in r[2:5]] for r in rows], int).reshape(-1, 3),
                    vals=np.array(vals, float).reshape(-1, 4))
    if NONFINITE in msgs:
        bad = [m.groups() for m in RE_BAD.finditer(text)]
        if bad:
            step, stage = int(bad[0][1]), int(bad[0][2])
            bad = [b for b in bad if int(b[1]) == step]
            return dict(cause='invalid_state', step=step, stage=stage,
                        n_points=sum(int(m.group(1)) for m in RE_NBAD.finditer(text)), n_listed=len(bad),
                        cells=np.array([[int(x) for x in b[4:7]] for b in bad], int).reshape(-1, 3),
                        vals=np.array([[float(b[7]), np.nan, np.nan, np.nan] for b in bad]).reshape(-1, 4),
                        fields=sorted({b[3] for b in bad}))
    return dict(cause='other', step=-1, stage=-1, n_points=0, n_listed=0, cells=np.zeros((0, 3), int),
                vals=np.zeros((0, 4)), message='; '.join(msgs))


# ---------------------------------------------------------------- cells, clusters, profiles

def at(f, c):
    """f (nlx, nlz, nly) at the cell c = (ix, iy, iz)."""
    return f[c[0], c[2], c[1]]


def cell_of(flat, shape):
    """(ix, iy, iz) of a flat index of an array (nlx, nlz, nly)."""
    ix, iz, iy = np.unravel_index(flat, shape)
    return int(ix), int(iy), int(iz)


def cut(f, c, axis, half=HALF_CUT):
    """f along x (axis 0), y (1) or z (2) through the cell c, offsets -half..half (periodic)."""
    o = np.arange(-half, half + 1)
    nx, nz, ny = f.shape
    if axis == 0:
        return f[(c[0] + o) % nx, c[2], c[1]]
    if axis == 1:
        return f[c[0], c[2], (c[1] + o) % ny]
    return f[c[0], (c[2] + o) % nz, c[1]]


def cube(f, c, half=HALF_CUBE):
    o = np.arange(-half, half + 1)
    nx, nz, ny = f.shape
    return f[np.ix_((c[0] + o) % nx, (c[2] + o) % nz, (c[1] + o) % ny)]


def chebyshev(a, b, shape):
    """Periodic Chebyshev distances (len(a), len(b)) between cells a (k, 3) and b (m, 3) on a grid shape (nx, ny, nz)."""
    N = np.array(shape)
    d = np.abs(np.asarray(a)[:, None, :] - np.asarray(b)[None, :, :]) % N
    return np.minimum(d, N - d).max(-1)


def clusters(cells, shape, rmax=CHEB):
    """Single-linkage groups of the cells (k, 3) (0-based (ix, iy, iz), duplicates merged) with the periodic Chebyshev
    distance <= rmax on a grid shape (nx, ny, nz), largest first (ties: smallest first cell). A list of (m, 3)."""
    c = np.unique(np.asarray(cells, int).reshape(-1, 3), axis=0)
    if not len(c):
        return []
    adj = chebyshev(c, c, shape) <= rmax
    lab = -np.ones(len(c), int)
    ng = 0
    for i in range(len(c)):
        if lab[i] >= 0:
            continue
        lab[i] = ng
        stack = [i]
        while stack:
            j = stack.pop()
            new = np.nonzero(adj[j] & (lab < 0))[0]
            lab[new] = ng
            stack.extend(new.tolist())
        ng += 1
    groups = [c[lab == q] for q in range(ng)]
    groups.sort(key=lambda a: (-len(a), tuple(a[0])))
    return groups


def jump(prof, half=HALF_J):
    """max |difference of adjacent values| of a profile centred on the focus, within +-half."""
    m = len(prof)//2
    return float(np.abs(np.diff(prof[m - half:m + half + 1])).max())


def n_ext(prof, half=HALF_J, tol=TOL_EXT):
    """Sign changes of the adjacent differences d_j within +-half, the d_j with |d_j| <= tol max|d_j| left out."""
    m = len(prof)//2
    d = np.diff(prof[m - half:m + half + 1])
    a = np.abs(d)
    if not a.max() > 0:
        return 0
    s = np.sign(d[a > tol*a.max()])
    return int(np.sum(s[1:] != s[:-1]))


def hp_ratio(fs, hps, c, half=HALF_CUBE):
    """sum of var(high-pass parts) over sum of var(fields) on the cube around c."""
    den = sum(float(np.var(cube(f, c, half))) for f in fs)
    num = sum(float(np.var(cube(h, c, half))) for h in hps)
    return num/den if den > 0 else np.nan


def rules(J, NX, hp, ratio, rho):
    """Rules (a), (b0), (b), (c) of the README at one focus: J (3 axes, JQ), NX (3 axes), hp (HP), ratio, rho."""
    J = np.asarray(J)
    ax = int(np.argmax(J[:, 0]))
    Jr = float(J[ax, 0])
    a = bool(ratio >= RATIO_A and Jr >= J_A and NX[ax] <= NEXT_A)
    b0 = bool(rho <= RHO_B)
    return dict(a=a, b0=b0, b=bool(b0 and Jr < J_A), c=bool(max(NX) >= NEXT_C and hp[0] >= HP_C), axis=ax,
                J_rho=Jr, NX_axis=int(NX[ax]))


# ---------------------------------------------------------------- records

class RecordDiag:
    """Fields and indicators of one record on the grid g."""

    def __init__(self, g, theta, kc, s_abort=S_ABORT):
        self.g, self.theta, self.h = g, float(theta), 1 + 4*float(theta)
        self.map = S3.Map(g, theta)
        self.band = (S3.shell_inf(g) > kc//2).astype(float)
        self.s_abort = float(s_abort)

    def fields(self, u):
        g, m = self.g, self.map
        w = m.real(u)
        state_ok = bool(np.all(np.isfinite(w)) and np.abs(w[0]).max() <= self.s_abort)
        D = np.exp(w[0])
        S, B = w[1:4], w[4:7]
        with np.errstate(all='ignore'):
            rho, v, W, nit, ok = S3.recover(self.h, D, S, B, RA.REC_TOL, RA.REC_MAXIT)
        f = dict(state_ok=state_ok, nfail=int((~ok).sum()))
        f['judged'] = state_ok and f['nfail'] == 0
        if not f['judged']:
            return f
        vk = np.array([g.fft(c) for c in v])
        div = g.ifft(1j*(m.kxd*vk[0] + m.kyd*vk[1] + m.kzd*vk[2]))
        vabs = np.sqrt(v[0]**2 + v[1]**2 + v[2]**2)
        _, cf = RA.fast_speed(self.theta, rho, v, B, W)
        vB = v[0]*B[0] + v[1]*B[1] + v[2]*B[2]
        b2 = (B[0]**2 + B[1]**2 + B[2]**2)/W**2 + vB**2
        f.update(w=w, D=D, B=B, rho=rho, v=v, W=W, nit=nit, div=div, vabs=vabs, cf=cf,
                 gap=(1 - vabs)*(1 - cf)/(1 + vabs*cf), sigma=b2/(rho*self.h), lnW=np.log(W), lnrho=np.log(rho),
                 hp=dict(lnD=[g.ifft(u[0]*self.band)], v=[g.ifft(c*self.band) for c in vk],
                         Bperp=[g.ifft(u[4]*self.band), g.ifft(u[5]*self.band)]))
        return f

    @staticmethod
    def dynamic(f):
        sh = f['W'].shape
        return [cell_of(np.argmax(f['W']), sh), cell_of(np.argmin(f['rho']), sh), cell_of(np.argmin(f['w'][0]), sh),
                cell_of(np.argmin(f['div']), sh)]

    @staticmethod
    def focus(f, c):
        """(pv, cuts, J, NX, hp, ratio, dev) at the cell c."""
        w0, v, B, div = f['w'][0], f['v'], f['B'], f['div']
        pv = [at(f['D'], c), at(f['W'], c), at(f['rho'], c), at(f['vabs'], c), at(f['W'], c)*at(f['vabs'], c),
              at(f['sigma'], c), at(f['cf'], c), at(f['gap'], c), at(div, c)]
        prof = (w0, f['lnW'], f['lnrho'], v[0], v[1], v[2], B[0], B[1], B[2], div)
        cuts = np.array([[cut(q, c, ax) for q in prof] for ax in range(3)])
        J = np.array([[jump(cuts[ax, k]) for k in (2, 0, 1)] for ax in range(3)])
        NX = np.array([n_ext(cuts[ax, 0]) for ax in range(3)])
        hp = [hp_ratio([w0], f['hp']['lnD'], c), hp_ratio(list(v), f['hp']['v'], c),
              hp_ratio([B[0], B[1]], f['hp']['Bperp'], c)]
        dmin = float(div.min())
        ratio = float(cube(div, c, HALF_RAT).min())/dmin if dmin < 0 else 0.0
        dev = [at(w0, c) - float(np.median(cube(w0, c))), at(f['lnW'], c) - float(np.median(cube(f['lnW'], c)))]
        return np.array(pv, float), cuts, J, NX, np.array(hp), ratio, np.array(dev)


def read_out3d(run, g):
    """(t, tsc, getter) of the records of run (duplicates in t dropped); getter(i) is the state (7, nkx, nkz, nky)."""
    t, tsc, src = [], [], []
    for d in RO.out3d_dirs(run):
        td = np.atleast_2d(np.loadtxt(d / 'time.dat'))
        fs = [RO.read_records(d / (name + '.dat'), g, len(td)) for name in G.NAMES]
        for r in range(len(td)):
            if t and td[r, 0] == t[-1]:
                continue
            t.append(float(td[r, 0]))
            tsc.append(float(td[r, 1]) if td.shape[1] > 1 else float(td[r, 0]))
            src.append((fs, r))
    return np.array(t), np.array(tsc), lambda i: np.array([f[src[i][1]] for f in src[i][0]])


# ---------------------------------------------------------------- replay

class DiagMap(CS.CheckedMap):
    """CheckedMap that logs each stage at the foci (self.foci and the stage's argmax W); Map.step is not changed,
    so the states are those of Map. self.fail holds the failing points of a stop."""

    def __init__(self, *a, foci=(), **k):
        super().__init__(*a, **k)
        self.foci = [tuple(int(x) for x in c) for c in foci]
        self.log = []
        self.step_no = 0
        self.fail = None
        self._p = None

    def _fail(self, kind, cells, vals):
        self.fail = dict(kind=kind, cells=np.array(cells, int).reshape(-1, 3), vals=np.array(vals, float).reshape(-1, 4))
        self.log.append(dict(step=self.step_no, stage=self.stage, ok=False, kind=kind))

    def prim(self, u):
        try:
            p = super().prim(u)
        except CS.Stop:
            w = self.real(u)
            idx = np.argwhere(~np.all(np.isfinite(w), axis=0) | (np.abs(w[0]) > self.s_abort))
            self._fail('check_state', [(i[0], i[2], i[1]) for i in idx],
                       [(w[0][tuple(i)], np.nan, np.nan, np.nan) for i in idx])
            raise
        except S3.MapError:
            w = self.real(u)
            D, S, B = np.exp(w[0]), w[1:4], w[4:7]
            with np.errstate(all='ignore'):
                _, _, W, _, ok = S3.recover(self.h, D, S, B, self.rec_tol, self.rec_maxit)
            idx = np.argwhere(~ok)
            self._fail('recovery', [(i[0], i[2], i[1]) for i in idx],
                       [(D[tuple(i)], math.sqrt(sum(float(s[tuple(i)])**2 for s in S)),
                         math.sqrt(sum(float(b[tuple(i)])**2 for b in B)), W[tuple(i)]) for i in idx])
            raise
        sh = p['W'].shape
        iw, idm, irm = int(np.argmax(p['W'])), int(np.argmin(p['D'])), int(np.argmin(p['rho']))
        cells = self.foci + [cell_of(iw, sh)]
        vals = np.full((len(cells), len(RV)), np.nan)
        for j, c in enumerate(cells):
            vv = np.array([at(x, c) for x in p['v']])
            Bc = np.array([at(x, c) for x in p['B']])
            Wc, rc = at(p['W'], c), at(p['rho'], c)
            b2 = Bc @ Bc/Wc**2 + (vv @ Bc)**2
            vals[j, :6] = [at(p['D'], c), rc, Wc, math.sqrt(vv @ vv), math.sqrt(sum(at(x, c)**2 for x in p['S'])),
                           b2/(rc*self.h)]
        self.log.append(dict(step=self.step_no, stage=self.stage, ok=True, cells=cells, vals=vals,
                             glob=[p['W'].flat[iw], p['D'].flat[idm], p['rho'].flat[irm]],
                             gcell=[cell_of(iw, sh), cell_of(idm, sh), cell_of(irm, sh)]))
        self._p = p
        return p

    def rhs(self, p):
        e = self.log[-1]
        assert p is self._p and e['ok'], 'rhs of a state that is not the last one recovered'
        th = self.theta
        try:
            r = super().rhs(p)
        except S3.MapError:
            _, rS, _ = S3.drho_dU(self.h, p['rho'], p['v'], p['B'], p['W'])
            v = p['v']
            den = 1.0 + th*p['W']**2*(v[0]*rS[0] + v[1]*rS[1] + v[2]*rS[2])
            idx = np.argwhere(~(den > 0))
            self._fail('closure', [(i[0], i[2], i[1]) for i in idx],
                       [(p['D'][tuple(i)], den[tuple(i)], np.nan, p['W'][tuple(i)]) for i in idx])
            raise
        g = self.g

        def filt(n):
            return self.mask if self.filt_on[n] else 1.0
        q, W, v, u = r['q'], p['W'], p['v'], p['u']
        dl = g.ifft(filt(0)*r['exp'][0])
        dld = g.ifft(-self.rate[0]*u[0])
        parts = []
        for i in range(3):
            hk = g.fft(q*W*v[i])
            parts.append((g.ifft(filt(1 + i)*(r['exp'][1 + i] - hk)), g.ifft(filt(1 + i)*hk),
                          g.ifft(-self.rate[1 + i]*u[1 + i])))
        for j, c in enumerate(e['cells']):
            vv = np.array([at(x, c) for x in v])
            va = math.sqrt(vv @ vv)
            n = vv/va if va > 0 else np.full(3, np.nan)
            Wc, qc = at(W, c), at(q, c)
            _, rS, _ = S3.drho_dU(self.h, np.array(at(p['rho'], c)), vv, np.array([at(x, c) for x in p['B']]),
                                  np.array(Wc))
            den = 1.0 + th*Wc**2*float(vv @ np.array(rS, float))
            Sc = np.array([at(x, c) for x in p['S']])
            e['vals'][j, 6:] = [qc, den, -qc*den/(th*Wc) if th > 0 else np.nan, at(dl, c), at(dld, c), Sc @ n,
                                sum(at(parts[i][0], c)*n[i] for i in range(3)),
                                sum(at(parts[i][1], c)*n[i] for i in range(3)),
                                sum(at(parts[i][2], c)*n[i] for i in range(3))]
        return r


def replay(cj, g, u0, tt, tsc, n0, S, foci, rec_at, s_abort=S_ABORT, map_cls=DiagMap, map_kw=None):
    """Steps n0 + 1 .. S + AFTER of the map from u0 at the time index n0. rec_at(n) is the record of the time index n
    or None. map_cls (a subclass of DiagMap) and map_kw (more keyword arguments of it) choose the map. Returns (map,
    cons rows, [(n, rel L2 per field)], stop or None)."""
    m = map_cls(g, cj['theta'], S3.hyper(cj['c_h']), s_abort=s_abort, foci=foci, **(map_kw or {}))
    dt = cj['dt']
    wts = S3.hermitian_weight(g)
    u = m.filter_state(np.asarray(u0, dtype=complex))
    rows, recs, stop, M0 = [], [], None, None
    for n in range(n0, S + AFTER + 1):
        m.stage, m.step_no = 0, n + 1
        ur = rec_at(n) if n > n0 else None
        if ur is not None:
            recs.append((n, [math.sqrt(float(np.sum(wts*np.abs(u[k] - ur[k])**2))
                                       / max(float(np.sum(wts*np.abs(ur[k])**2)), S3.TINY)) for k in range(S3.NF)]))
        try:
            p = m.prim(u)
            mo = m.monitors(p)
            M0 = mo['M'] if M0 is None else M0
            rows.append(m.cons_row(tt, dt, mo, M0))
            if n == S + AFTER:
                break
            u, _ = m.step(p, tsc, dt, budget=False)
        except (CS.Stop, S3.MapError) as e:
            stop = dict(step=n + 1, stage=m.stage, t=tt, reason=str(e)[:300])
            break
        tt, tsc = tt + dt, tsc + dt
    return m, np.array(rows), recs, stop


def compare_cons(rows, code, dt):
    """(t, rel) of the rows of the map against the rows of the code at the same t (nan without one), COLS of CS."""
    rel = np.full((len(rows), len(CS.COLS)), np.nan)
    for i, r in enumerate(rows):
        j = np.nonzero(np.abs(code[:, 0] - r[0]) <= 1e-3*dt)[0]
        if len(j):
            c = code[j[0]]
            rel[i] = [abs(r[k] - c[k])/max(abs(c[k]), 1e-300) for k in CS.COLS.values()]
    return rel


# ---------------------------------------------------------------- one run

def diag_run(run, s_abort=S_ABORT):
    run = Path(run)
    t0 = time.time()
    cj = json.load(open(run / 'case.json'))
    g = G.Grid(*cj['grid'])
    shape = (g.nlx, g.nly, g.nlz)
    dt = cj['dt']
    fp = failure_points(run)
    S = fp['step']
    t, tsc, get = read_out3d(run, g)
    nrec = len(t)
    nidx = np.rint(t/dt).astype(int)
    rd = RecordDiag(g, cj['theta'], cj['k_c'], s_abort)

    last = None
    for i in range(nrec - 1, -1, -1):
        f = rd.fields(get(i))
        if f['judged']:
            last = i
            break
    groups = clusters(fp['cells'] - 1, shape)[:NCLUS]
    reps = [tuple(int(x) for x in min(gr, key=lambda c: at(f['gap'], c))) for gr in groups] if last is not None else []
    del f

    nf = NDYN + len(reps)
    o = dict(idx=np.zeros((nrec, nf, 3), int), pv=np.full((nrec, nf, len(PV)), np.nan),
             cuts=np.full((nrec, nf, 3, len(CUTS), 2*HALF_CUT + 1), np.nan), J=np.full((nrec, nf, 3, 3), np.nan),
             NX=np.zeros((nrec, nf, 3), int), HP=np.full((nrec, nf, len(HP)), np.nan), RAT=np.full((nrec, nf), np.nan),
             DEV=np.full((nrec, nf, 2), np.nan), glob=np.full((nrec, len(GLOB)), np.nan),
             judged=np.zeros(nrec, bool), state_ok=np.zeros(nrec, bool), nfail=np.zeros(nrec, int))
    for i in range(nrec):
        f = rd.fields(get(i))
        o['judged'][i], o['state_ok'][i], o['nfail'][i] = f['judged'], f['state_ok'], f['nfail']
        if not f['judged']:
            continue
        o['glob'][i] = [f['rho'].min(), f['W'].max(), f['D'].min(), f['div'].min(), f['gap'].min(), f['nit'].max()]
        for j, c in enumerate(rd.dynamic(f) + reps):
            o['idx'][i, j] = c
            o['pv'][i, j], o['cuts'][i, j], o['J'][i, j], o['NX'][i, j], o['HP'][i, j], o['RAT'][i, j], \
                o['DEV'][i, j] = rd.focus(f, c)
        del f
    t1 = time.time()

    meta = dict(case=cj['case'], cause=fp['cause'], S=S, stage=fp['stage'], n_points=fp['n_points'],
                n_listed=fp['n_listed'], fail_cols=FAIL_COLS[fp['cause']], fields=fp.get('fields'),
                message=fp.get('message'), i_last=last, nclus=len(groups), clus_sizes=[len(x) for x in groups],
                reps=reps, dt=dt, T_A=cj.get('T_A'), k_c=cj['k_c'], s_abort=s_abort, DYN=DYN, PV=PV, CUTS=CUTS, JQ=JQ,
                HP=HP, GLOB=GLOB, RV=RV, RG=RG, COLS=list(CS.COLS), HALF_CUT=HALF_CUT, HALF_J=HALF_J,
                HALF_CUBE=HALF_CUBE, HALF_RAT=HALF_RAT, TOL_EXT=TOL_EXT, CHEB=CHEB, BEFORE=BEFORE, AFTER=AFTER,
                sec_records=t1 - t0)
    cons = G.read_table(run / 'conservation.dat')
    o.update(t=t, tsc=tsc, n=nidx, fail_cells=fp['cells'] - 1, fail_vals=fp['vals'], cons=cons,
             clus_cells=np.concatenate(groups) if groups else np.zeros((0, 3), int),
             clus_label=np.concatenate([np.full(len(x), q) for q, x in enumerate(groups)]) if groups
             else np.zeros(0, int))

    cand = np.nonzero(o['judged'] & (nidx <= S - BEFORE))[0]
    if not len(cand):
        cand = np.nonzero(o['judged'] & (nidx <= S - 1))[0]
    if S > 0 and len(cand):
        i0 = int(cand[-1])
        recn = {int(nidx[i]): i for i in range(nrec) if nidx[i0] < nidx[i] <= S + AFTER}
        m, rows, recs, stop = replay(cj, g, get(i0), t[i0], tsc[i0], int(nidx[i0]), S, reps,
                                     lambda n: get(recn[n]) if n in recn else None, s_abort)
        lg = m.log
        nr = len(reps) + 1
        o.update(rp_step=np.array([e['step'] for e in lg]), rp_stage=np.array([e['stage'] for e in lg]),
                 rp_ok=np.array([e['ok'] for e in lg]),
                 rp_glob=np.array([e['glob'] if e['ok'] else [np.nan]*3 for e in lg], float),
                 rp_gcell=np.array([e['gcell'] if e['ok'] else [[-1]*3]*3 for e in lg], int),
                 rp_cells=np.array([e['cells'] if e['ok'] else [[-1]*3]*nr for e in lg], int),
                 rp_vals=np.array([e['vals'] if e['ok'] else np.full((nr, len(RV)), np.nan) for e in lg]),
                 rp_rows=rows, rp_rel=compare_cons(rows, cons, dt),
                 rp_rec_n=np.array([x[0] for x in recs], int), rp_rec_err=np.array([x[1] for x in recs], float))
        ov = None
        if m.fail is not None:
            fc = m.fail['cells']
            o.update(rp_fail_cells=fc, rp_fail_vals=m.fail['vals'])
            code = fp['cells'] - 1
            if len(fc) and len(code):
                d = chebyshev(code, fc, shape).min(1)
                ov = dict(n_code=len(code), n_map=len(fc), same=int((d == 0).sum()), near=int((d <= CHEB).sum()))
            meta['rp_fail_kind'] = m.fail['kind']
        meta.update(i_start=i0, n_start=int(nidx[i0]), rp_stop=stop, rp_overlap=ov, sec_replay=time.time() - t1)
    else:
        meta.update(i_start=None, rp_stop=None)
    meta['seconds'] = time.time() - t0
    o['meta'] = np.array(json.dumps(meta))
    np.savez_compressed(run / 'diag_stop_a6.npz', **o)
    return meta, o


def main():
    for run in sys.argv[1:]:
        meta, o = diag_run(run)
        st = meta['rp_stop']
        print('%s: %d records (%d judged), stop %s step %d stage %d, %d clusters; replay from n %s: %s; %.1f s'
              % (run, len(o['t']), int(o['judged'].sum()), meta['cause'], meta['S'], meta['stage'], meta['nclus'],
                 meta['n_start'] if meta['i_start'] is not None else '-',
                 'stop at step %d stage %d (%s)' % (st['step'], st['stage'], st['reason'][:60]) if st else 'no stop',
                 meta['seconds']), flush=True)


if __name__ == '__main__':
    main()
