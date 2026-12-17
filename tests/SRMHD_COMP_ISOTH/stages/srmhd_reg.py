#!/usr/bin/env python3
"""Regularization candidates of stage 0 (README, 正則化の候補) on the numpy copy of the map (srmhd_rhs3d.Map).

RegMap adds, after Map.rhs, the terms of the README to the seven right-hand sides (the heat-bath q of Map is
computed from the v1 terms only):
    viscosity nu (real space), Delta = 2 pi/N:
        sensor 'R'  : nu = min(C2 Delta, C1 Delta^2 <max(0, -div v)>), div v = sum_d F^-1[i k_d F(v_d) M]
        sensor 'RJ' : J = max over the neighbours of |ln rho - ln rho_nb|, phi = min(1, max(0, 2 J - 1)),
                      nu = C2 Delta <phi>
        sensor 'const' (tests only): nu = C2 Delta
      <f>: 3-point maximum along y, z, x, then [1, 2, 1]/4 along y, z, x (get_zeta and pass_1d of
      src/model/MHD_COMP_ISOTH/shock_viscosity.F90, shock_nmax = shock_nsmooth = 1), on the active directions
    momentum   : d_t S_i += sum_j d_j(nu d_j S_i)
    induction  : E += nu J, J = curl B, so d_t B += -curl(nu J)
    density    : form 'D': d_t ln D += div(nu grad D)/D;  form 'L': d_t ln D += div(nu grad ln D)
    floor      : d_t ln D += max(0, ln(rho_f/rho))/tau_f, tau_f = Delta (cells with rho < rho_f)
The derivatives use the k_d of Map (Nyquist set to 0); none of these terms is causal.

RegMap is a check_stop_a6.CheckedMap (check_state before each recovery), so a run stops as the code would.
With no sensor and no floor, RegMap.rhs returns Map.rhs unchanged.

    python3 srmhd_reg.py run RUN OUT [--cand NAME] [--m M] [--nmax N]
    python3 srmhd_reg.py batch PHASE[+PHASE...] --runs RUNS --out OUT [--cands A,B] [--procs P] [--list]
PHASE: 01 (v1, 16 runs), 01r (the 10 runs of the stopped groups of 01 again, into 01r/, for the bitwise
repeatability), 0a (v1 at dt/m, after 01), 0b1 (10 floorless candidates, 32^3), 0b2 (the floor candidates F1e-4,
F1e-3 and --cands combined with them, 32^3), 0b3 (--cands at 64^3). Phases joined by '+' share one pool; the jobs
run in a fresh process each (maxtasksperchild = 1, as a single 'run'), the largest expected grid-point steps first.
Candidate names: R<C1>-<C2><form> (R4-0.5L), RJ<form> (RJD), F<rho_f> (F1e-4), joined by '+' (R4-0.5L+F1e-3).
"""
import os

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')
# numpy asks for huge pages of its large arrays with madvise; on the TSUBAME login node (THP 'always', defrag
# 'madvise') 10 steps at 64^3 took 10.9 s of system time with it and 0.6 s without (2026-12-04). Values unchanged.
os.environ.setdefault('NUMPY_MADVISE_HUGEPAGE', '0')

import argparse        # noqa: E402
import json            # noqa: E402
import math            # noqa: E402
import sys             # noqa: E402
import time            # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np     # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gen_ic as G                           # noqa: E402
import srmhd_rhs3d as S3                     # noqa: E402
from check_stop_a6 import CheckedMap, Stop   # noqa: E402

GROUPS_STOP = ('cold_A0.3', 'cold_A1', 'cold_A2', 'hot_A1', 'hot_A2')
GROUPS_DONE = ('cold_A0.1', 'hot_A0.1', 'hot_A0.3')
STATS = ('nu_max', 'frac', 'RlnD_max', 'eps_reg', 'floor_n', 'floor_M', 'floor_E')


def parse_cand(name):
    """Keyword arguments of RegMap for a candidate name (None or 'v1': no regularization)."""
    if name in (None, '', 'v1'):
        return {}
    kw = {}
    for part in name.split('+'):
        if part.startswith('RJ'):
            kw.update(sensor='RJ', C2=0.5, form=part[2:])
        elif part.startswith('R'):
            c1, rest = part[1:].split('-')
            kw.update(sensor='R', C1=float(c1), C2=float(rest[:-1]), form=rest[-1])
        elif part.startswith('F'):
            kw.update(rho_floor=float(part[1:]))
        else:
            raise ValueError('candidate %s' % name)
    return kw


class RegMap(CheckedMap):
    """Map + check_state + the regularization of the README. Statistics of the right-hand side are computed
    when want_stats is set (the next call of rhs only) and left in last_stats. stage_budget adds eps_reg and
    dM/dt_reg of the regularization terms, and with regularization budget_row writes them as columns 21-22 (the
    budget.dat of v2, README v2: 入力と出力)."""

    NBGT = 10

    def __init__(self, g, theta, dissip=None, sensor=None, C1=4.0, C2=0.5, form='L', rho_floor=None,
                 s_abort=100.0, **k):
        super().__init__(g, theta, dissip, s_abort=s_abort, **k)
        if sensor not in (None, 'R', 'RJ', 'const'):
            raise ValueError('sensor %s' % sensor)
        if form not in ('D', 'L'):
            raise ValueError('form %s' % form)
        self.sensor, self.C1, self.C2, self.form = sensor, float(C1), float(C2), form
        self.rho_floor = None if rho_floor is None else float(rho_floor)
        # real arrays are (nlx, nlz, nly): axis 0 = x, 1 = z, 2 = y; passes along y, z, x (active: n > 2)
        act = [(ax, L/n) for ax, L, n in ((2, g.Ly, g.nly), (1, g.Lz, g.nlz), (0, g.Lx, g.nlx)) if n > 2]
        self.axes = [ax for ax, _ in act]
        self.Delta = act[0][1]
        if any(abs(d - self.Delta) > 1e-12*self.Delta for _, d in act):
            raise ValueError('Delta differs between the active directions')
        self.tau_f = self.Delta
        self.reg_on = sensor is not None or rho_floor is not None
        self.want_stats = False
        self.last_stats = None

    def smooth(self, f):
        """<f>: the max passes, then the [1, 2, 1]/4 passes, as pass_1d."""
        for op in ('m', 's'):
            for ax in self.axes:
                a, b = np.roll(f, 1, axis=ax), np.roll(f, -1, axis=ax)
                f = np.maximum(np.maximum(a, f), b) if op == 'm' else 0.5*(f + 0.5*(a + b))
        return f

    def viscosity(self, p):
        Dl = self.Delta
        if self.sensor == 'const':
            return np.full(p['D'].shape, self.C2*Dl)
        if self.sensor == 'R':
            F, Fi, v = self.g.fft, self.g.ifft, p['v']
            div = Fi(1j*(self.kxd*F(v[0]) + self.kyd*F(v[1]) + self.kzd*F(v[2]))*self.mask)
            return np.minimum(self.C2*Dl, self.C1*Dl*Dl*self.smooth(np.maximum(0.0, -div)))
        lr = np.log(p['rho'])
        J = np.zeros(lr.shape)
        for ax in self.axes:
            for s in (1, -1):
                J = np.maximum(J, np.abs(np.roll(lr, s, axis=ax) - lr))
        return self.C2*Dl*self.smooth(np.clip(2.0*J - 1.0, 0.0, 1.0))

    def reg_terms(self, p):
        """Fourier right-hand sides of the regularization (7, nkx, nkz, nky), the real R_lnD, nu and the floor
        source (real, or None)."""
        F, Fi = self.g.fft, self.g.ifft
        kd = (self.kxd, self.kyd, self.kzd)
        u = p['u']
        add = np.zeros_like(u)
        RlnD = np.zeros(p['D'].shape)
        nu, src = None, None
        if self.sensor is not None:
            nu = self.viscosity(p)
            for i in range(3):
                add[1 + i] = sum(1j*kd[j]*F(nu*Fi(1j*kd[j]*u[1 + i])) for j in range(3))
            Jk = (1j*(kd[1]*u[6] - kd[2]*u[5]), 1j*(kd[2]*u[4] - kd[0]*u[6]), 1j*(kd[0]*u[5] - kd[1]*u[4]))
            Ek = [F(nu*Fi(a)) for a in Jk]
            add[4] = -1j*(kd[1]*Ek[2] - kd[2]*Ek[1])
            add[5] = -1j*(kd[2]*Ek[0] - kd[0]*Ek[2])
            add[6] = -1j*(kd[0]*Ek[1] - kd[1]*Ek[0])
            if self.form == 'D':
                Dk = F(p['D'])
                acc = sum(1j*kd[d]*F(nu*Fi(1j*kd[d]*Dk)) for d in range(3))
                RlnD = Fi(acc)/p['D']
                add[0] = F(RlnD)
            else:
                acc = sum(1j*kd[d]*F(nu*Fi(1j*kd[d]*u[0])) for d in range(3))
                add[0] = acc
                if self.want_stats:
                    RlnD = Fi(acc)
        if self.rho_floor is not None:
            rho = p['rho']
            low = rho < self.rho_floor
            src = np.where(low, np.log(self.rho_floor/np.where(low, rho, 1.0)), 0.0)/self.tau_f
            add[0] = add[0] + F(src)
            RlnD = RlnD + src
        return add, RlnD, nu, src

    def rhs(self, p):
        r = super().rhs(p)
        if not self.reg_on:
            return r
        add, RlnD, nu, src = self.reg_terms(p)
        r['exp'] = r['exp'] + add
        r['reg'] = add
        if self.want_stats:
            self.want_stats = False
            self.last_stats = self.stats(p, add, RlnD, nu, src)
        return r

    def reg_budget(self, p, add):
        """(eps_reg, dM/dt_reg) of the terms add at the primitives p: int (dE/dU).R dV and int D R_0 dV, with R the
        terms filtered as stage_budget filters the right-hand side (the same masks as eps_N)."""
        g = self.g
        D = p['D']
        eD, eS, eB = S3.dE_dU(self.theta, p['rho'], p['v'], p['B'], p['W'])
        gr = [g.ifft((self.mask if self.filt_on[n] else 1.0)*add[n]) for n in range(S3.NF)]
        eps = float(np.sum(D*eD*gr[0] + eS[0]*gr[1] + eS[1]*gr[2] + eS[2]*gr[3]
                           + eB[0]*gr[4] + eB[1]*gr[5] + eB[2]*gr[6]))*self.dV
        return eps, float(np.sum(D*gr[0]))*self.dV

    def stage_budget(self, p, r):
        """Map.stage_budget and (eps_reg, dM/dt_reg) of the regularization terms of r (0, 0 without them)."""
        b = super().stage_budget(p, r)
        return np.concatenate([b, self.reg_budget(p, r['reg']) if 'reg' in r else (0.0, 0.0)])

    def budget_row(self, t, dt, m0, m1, bgt):
        """Map.budget_row (20 columns), and with regularization eps_reg and dM/dt_reg (columns 21-22)."""
        row = S3.Map.budget_row(t, dt, m0, m1, bgt)
        return row + [bgt[8], bgt[9]] if self.reg_on else row

    def stats(self, p, add, RlnD, nu, src):
        """nu_max, frac (nu > 0), max|R_lnD|, eps_reg = int (dE/dU).R dV (R filtered as stage_budget), and the
        floor: cells, int D src dV, int D eD src dV."""
        g = self.g
        st = dict(nu_max=0.0, frac=0.0, RlnD_max=float(np.max(np.abs(RlnD))), eps_reg=self.reg_budget(p, add)[0],
                  floor_n=0.0, floor_M=0.0, floor_E=0.0)
        if nu is not None:
            st['nu_max'] = float(nu.max())
            st['frac'] = float(np.count_nonzero(nu > 0))/g.ntot
        if src is not None:
            D = p['D']
            eD = S3.dE_dU(self.theta, p['rho'], p['v'], p['B'], p['W'])[0]
            st['floor_n'] = float(np.count_nonzero(src > 0))
            st['floor_M'] = float(np.sum(D*src))*self.dV
            st['floor_E'] = float(np.sum(D*eD*src))*self.dV
        return [st[k] for k in STATS]


def run_case(run, cand=None, m_div=1, nmax=None, s_abort=100.0):
    """A run of RUN (case.json, ic/) with candidate cand at dt/m_div, nstep*m_div steps (2 T_A) or nmax.
    Returns a dict: rows (conservation.dat rows at the start of each step and at the end), stats (stage 1 of
    each completed step), stop (step, stage, t, reason of the first stop, or None) and meta."""
    run = Path(run)
    cj = json.load(open(run / 'case.json'))
    g = G.Grid(*cj['grid'])
    m = RegMap(g, cj['theta'], S3.hyper(cj['c_h']), s_abort=s_abort, **parse_cand(cand))
    lk, sk, bk, tt = G.read_restart(str(run / 'ic'), g)
    u = m.filter_state(np.asarray(m.state(lk, sk, bk), dtype=complex))
    dt = cj['dt']/m_div
    n = cj['nstep']*m_div if nmax is None else min(int(nmax), cj['nstep']*m_div)
    rows, sts, stop, M0, tsc = [], [], None, None, 0.0
    t0 = time.time()
    for istep in range(n + 1):
        m.stage = 0
        try:
            p = m.prim(u)
            mo = m.monitors(p)
            M0 = mo['M'] if M0 is None else M0
            rows.append(m.cons_row(tt, dt, mo, M0))
            if istep == n:
                break
            m.want_stats = m.reg_on
            u, _ = m.step(p, tsc, dt, budget=False)
            if m.reg_on:
                sts.append(m.last_stats)
        except (Stop, S3.MapError) as e:
            stop = dict(step=istep + 1, stage=m.stage, t=tt, reason=str(e)[:400])
            break
        tt, tsc = tt + dt, tsc + dt
    meta = dict(case=cj['case'], cand=cand or 'v1', reg=parse_cand(cand), m=m_div, dt=dt, n=n, N=cj['N'],
                T_A=cj['T_A'], theta=cj['theta'], steps_done=len(rows) - 1 if stop is None else stop['step'] - 1,
                stop=stop, wall=time.time() - t0, Delta=m.Delta)
    return dict(rows=np.array(rows), stats=np.array(sts).reshape(-1, len(STATS)), meta=meta)


def out_paths(out):
    """<out>.npz and <out>.json. The suffix is appended, not replaced: Path.with_suffix would take '.3_N32_m1' of
    'cold_A0.3_N32_m1' as the suffix and give the groups A0.1 and A0.3 the same file."""
    return Path(str(out) + '.npz'), Path(str(out) + '.json')


def save(res, out):
    npz, js = out_paths(out)
    npz.parent.mkdir(parents=True, exist_ok=True)
    np.savez(npz, rows=res['rows'], stats=res['stats'])
    js.write_text(json.dumps(res['meta'], indent=1))


def _job(j):
    if out_paths(j['out'])[1].exists():
        return j['out'], 'exists', 0.0
    res = run_case(j['run'], j['cand'], j.get('m', 1), j.get('nmax'))
    save(res, j['out'])
    return j['out'], res['meta']['stop'], res['meta']['wall']


def run_pool(js, procs, log):
    """Runs the jobs js in a pool of procs processes (a fresh process each) and appends one line per job to log."""
    import multiprocessing as mp
    log = Path(log)
    log.parent.mkdir(parents=True, exist_ok=True)
    with mp.get_context('spawn').Pool(procs, maxtasksperchild=1) as pool, open(log, 'a') as f:
        f.write('# %s %d jobs, %d processes\n' % (time.strftime('%F %T'), len(js), procs))
        f.flush()
        for name, stop, wall in pool.imap_unordered(_job, js):
            f.write('%s %s wall %.1f s  %s\n' % (time.strftime('%T'), name, wall, json.dumps(stop)))
            f.flush()
        f.write('# done %s\n' % time.strftime('%F %T'))


def order(j):
    """Sort key of a job: the largest expected grid-point steps first (nmax, or 2 T_A = 26 N m steps at f = 1),
    then the completed groups (they run to the end), then the larger m."""
    return (-(j['nmax'] or 26*j['N']*j['m'])*j['N']**3, j['run'].split('/')[-1].split('_N')[0] not in GROUPS_DONE,
            -j['m'])


def jobs(phase, runs, out, cands=None):
    runs, out = Path(runs), Path(out)

    def job(grp, N, cand, m=1, nmax=None):
        name = '%s_N%d_m%d' % (grp, N, m)
        return dict(run=str(runs / ('%s_N%d_f1' % (grp, N))), cand=cand, m=m, nmax=nmax,
                    out=str(out / phase / (cand or 'v1') / name), N=N)
    js = []
    if phase == '01':
        js = [job(grp, N, None) for grp in GROUPS_STOP + GROUPS_DONE for N in (32, 64)]
    elif phase == '01r':
        js = [job(grp, N, None) for grp in GROUPS_STOP for N in (32, 64)]
    elif phase == '0a':
        for grp in GROUPS_STOP:
            for N in (32, 64):
                ref = json.loads(out_paths(out / '01' / 'v1' / ('%s_N%d_m1' % (grp, N)))[1].read_text())
                if ref['stop'] is None:
                    raise RuntimeError('%s N = %d did not stop in 01' % (grp, N))
                ms = (2, 4, 8) if (grp, N) == ('cold_A0.3', 64) else (2, 4, 8, 16)
                for m in ms:
                    js.append(job(grp, N, None, m, int(math.ceil(3*ref['stop']['t']/(ref['dt']/m) - 1e-9))))
    elif phase == '0b1':
        names = ['R%g-%g%s' % (c1, c2, f) for c1 in (1, 4) for c2 in (0.25, 0.5) for f in 'DL']
        names += ['RJD', 'RJL']
        js = [job(grp, 32, c) for c in names for grp in GROUPS_STOP + GROUPS_DONE]
    elif phase == '0b2':
        names = ['F1e-4', 'F1e-3'] + ['%s+F%s' % (c, f) for c in (cands or []) for f in ('1e-4', '1e-3')]
        js = [job(grp, 32, c) for c in names for grp in GROUPS_STOP + GROUPS_DONE]
    elif phase == '0b3':
        js = [job(grp, 64, c) for c in (cands or []) for grp in GROUPS_STOP + GROUPS_DONE]
    else:
        raise ValueError('phase %s' % phase)
    for j in js:
        parse_cand(j['cand'])
    js.sort(key=order)
    return js


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='cmd', required=True)
    a = sub.add_parser('run')
    a.add_argument('run')
    a.add_argument('out')
    a.add_argument('--cand')
    a.add_argument('--m', type=int, default=1)
    a.add_argument('--nmax', type=int)
    b = sub.add_parser('batch')
    b.add_argument('phase')
    b.add_argument('--runs', required=True)
    b.add_argument('--out', required=True)
    b.add_argument('--cands')
    b.add_argument('--procs', type=int, default=8)
    b.add_argument('--list', action='store_true')
    args = ap.parse_args()
    if args.cmd == 'run':
        res = run_case(args.run, args.cand, args.m, args.nmax)
        save(res, args.out)
        print(json.dumps(res['meta']))
        return
    js = [j for ph in args.phase.split('+')
          for j in jobs(ph, args.runs, args.out, args.cands.split(',') if args.cands else None)]
    js.sort(key=order)
    if args.list:
        for j in js:
            print(j['out'], j['cand'], j['m'], j['nmax'])
        print(len(js), 'jobs')
        return
    run_pool(js, args.procs, Path(args.out) / args.phase / 'log.txt')


if __name__ == '__main__':
    main()
