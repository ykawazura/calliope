#!/usr/bin/env python3
"""Inputs of A4 and A5 of SRMHD_COMP_ISOTH (the first 3D runs with structure in all directions). The criteria and
the gates are in tests/SRMHD_COMP_ISOTH/README.md (### A4、A5（TSUBAME）, written before the runs); analyze_a4a5.py
applies them. All runs use the hyperdissipation of the rule of A3c (cutoff.hyper_coeff, all fields, exponent 4;
A4b scales it, see below) and a fixed dt.

    python3 gen_a4a5.py [--out DIR]     (default tests/SRMHD_COMP_ISOTH/runs/a4a5)

writes
  DIR/a4a/<state>_N<N>_f<f>  A4a: a smooth nonlinear compressive state (|k_d| <= 1, W_max = 1.5, B0 along
                             (1, 1, 1)), hot (Theta = 1, sigma0 = 1) and cold (0.01, 10), dt = 0.0125/f, 50 f
                             steps (t_end = 0.625): N = 16 and 32 at f = 1, 2, 4, N = 64 at f = 1.
  DIR/a4b/sr_e<eps>          A4b: the hat state (isoth_rhs3d.hat_ic) scaled by eps (Theta = eps^2/2, v = eps v^,
                             B = eps B^), eps = 0.2, 0.1, 0.05, 0.025, 16^3, dt = 0.05, 1/(0.05 eps) steps, with
                             nu_h = eta_h = lmd_h = c_h eps.
  DIR/a4b/parent_e<eps>      the same hat state in MHD_COMP_ISOTH (beta0 = 1), dt = 0.05 eps, the same steps, c_h,
                             no shock viscosity, no SVV; the file exe points at the parent binary s13d.
  DIR/a5a/<state>_a<a>       A5a: two Alfven waves (k_A = (1,0,-1), k_B = (0,1,1)) that run against each other on
                             B0 z, dB/B0 = a = 0.1, 0.05, 0.025, hot (1, 1) and cold (0.01, 10), N = 32,
                             dt = T_A/400, 400 steps.
  DIR/a5b/N<N>_f<f>          A5b: the same waves at a = 0.5, Theta = 1, sigma0 = 1, dt = T_A/(1184 f), 592 f steps
                             (t_end = T_A/2): N = 32 at f = 1, 2, N = 64 and 128 at f = 1; out3d at t = 0, T_A/8,
                             T_A/4, 3 T_A/8, T_A/2 (and the final state again).
  Each run: calliope.in, nproc, ic/, case.json (with "pred", the scalars of the prediction) and, where the numpy
  map (srmhd_rhs3d, isoth_rhs3d) runs, prediction.npz (final state u, budget and cons rows, states kept).
  DIR/gates.json; DIR/cases_1.txt (job 1: all but A5b at N = 64, 128) and DIR/cases_2.txt (A5b at N = 64, 128),
  run directories relative to the root of the repository, by decreasing cost.
Stops with exit 1, after writing everything, if a gate fails (the runs must not be submitted then).
Needs tests/SRMHD_COMP_ISOTH/ref/srmhd_ref.py, so it runs on the local machine (about 35 min; 34 min on 2026-12-03).
"""
import argparse
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'ref'))
import cutoff as K            # noqa: E402
import gen_a1a3 as GA         # noqa: E402
import gen_ic as G            # noqa: E402
import isoth_rhs3d as IR      # noqa: E402
import srmhd_case as C        # noqa: E402
import srmhd_ref as R         # noqa: E402
import srmhd_rhs3d as S3      # noqa: E402

STATES = (('hot', 1.0, 1.0), ('cold', 0.01, 10.0))     # (name, Theta, sigma0) of A4a and A5a
NPROC = {16: 4, 32: 8, 64: 8, 128: 64}
NPROC_A5B = {32: 8, 64: 32, 128: 64}
PARENT_EXE = 'bin/calliope_isoth_tsubame'   # relative to the work dir of the job on TSUBAME (/gs/bs/tgh-26IDS/ua07691/calliope_srmhd)

# A4a
W_MAX = 1.5
DT0, NSTEP0 = 0.0125, 50
A4A_RUNS = ((16, (1, 2, 4)), (32, (1, 2, 4)), (64, (1,)))
# A4b
EPS = (0.2, 0.1, 0.05, 0.025)
TH_HAT = 0.5                    # Theta^; beta0 of the parent = 2 Theta^
DT_SR = 0.05
# A5
KA, PA, PHA = np.array([1.0, 0.0, -1.0]), np.array([0.0, 1.0, 0.0]), 0.3
KB, PB, PHB = np.array([0.0, 1.0, 1.0]), np.array([1.0, 0.0, 0.0]), 1.1
A5A_AMP = (0.1, 0.05, 0.025)
A5A_DIV, A5A_NSTEP = 400, 400   # dt = T_A/400, t_end = T_A
A5B = dict(theta=1.0, sigma=1.0, a=0.5)
A5B_DIV, A5B_NSTEP, A5B_REC = 1184, 592, 148    # dt = T_A/1184, t_end = T_A/2, a record every 148 steps
A5B_RUNS = ((32, 1), (32, 2), (64, 1), (128, 1))

# gates (numpy map)
ROUND = 1e-15                   # rounding of one step relative to the scale (as gen_a3b)
SEED = 1e-12                    # size of the perturbation that measures the amplification
GATE_AMP = 1e-12                # ROUND * amplification
GATE_STEP = 1e-10               # ROUND * amplification * nstep: the rounding that enters at every step
GATE_RATIO = (7.5, 8.5)         # A4a, N = 32: max|col 6|, max|col 12| at dt and dt/2
GATE_TAIL = 1e-8                # A4a, N = 32: energy fraction at |k|_inf >= k_c
GATE_NEW = 1e-3                 # A4a: primitive energy fraction at |k|_inf >= 2 (not in the initial state)
GATE_SD = (3.8, 4.2)            # A4b: ratio of successive differences of the SR solution, eps <= 0.05
GATE_D3 = 1e-5                  # A4b: the last of them and Delta(0.025)
GATE_R2 = (3.6, 4.4)            # A4b: Delta(0.05)/Delta(0.025) of the numpy maps
GATE_R1 = (3.0, 5.0)            # A4b: Delta(0.1)/Delta(0.05)
GATE_DT_PARENT = 0.8            # A4b: parent dt <= 0.8 min dt_adv
GATE_RHO = 0.6                  # A5a: |rho(a/2)| <= 0.6 |rho(a)|
GATE_INT = (5.0, 11.0)          # A5b, N = 32: int|col 6| dt, int|col 12| dt at dt and dt/2
GATE_LAYER = 1e-3               # layer k_c / layer k_c//2: A4b at t_end (SR and parent; the user replaced the
                                # fraction <= 1e-8 by it on 2026-12-03), A5b, N = 32, at every record


# ---------------------------------------------------------------- common

def svec(sc):
    return np.array([sc[0]] + [sc[1]]*3 + [sc[2]]*3)[:, None, None, None]


def tail(g, u, sc):
    """Energy fraction (layer_energy with the scales sc) at |k|_inf >= k_c (k_c of the 2/3 mask; ln D, not
    filtered, has modes beyond it) over |k|_inf >= 1."""
    le = S3.layer_energy(g, u, sc)
    return float(le[K.kmax_of(g):].sum()/le[1:].sum())


def layer_ratio(g, u, sc):
    """Energy of the layer |k|_inf = k_c over that of |k|_inf = k_c//2 (no pile-up at the cutoff if small)."""
    le = S3.layer_energy(g, u, sc)
    kc = K.kmax_of(g)
    return float(le[kc]/le[kc//2])


def seed(g, sc, rng):
    """A random perturbation of size SEED (in units of the scales) that the code can hold: real fields, S and B
    masked, B divergence free."""
    s = svec(sc)[:, 0, 0, 0]
    d = [g.fft(SEED*s[n]*rng.standard_normal(g.X.shape)) for n in range(S3.NF)]
    d[1:4] = [x*g.mask for x in d[1:4]]
    d[4:7] = list(g.project_divfree([x*g.mask for x in d[4:7]]))
    return np.array(d)


def amplification(m, u0, uend, dt, n, sc, rng):
    """max|du(t_end)|/max|du(0)| (in units of the scales) for a perturbation of size SEED: rerun the map."""
    d0 = seed(m.g, sc, rng)
    if isinstance(m, IR.ParentMap):
        u1 = m.run(u0 + d0, dt, n)['u']
    else:
        u1 = m.run(u0 + d0, dt, n, budget=False)['u']
    s = svec(sc)
    return float((np.abs(u1 - uend)/s).max()/(np.abs(d0)/s).max())


def round_fails(amp, n):
    fails = []
    if not ROUND*amp <= GATE_AMP:
        fails.append('rounding: ROUND*amp = %.3g' % (ROUND*amp))
    if not ROUND*amp*n <= GATE_STEP:
        fails.append('rounding of every step: ROUND*amp*nstep = %.3g' % (ROUND*amp*n))
    return fails


def write_sr(path, g, nproc, dt, nstep, theta, u0, info, header, phys, diag=None):
    """gen_a1a3.write_run with diagnostics_parameters (out3d of A5b); conservation.dat and budget.dat at every
    step."""
    assert dt < GA.dt_adv(g), (path, dt, GA.dt_adv(g))
    kw = dict(diag=diag) if diag else {}
    C.write_case(path, nproc=nproc, header=header, box=dict(nlx=g.nlx, nly=g.nly, nlz=g.nlz),
                 time=dict(dt=dt, nstep=nstep), phys=dict(dict(theta=theta), **phys),
                 sr_diag=dict(write_intvl_cons=0.0, budget=True), ic=('restart', {}), **kw)
    G.write_restart(os.path.join(path, 'ic'), g, u0[0], tuple(u0[1:4]), tuple(u0[4:7]))
    info = dict(info, grid=[g.nlx, g.nly, g.nlz], nproc=nproc, dt=dt, nstep=nstep)
    with open(os.path.join(path, 'case.json'), 'w') as f:
        json.dump(info, f, indent=1)
    return nstep*g.ntot


def add_pred(path, pred, **arrays):
    cj = json.load(open(path / 'case.json'))
    cj['pred'] = pred
    with open(path / 'case.json', 'w') as f:
        json.dump(cj, f, indent=1)
    if arrays:
        np.savez_compressed(path / 'prediction.npz', **arrays)


def sr_arrays(out, keep_states=False):
    a = dict(u=out['u'], budget=out['budget'], cons=out['cons'])
    if keep_states:
        steps = sorted(out['kept'])
        a.update(kept_steps=np.array(steps), kept=np.array([out['kept'][i] for i in steps]))
    return a


def in_range(x, lohi):
    return lohi[0] <= x <= lohi[1]


# ---------------------------------------------------------------- rule at N = 16

def rule16():
    """The rule of A3c was fixed by the scan of README (N = 32, 64, 128); A4a and A4b also use N = 16 (k_c = 5).
    Gate: with the damping of the rule, the semi-discrete growth rate of the cutoff blocks k >= k_max of the 18 A3
    backgrounds is negative at N = 16 (closure filter on, as the code). The blocks k <= k_max - 1 hold the
    parametric instability of the resolved wavenumbers (physical, README A3c); their maximum is recorded."""
    g = G.Grid(16, 2, 2)
    rate = K.rate_fn(g)
    kmax, ks = K.blocks(16)
    worst = {True: (-math.inf, None, None), False: (-math.inf, None, None)}
    for c in K.A3_CASES:
        w = K.Wave(*c)
        for k in ks:
            L, mm, _ = K.block_of(w, 16, k, kmax, closure_filter=True)
            gd = float(np.max(np.linalg.eigvals(L - np.diag(rate(mm))).real))
            if gd > worst[k >= kmax][0]:
                worst[k >= kmax] = (gd, w.name, k)
    cut, res = worst[True], worst[False]
    fails = [] if cut[0] < 0 else ['N = 16: damped growth rate of the cutoff blocks %.4g (%s, block %d)' % cut]
    return dict(gamma_cut=cut[0], case_cut=cut[1], block_cut=cut[2], gamma_resolved=res[0], case_resolved=res[1],
                block_resolved=res[2], c_h=K.hyper_coeff(G.Grid(16, 16, 16)), k_c=K.kcut_of(g), gate_fails=fails)


# ---------------------------------------------------------------- A4a

def a4a_prim(g, theta, sigma):
    """ln rho, v, B of A4a: isoth_rhs3d.hat_ic with v scaled to max|v| = sqrt(1 - 1/W_MAX^2) and
    B = B0 ((1,1,1)/sqrt(3) + curl A), B0 = sqrt(sigma0 h)."""
    lnr, v, B = IR.hat_ic(g)
    v = np.array(v)
    vmax = math.sqrt(1 - 1/W_MAX**2)
    v = v*vmax/np.sqrt((v**2).sum(0)).max()
    B0 = math.sqrt(sigma*R.enthalpy(theta))
    return lnr, v, B0*np.array(B), B0


def prim_new(m, u, B0):
    """Energy fraction of (ln rho, v, B/B0) at |k|_inf >= 2 over |k|_inf >= 1: the modes the nonlinear terms
    made (the initial primitive fields have |k_d| <= 1)."""
    p = m.prim(u)
    g = m.g
    f = [np.log(p['rho'])] + list(p['v']) + [b/B0 for b in p['B']]
    e = sum(np.abs(g.fft(x))**2 for x in f)*S3.hermitian_weight(g)
    lp = np.bincount(S3.shell_inf(g).ravel(), weights=e.ravel())
    return float(lp[2:].sum()/lp[1:].sum())


def gen_a4a(out, rng):
    runs, recs = [], []
    for name, th, sig in STATES:
        maxe = {}
        for N, fs in A4A_RUNS:
            g = G.Grid(N, N, N)
            ch = K.hyper_coeff(g)
            lnr, v, B, B0 = a4a_prim(g, th, sig)
            lk, sk, bk = G.state_from_prim(g, th, np.exp(lnr), tuple(v), tuple(B))
            m = S3.Map(g, th, S3.hyper(ch))
            u0 = m.state(lk, sk, bk)
            sS = R.enthalpy(th)*W_MAX**2 + B0**2
            sc = [1.0, sS, math.sqrt(sS)]
            for f in fs:
                t0 = time.time()
                dt, n = DT0/f, NSTEP0*f
                case = '%s_N%d_f%d' % (name, N, f)
                path = out / 'a4a' / case
                info = dict(test='A4a', case=case, state=name, theta=th, sigma0=sig, B0=B0, W_max0=W_MAX, N=N, f=f,
                            c_h=ch, k_c=K.kmax_of(g), scales=sc, t_end=n*dt)
                cost = write_sr(path, g, NPROC[N], dt, n, th, u0, info,
                                'A4a %s: smooth nonlinear compressive state, N = %d, dt = %.6g, %d steps'
                                % (case, N, dt, n), S3.hyper(ch))
                o = m.run(u0, dt, n)
                amp = amplification(m, u0, o['u'], dt, n, sc, rng)
                b = o['budget']
                pr = m.prim(o['u'])
                pred = dict(amp=amp, tail=tail(g, o['u'], sc), new=prim_new(m, o['u'], B0),
                            max6=float(np.abs(b[:, 5]).max()), max12=float(np.abs(b[:, 11]).max()),
                            W_max=float(pr['W'].max()), rho_min=float(pr['rho'].min()),
                            M_diss=float(b[:, 4].sum()*dt/o['cons'][0, 2]))
                add_pred(path, pred, **sr_arrays(o))
                maxe[N, f] = (pred['max6'], pred['max12'])
                fails = round_fails(amp, n)
                if N >= 32 and not pred['tail'] <= GATE_TAIL:
                    fails.append('tail %.3g' % pred['tail'])
                if N == 32 and f == 1 and not pred['new'] >= GATE_NEW:
                    fails.append('new-mode fraction %.3g' % pred['new'])
                recs.append(dict(case=case, nstep=n, gate_fails=fails, **pred))
                runs.append((cost, path))
                print('  A4a %-16s amp %.3g tail %.2e new %.2e max6 %.3e max12 %.3e W_max %.3f rho_min %.3f  %.0fs'
                      % (case, amp, pred['tail'], pred['new'], pred['max6'], pred['max12'], pred['W_max'],
                         pred['rho_min'], time.time() - t0), flush=True)
        for N, fs in A4A_RUNS:
            if len(fs) < 3:
                continue
            rat = [[maxe[N, fs[i]][j]/maxe[N, fs[i + 1]][j] for i in range(2)] for j in range(2)]
            fails = []
            if N == 32 and not all(in_range(x, GATE_RATIO) for r in rat for x in r):
                fails.append('O(dt^3) ratios %s' % rat)
            recs.append(dict(case='%s_N%d ratios' % (name, N), ratio6=rat[0], ratio12=rat[1], gate_fails=fails))
            print('  A4a %s N = %d: max|col 6| ratios %.3f %.3f, max|col 12| ratios %.3f %.3f %s'
                  % (name, N, *rat[0], *rat[1], '; '.join(fails)), flush=True)
    return runs, recs


# ---------------------------------------------------------------- A4b

def hat_fields(p, eps):
    """(ln rho, v/eps, B/eps) of the primitives p; eps = 1 for the parent."""
    return np.log(p['rho']), p['v']/eps, p['B']/eps


def field_diff(a, b):
    return max(float(np.abs(x - y).max()) for x, y in zip(a, b))


def gen_a4b(out, rng):
    g = G.Grid(16, 16, 16)
    ch = K.hyper_coeff(g)
    lnr, vh, Bh = IR.hat_ic(g)
    rho = np.exp(lnr)
    runs, recs, hat, delta = [], [], {}, {}
    for eps in EPS:
        t0 = time.time()
        n = round(1/(eps*DT_SR))
        th = eps**2*TH_HAT
        # SR
        msr = S3.Map(g, th, S3.hyper(ch*eps))
        u0 = msr.state(*G.state_from_prim(g, th, rho, tuple(eps*c for c in vh), tuple(eps*c for c in Bh)))
        sc = [1.0, eps, eps]
        case = 'sr_e%g' % eps
        path = out / 'a4b' / case
        info = dict(test='A4b', case=case, code='SR', eps=eps, theta=th, theta_hat=TH_HAT, c_h=ch, nu_h=ch*eps,
                    scales=sc, t_end=n*DT_SR)
        cost = write_sr(path, g, NPROC[16], DT_SR, n, th, u0, info,
                        'A4b %s: hat state scaled by eps = %g, dt = %g, %d steps' % (case, eps, DT_SR, n),
                        S3.hyper(ch*eps))
        o = msr.run(u0, DT_SR, n)
        amp = amplification(msr, u0, o['u'], DT_SR, n, sc, rng)
        psr = msr.prim(o['u'])
        pred = dict(amp=amp, tail=tail(g, o['u'], sc), layer_ratio=layer_ratio(g, o['u'], sc),
                    W_max=float(psr['W'].max()))
        add_pred(path, pred, **sr_arrays(o))
        fails = round_fails(amp, n)
        if not pred['layer_ratio'] <= GATE_LAYER:
            fails.append('layer ratio %.3g' % pred['layer_ratio'])
        recs.append(dict(case=case, nstep=n, gate_fails=fails, **pred))
        runs.append((cost, path))
        # parent
        mpa = IR.ParentMap(g, TH_HAT, S3.hyper(ch))
        lkP, mkP, bkP = IR.PG.state_from_real(g, lnr, vh, Bh)
        u0p = mpa.state(lkP, mkP, bkP)
        dtp = DT_SR*eps
        casep = 'parent_e%g' % eps
        pathp = out / 'a4b' / casep
        IR.PC.write_case(str(pathp), nproc=NPROC[16],
                         header='A4b %s: MHD_COMP_ISOTH, hat state, beta0 = %g, dt = %g, %d steps'
                                % (casep, 2*TH_HAT, dtp, n),
                         box=dict(nlx=16, nly=16, nlz=16), time=dict(dt=dtp, nstep=n),
                         phys=dict(beta0=2*TH_HAT, **S3.hyper(ch)), shock=dict(C_shock=0.0, C_eta=0.0),
                         svv=dict(svv_eps0=0.0), ic=('restart', {}))
        IR.PG.write_restart(str(pathp / 'ic'), g, lkP, mkP, bkP)
        (pathp / 'exe').write_text(PARENT_EXE + '\n')
        scp = [1.0, 1.0, 1.0]
        with open(pathp / 'case.json', 'w') as f:
            json.dump(dict(test='A4b', case=casep, code='parent', eps=eps, beta0=2*TH_HAT, c_h=ch, scales=scp,
                           t_end=n*dtp, grid=[16, 16, 16], nproc=NPROC[16], dt=dtp, nstep=n, exe=PARENT_EXE),
                      f, indent=1)
        op = mpa.run(u0p, dtp, n)
        ampp = amplification(mpa, u0p, op['u'], dtp, n, scp, rng)
        ppa = mpa.prim(op['u'])
        dmin = float(op['dt_adv'].min())
        predp = dict(amp=ampp, tail=tail(g, op['u'], scp), layer_ratio=layer_ratio(g, op['u'], scp), dt_adv_min=dmin)
        add_pred(pathp, predp, u=op['u'], dt_adv=op['dt_adv'], speeds=op['speeds'])
        fails = round_fails(ampp, n)
        if not dtp <= GATE_DT_PARENT*dmin:
            fails.append('parent dt %.4g > %.1f min dt_adv %.4g' % (dtp, GATE_DT_PARENT, dmin))
        if not predp['layer_ratio'] <= GATE_LAYER:
            fails.append('layer ratio %.3g' % predp['layer_ratio'])
        recs.append(dict(case=casep, nstep=n, gate_fails=fails, **predp))
        runs.append((n*g.ntot, pathp))
        hat[eps] = hat_fields(psr, eps)
        delta[eps], parts = IR.prim_diff(g, psr, ppa, eps)
        print('  A4b eps %-6g n %4d Delta %.4e (%s)  amp SR %.3g parent %.3g  tail %.2e %.2e  layer k_c/(k_c//2) '
              '%.2e %.2e  parent dt/dt_adv %.3f  %.0fs'
              % (eps, n, delta[eps], ' '.join('%.3e' % x for x in parts), amp, ampp, pred['tail'], predp['tail'],
                 pred['layer_ratio'], predp['layer_ratio'], dtp/dmin, time.time() - t0), flush=True)
    sd = [field_diff(hat[a], hat[b]) for a, b in zip(EPS[:-1], EPS[1:])]
    sdr = [sd[i]/sd[i + 1] for i in range(len(sd) - 1)]
    r1 = delta[0.1]/delta[0.05]
    r2 = delta[0.05]/delta[0.025]
    fails = []
    if not in_range(sdr[-1], GATE_SD):
        fails.append('SR successive-difference ratio %.4f' % sdr[-1])
    if not (sd[-1] >= GATE_D3 and delta[0.025] >= GATE_D3):
        fails.append('size: last successive difference %.3g, Delta(0.025) %.3g' % (sd[-1], delta[0.025]))
    if not in_range(r2, GATE_R2):
        fails.append('r2 %.4f' % r2)
    if not in_range(r1, GATE_R1):
        fails.append('r1 %.4f' % r1)
    recs.append(dict(case='limit', delta={str(e): delta[e] for e in EPS}, r1=r1, r2=r2, sd=sd, sd_ratio=sdr,
                     gate_fails=fails))
    print('  A4b r1 %.4f r2 %.4f, SR successive differences %s ratios %s %s'
          % (r1, r2, ' '.join('%.3e' % x for x in sd), ' '.join('%.4f' % x for x in sdr), '; '.join(fails)))
    return runs, recs


# ---------------------------------------------------------------- A5

def alfven_vec(th, B0, k, pol):
    """dv/dB (along pol) of the Alfven eigenvector with lambda > 0 (it runs along +k) of the state at rest, rho = 1,
    B = B0 z, in the frame e1 = k/|k|, e3 = pol (pol is normal to k and to B0 z), and lambda."""
    e1 = k/np.linalg.norm(k)
    e3 = pol/np.linalg.norm(pol)
    e2 = np.cross(e3, e1)
    Bv = np.array([0.0, 0.0, B0])
    Bk = (Bv @ e1, Bv @ e2, Bv @ e3)
    assert abs(Bk[2]) < 1e-14
    lam, r = R.eigensystem(th, 1.0, (0.0, 0.0, 0.0), Bk)
    lam, r = lam.real, r.real
    va = math.sqrt(R.alfven_speed2(B0**2/R.enthalpy(th)))
    i = int(np.argmin(np.abs(lam - va*abs(Bk[0])/B0)))
    vec = r[:, i]/r[5, i]
    assert np.abs(vec[[0, 1, 2, 4]]).max() < 1e-12, vec
    return float(vec[3]), float(lam[i])


def a5_setup(N, th, sig, a):
    """Grid, map, initial state, scales, T_A and the two waves (dv/dB, lambda) of A5: rho = 1, B = B0 z +
    a B0 pol cos(k.x + phase), v = a B0 (dv/dB) pol cos(k.x + phase) for (k_A, y, 0.3) and (k_B, x, 1.1)."""
    g = G.Grid(N, N, N)
    ch = K.hyper_coeff(g)
    h = R.enthalpy(th)
    B0 = math.sqrt(sig*h)
    v = np.zeros((3,) + g.X.shape)
    B = np.zeros((3,) + g.X.shape)
    B[2] += B0
    waves = []
    for k, pol, ph in ((KA, PA, PHA), (KB, PB, PHB)):
        rv, lam = alfven_vec(th, B0, k, pol)
        c = np.cos(k[0]*g.X + k[1]*g.Y + k[2]*g.Z + ph)
        for d in range(3):
            v[d] += a*B0*rv*pol[d]*c
            B[d] += a*B0*pol[d]*c
        waves.append(dict(k=k.tolist(), pol=pol.tolist(), phase=ph, dv_dB=rv, lam=lam))
    lk, sk, bk = G.state_from_prim(g, th, np.ones(g.X.shape), tuple(v), tuple(B))
    m = S3.Map(g, th, S3.hyper(ch))
    W = 1/math.sqrt(1 - float(np.sqrt((v**2).sum(0)).max())**2)
    sS = h*W**2 + B0**2
    TA = 2*math.pi/math.sqrt(R.alfven_speed2(sig))
    info = dict(theta=th, sigma0=sig, a=a, B0=B0, W0=W, T_A=TA, c_h=ch, k_c=K.kmax_of(g), waves=waves,
                scales=[1.0, sS, math.sqrt(sS)])
    return g, m, m.state(lk, sk, bk), info


def mode110(u, sc):
    """The 7 coefficients of k = k_A + k_B = (1, 1, 0) (index (kx, kz, ky) = (1, 0, 1)) in units of the scales."""
    return u[:, 1, 0, 1]/svec(sc)[:, 0, 0, 0]


def gen_a5a(out, rng):
    runs, recs = [], []
    for name, th, sig in STATES:
        cs = {}
        for a in A5A_AMP:
            t0 = time.time()
            g, m, u0, info = a5_setup(32, th, sig, a)
            dt, n = info['T_A']/A5A_DIV, A5A_NSTEP
            case = '%s_a%g' % (name, a)
            path = out / 'a5a' / case
            sc = info['scales']
            info.update(test='A5a', case=case, state=name, N=32, t_end=n*dt)
            cost = write_sr(path, g, NPROC[32], dt, n, th, u0, info,
                            'A5a %s: counter-propagating Alfven waves, dB/B0 = %g, dt = T_A/%d, %d steps'
                            % (case, a, A5A_DIV, n), S3.hyper(info['c_h']))
            o = m.run(u0, dt, n)
            amp = amplification(m, u0, o['u'], dt, n, sc, rng)
            c = mode110(o['u'], sc)
            cs[a] = c
            pr = m.prim(o['u'])
            pred = dict(amp=amp, tail=tail(g, o['u'], sc), c110_re=c.real.tolist(), c110_im=c.imag.tolist(),
                        W_max=float(pr['W'].max()), rho_min=float(pr['rho'].min()))
            add_pred(path, pred, **sr_arrays(o))
            fails = round_fails(amp, n)
            if not pred['tail'] <= GATE_TAIL:
                fails.append('tail %.3g' % pred['tail'])
            recs.append(dict(case=case, nstep=n, gate_fails=fails, amp=amp, tail=pred['tail'],
                             c110_norm=float(np.linalg.norm(c)), W_max=pred['W_max'], rho_min=pred['rho_min']))
            runs.append((cost, path))
            print('  A5a %-12s T_A %.4f dt %.5f amp %.3g tail %.2e |c110| %.3e W_max %.4f  %.0fs'
                  % (case, info['T_A'], dt, amp, pred['tail'], np.linalg.norm(c), pred['W_max'], time.time() - t0),
                  flush=True)
        rho = {}
        for a1, a2 in zip(A5A_AMP[:-1], A5A_AMP[1:]):
            x1, x2 = cs[a1]/a1**2, cs[a2]/a2**2
            rho[a1] = float(np.linalg.norm(x1 - x2)/np.linalg.norm(x2))
        fails = []
        if not abs(rho[A5A_AMP[1]]) <= GATE_RHO*abs(rho[A5A_AMP[0]]):
            fails.append('rho(%g) %.3g, rho(%g) %.3g' % (A5A_AMP[0], rho[A5A_AMP[0]], A5A_AMP[1], rho[A5A_AMP[1]]))
        recs.append(dict(case='%s amplitude scaling' % name, rho={str(k): v for k, v in rho.items()},
                         gate_fails=fails))
        print('  A5a %s rho(%g) %.4e rho(%g) %.4e ratio %.4f %s'
              % (name, A5A_AMP[0], rho[A5A_AMP[0]], A5A_AMP[1], rho[A5A_AMP[1]],
                 rho[A5A_AMP[1]]/rho[A5A_AMP[0]], '; '.join(fails)), flush=True)
    return runs, recs


def gen_a5b(out, rng):
    runs1, runs2, recs, ints = [], [], [], {}
    for N, f in A5B_RUNS:
        t0 = time.time()
        g, m, u0, info = a5_setup(N, A5B['theta'], A5B['sigma'], A5B['a'])
        TA = info['T_A']
        dt, n = TA/(A5B_DIV*f), A5B_NSTEP*f
        # out3d after the steps 148 f, 296 f, ... (check_write_now: floor(tt/I) changes in the next step) and at
        # t = 0; I = 148.1 dt(f = 1) is 0.1 step away from the boundaries
        intvl = (A5B_REC + 0.1)*TA/A5B_DIV
        keep = [A5B_REC*f*j for j in range(A5B_NSTEP//A5B_REC + 1)]
        case = 'N%d_f%d' % (N, f)
        path = out / 'a5b' / case
        sc = info['scales']
        info.update(test='A5b', case=case, N=N, f=f, t_end=n*dt, write_intvl_3D=intvl, record_steps=keep)
        cost = write_sr(path, g, NPROC_A5B[N], dt, n, A5B['theta'], u0, info,
                        'A5b %s: counter-propagating Alfven waves, dB/B0 = %g, dt = T_A/%d, %d steps, out3d'
                        % (case, A5B['a'], A5B_DIV*f, n), S3.hyper(info['c_h']), diag=dict(write_intvl_3D=intvl))
        if N > 32:
            runs2.append((cost, path))
            print('  A5b %-8s dt %.6f (dt_adv %.6f) T_A %.4f W0 %.4f, no prediction' % (
                case, dt, GA.dt_adv(g), TA, info['W0']), flush=True)
            continue
        runs1.append((cost, path))
        o = m.run(u0, dt, n, keep=set(keep[:-1]))
        o['kept'][n] = o['u']
        amp = amplification(m, u0, o['u'], dt, n, sc, rng)
        b = o['budget']
        lay = [layer_ratio(g, o['kept'][i], sc) for i in keep]
        pr = m.prim(o['u'])
        pred = dict(amp=amp, int6=float(np.abs(b[:, 5]).sum()*dt), int12=float(np.abs(b[:, 11]).sum()*dt),
                    max6=float(np.abs(b[:, 5]).max()), max12=float(np.abs(b[:, 11]).max()), layer_ratio=lay,
                    tail=tail(g, o['u'], sc), W_max=float(pr['W'].max()), rho_min=float(pr['rho'].min()))
        add_pred(path, pred, **sr_arrays(o, keep_states=True))
        ints[f] = (pred['int6'], pred['int12'])
        fails = round_fails(amp, n)
        if not max(lay) <= GATE_LAYER:
            fails.append('layer ratio %.3g' % max(lay))
        recs.append(dict(case=case, nstep=n, gate_fails=fails, **pred))
        print('  A5b %-8s dt %.6f amp %.3g int6 %.3e int12 %.3e layer k_c/(k_c//2) %s W_max %.4f rho_min %.4f'
              '  %.0fs' % (case, dt, amp, pred['int6'], pred['int12'], ' '.join('%.2e' % x for x in lay),
                           pred['W_max'], pred['rho_min'], time.time() - t0), flush=True)
    rat = [ints[1][j]/ints[2][j] for j in range(2)]
    fails = [] if all(in_range(x, GATE_INT) for x in rat) else ['int ratios %s' % rat]
    recs.append(dict(case='N32 ratios', int6_ratio=rat[0], int12_ratio=rat[1], gate_fails=fails))
    print('  A5b N = 32: int|col 6| ratio %.3f, int|col 12| ratio %.3f %s' % (*rat, '; '.join(fails)), flush=True)
    return runs1, runs2, recs


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default=str(REPO / 'tests/SRMHD_COMP_ISOTH/runs/a4a5'))
    args = ap.parse_args()
    out = Path(args.out).resolve()
    if out.exists() and any(out.iterdir()):
        sys.exit('%s exists and is not empty' % out)
    rng = np.random.default_rng(20261203)
    r16 = rule16()
    print('rule at N = 16: c_h = %.10g; damped growth rate, cutoff blocks %.4f (%s, block %s), resolved blocks %.5f '
          '(%s, block %s) %s' % (r16['c_h'], r16['gamma_cut'], r16['case_cut'], r16['block_cut'],
                                 r16['gamma_resolved'], r16['case_resolved'], r16['block_resolved'],
                                 '; '.join(r16['gate_fails'])), flush=True)
    ra, ga = gen_a4a(out, rng)
    rb, gb = gen_a4b(out, rng)
    rc, gc = gen_a5a(out, rng)
    rd1, rd2, gd = gen_a5b(out, rng)
    gates = dict(rule16=r16, a4a=ga, a4b=gb, a5a=gc, a5b=gd)
    (out / 'gates.json').write_text(json.dumps(gates, indent=1))
    job1 = sorted(ra + rb + rc + rd1, key=lambda x: -x[0])
    job2 = sorted(rd2, key=lambda x: -x[0])
    for name, rr in (('cases_1.txt', job1), ('cases_2.txt', job2)):
        (out / name).write_text('\n'.join(os.path.relpath(p, REPO) for _, p in rr) + '\n')
    for name, rr in (('a4a', ra), ('a4b', rb), ('a5a', rc), ('a5b job 1', rd1), ('a5b job 2', rd2)):
        steps = sum(json.load(open(p / 'case.json'))['nstep'] for _, p in rr)
        print('%s: %d runs, %d steps, %.3g cell-steps' % (name, len(rr), steps, sum(c for c, _ in rr)))
    for name, rr in (('job 1', job1), ('job 2', job2)):
        print('%s: %d runs, %.3g cell-steps' % (name, len(rr), sum(c for c, _ in rr)))
    nfail = len(r16['gate_fails']) + sum(len(r['gate_fails']) for grp in (ga, gb, gc, gd) for r in grp)
    print('gate failures: %d' % nfail)
    for grp in (ga, gb, gc, gd):
        for r in grp:
            if r['gate_fails']:
                print('  %s: %s' % (r['case'], '; '.join(r['gate_fails'])))
    sys.exit(1 if nfail else 0)


if __name__ == '__main__':
    main()
