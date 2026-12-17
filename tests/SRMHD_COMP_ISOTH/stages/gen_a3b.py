#!/usr/bin/env python3
"""Inputs of A3b and A3c of SRMHD_COMP_ISOTH (the truncation instability at the 2/3 cutoff, after A3 passed
12/18). The criteria and the gates are in tests/SRMHD_COMP_ISOTH/README.md (written before the runs);
analyze_a3b.py applies them.

    python3 gen_a3b.py [--out DIR]     (default tests/SRMHD_COMP_ISOTH/runs/a3b)

writes
  DIR/a3b_short/<case>/n<k>  A3b(i): the six cold A3 cases that failed, at phase V t_end = 0.7 pi, n0, 2 n0, 4 n0
                             steps (n0 = ceil(t_end/(dx/4)) as in A3), no dissipation; prediction.json as A3.
  DIR/a3b_rate/<case>_N<N>   A3b(ii): the six cases and hot, sigma0 = 10, eta = 1 at N = 32, 64, no dissipation,
                             dt = dx/16; the CP wave plus the leading eigenvector of the discrete step map of the
                             cutoff block (cutoff.py) with rho_max - rho_min = 1e-10, up to the time at which it
                             reaches 1e-4 by the predicted rate. case.json holds gamma_pred.
  DIR/a3c/<case>/n<k>        A3c: the 18 A3 cases at V t_end = 2.5 pi, n0, 2 n0, 4 n0, with the hyperdissipation
                             of the rule (cutoff.hyper_coeff, all fields, exponent 4); prediction.json is the
                             reduced ODE with the damping at k = 1 and holds ref_state, the same ODE at dt(4 n0)/8,
                             which replaces the exact wave in the error e.
  DIR/gates.json, DIR/cases.txt (run directories relative to the root of the repository, by decreasing cost).
Stops with exit 1, after writing everything, if a gate fails (the runs must not be submitted then).
Needs tests/SRMHD_COMP_ISOTH/ref/srmhd_ref.py, so it runs on the local machine.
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
import analyze_a1a3 as A      # noqa: E402
import analyze_a3b as AB      # noqa: E402
import cutoff as K            # noqa: E402
import gen_a1a3 as GA         # noqa: E402
import gen_ic as G            # noqa: E402
import srmhd_ref as R         # noqa: E402

N1D = GA.N1D
PHASE_SHORT = 0.7*math.pi       # A3b(i): V t_end (not a multiple of pi, see gen_a1a3.PHASE)
ROUND = 1e-15                   # size of the rounding that seeds the cutoff mode
GATE_AMP = 1e-12                # amplification * ROUND
GATE_STEP = 1e-10               # ROUND * sum_{j<n} e^{gamma dt j}: the rounding that enters at every step
GATE_AMP_A3C = 120.0            # A3c: amplification with the dissipation of the rule (e^4.77 of the scan)
GATE_E4 = 1e-9                  # A3b(i): e_pred(4 n0), so that the ratio is checked (A3 floor 1e-10)
RATIO = A.RATIO
DRHO0 = 1e-10                   # A3b(ii): rho_max - rho_min of the seed
DRHO_END = 1e-4                 # A3b(ii): t_end from the predicted growth
REF_DIV = 8                     # A3c: ref_state at dt(4 n0)/REF_DIV
GATE_FIT = AB.TOL_RATE/3        # A3b(ii): |slope of the linear prediction of the spread/gamma_pred - 1|


def acc_round(gamma, dt, n):
    """sum_{j<n} e^{gamma dt j} (= n for gamma <= 0, bounded by n for gamma < 0): growth of the rounding that enters at
    every step."""
    x = gamma*dt
    return float(n) if x <= 0 else math.expm1(n*x)/math.expm1(x)


def wave_ic(w, g):
    rho, v, B = R.cp_alfven_fields(w.theta, 1.0, w.B0, w.eta, g.X)
    return G.state_from_prim(g, w.theta, rho, v, B)


def wave_info(w, test, name, run, t_end, n0):
    vmax = [0.0, w.V*w.eta, 0.0]
    Bmax = [w.B0, w.eta*w.B0, 0.0]
    return dict(test=test, case=name, run=run, theta=w.theta, rho0=1.0, B0=w.B0, eta=w.eta, sigma0=w.sig, V=w.V,
                W0=1/math.sqrt(1 - (w.V*w.eta)**2),
                scales=GA.scales(w.theta, 1.0, np.array(vmax), np.array(Bmax)), t_end=t_end, n0=n0)


def e_pred(cj, g, state, ref):
    """e of analyze_a1a3.check_a3_run for a run that ends exactly on the prediction."""
    s = A.scale_vec(cj['scales'])
    Uref = A.helical_fields(g, ref) if ref is not None else A.cp_exact(cj, g, cj['nstep']*cj['dt'])
    nw = A.wave_norm(Uref, s)
    return float(np.sqrt(np.sum(np.abs((A.helical_fields(g, state) - Uref)/s[:, None, None, None])**2))/nw)


def helical_set(out, sub, w, phase, test, damp, rate, phys):
    """Three runs (n0, 2 n0, 4 n0) of the CP wave with the prediction; returns (runs, gate record)."""
    g = G.Grid(N1D, 2, 2)
    lk, sk, bk = wave_ic(w, g)
    st0 = GA.helical_state(lk, sk, bk)
    t_end = phase/w.V
    n0 = math.ceil(t_end/((g.Lx/g.nlx)/4))
    ref = None
    if damp is not None:
        ref = GA.helical_run(w.theta, st0, t_end/(4*n0*REF_DIV), 4*n0*REF_DIV, damp=damp)['state']
    runs, es, amps = [], [], []
    for k in (1, 2, 4):
        n = k*n0
        dt = t_end/n
        path = out / sub / w.name / ('n%d' % k)
        info = wave_info(w, test, w.name, path.name, t_end, n0)
        if phys:
            info['dissipation'] = phys
        cost = GA.write_run(path, g, 1, dt, n, w.theta, lk, sk, bk, info, 0.0, True,
                            '%s %s: CP Alfven wave, V = %.17g, %d steps of dt = t_end/%d%s'
                            % (test, w.name, w.V, n, n, ', hyperdissipation of the rule' if phys else ''),
                            phys=phys)
        pr = GA.helical_run(w.theta, st0, dt, n, damp=damp)
        if ref is not None:
            pr['ref_state'] = ref
        with open(path / 'prediction.json', 'w') as f:
            json.dump(pr, f)
        cj = json.load(open(path / 'case.json'))
        es.append(e_pred(cj, g, pr['state'], ref))
        gam = K.gamma_disc(w, N1D, dt, rate)
        amp = math.exp(max(gam[0], 0.0)*t_end)
        amps.append(dict(n=n, gamma=gam[0], block=gam[1], amp=amp, step=ROUND*acc_round(gam[0], dt, n)))
        runs.append((cost, path))
    rp = [es[i]/es[i + 1] for i in range(2)]
    rec = dict(case=w.name, t_end=t_end, n0=n0, e_pred=es, ratio_pred=rp, growth=amps)
    fails = []
    for a in amps:
        if not a['amp']*ROUND <= GATE_AMP:
            fails.append('amplification %.3g at n = %d' % (a['amp'], a['n']))
        if not a['step'] < GATE_STEP:
            fails.append('rounding of every step %.3g at n = %d' % (a['step'], a['n']))
        if test == 'A3c' and not a['amp'] <= GATE_AMP_A3C:
            fails.append('amplification %.3g > %g at n = %d' % (a['amp'], GATE_AMP_A3C, a['n']))
    for x in rp:
        if not RATIO[0] <= x <= RATIO[1]:
            fails.append('ratio_pred %.4g' % x)
    if test == 'A3b(i)' and not es[2] > GATE_E4:
        fails.append('e_pred(4 n0) %.3g' % es[2])
    rec['gate_fails'] = fails
    return runs, rec


def gen_short(out):
    runs, recs = [], []
    for c in K.A3_FAILED:
        r, rec = helical_set(out, 'a3b_short', K.Wave(*c), PHASE_SHORT, 'A3b(i)', None, None, None)
        runs += r
        recs.append(rec)
    return runs, recs


def gen_a3c(out):
    g = G.Grid(N1D, 2, 2)
    ch = K.hyper_coeff(g)
    rate = K.rate_fn(g)
    r1 = float(rate(1.0))
    phys = dict(nu=0.0, eta=0.0, lmd=0.0, nu_h=ch, eta_h=ch, lmd_h=ch, nu_h_exp=K.NEXP, eta_h_exp=K.NEXP,
                lmd_h_exp=K.NEXP)
    runs, recs = [], []
    for c in K.A3_CASES:
        r, rec = helical_set(out, 'a3c', K.Wave(*c), GA.PHASE, 'A3c', (r1, r1), rate, phys)
        runs += r
        recs.append(rec)
    return runs, recs, dict(c_h=ch, k_c=K.kcut_of(g), k2_max=K.k2max_of(g), rate_k1=r1, nexp=K.NEXP, alpha=K.ALPHA)


def rho_spread(w, g, fields, eps):
    """rho_max - rho_min on the grid of the CP wave plus eps * fields (lnD, Sx, Sy, Sz, By, Bz), by the recovery."""
    rho, v, B = R.cp_alfven_fields(w.theta, 1.0, w.B0, w.eta, g.X)
    D, S, _ = R.prim_to_cons(w.theta, rho, v, B)
    lnD = np.log(D) + eps*fields[0]
    S = [S[i] + eps*fields[1 + i] for i in range(3)]
    B = [B[0], B[1] + eps*fields[4], B[2] + eps*fields[5]]
    out = np.empty(g.X.shape)
    for idx in np.ndindex(g.X.shape):
        r = R.recover(w.theta, math.exp(lnD[idx]), tuple(x[idx] for x in S), tuple(x[idx] for x in B))
        if not r['ok']:
            raise RuntimeError('recovery failed in the seed of %s at %s' % (w.name, idx))
        out[idx] = r['rho']
    return float(out.max() - out.min())


def gen_rate(out):
    runs, recs = [], []
    for c in K.A3_FAILED + [('hot', 10, 1.0)]:
        w = K.Wave(*c)
        for N in (32, 64):
            g = G.Grid(N, 2, 2)
            dt = (g.Lx/g.nlx)/16
            gp, kb, vec, m, keep = K.gamma_disc(w, N, dt)
            gs, ks = K.gamma_sd(w, N)
            kmax = K.kmax_of(g)
            f = K.mode_fields(g, vec, m, keep)
            fmax = max(float(np.max(np.abs(x))) for x in f)
            f = [x/fmax for x in f]
            eps = 1e-6
            amp = DRHO0*eps/rho_spread(w, g, f, eps)
            # S and B of the seed are at |k| <= kmax: outside the mask only the rounding of the FFT, which the
            # mask removes as apply_filter would (ln D is not masked)
            fk = [g.fft(amp*x) for x in f]
            leak = max(float(np.max(np.abs(x*(1 - g.mask)))/np.max(np.abs(x))) for x in fk[1:])
            assert leak < 1e-13, (w.name, leak)
            lk, sk, bk = wave_ic(w, g)
            lk = lk + fk[0]
            sk = tuple(sk[i] + g.mask*fk[1 + i] for i in range(3))
            bk = (bk[0], bk[1] + g.mask*fk[4], bk[2] + g.mask*fk[5])
            n = math.ceil(math.log(DRHO_END/DRHO0)/gp/dt)
            name = '%s_N%d' % (w.name, N)
            path = out / 'a3b_rate' / name
            mu = np.linalg.eigvals(K.step_map(w, *w.block(kb, kmax)[:2], dt))
            mu = mu[np.argmax(np.abs(mu))]
            # rho_max - rho_min of the seeded mode at every row of conservation.dat, linear in the amplitude
            spread = K.rho_series(w, g, dt, n, vec, m, keep, mu)*amp/fmax
            gfit, nsel = AB.fit_rate(dt*np.arange(n + 1), spread)
            info = wave_info(w, 'A3b(ii)', name, path.name, n*dt, None)
            info.update(N=N, kmax=kmax, block=kb, gamma_pred=gp, gamma_sd=gs, block_sd=ks,
                        omega_lab=float(np.angle(mu)/dt - kb*w.V), seed_amp=amp, drho0=DRHO0, drho_end=DRHO_END,
                        window=[1e-8, 1e-5])
            cost = GA.write_run(path, g, 1, dt, n, w.theta, lk, sk, bk, info, 0.0, False,
                                'A3b(ii) %s: CP Alfven wave + cutoff eigenvector (block %d, gamma_pred = %.10g), '
                                '%d steps of dt = dx/16' % (name, kb, gp, n))
            with open(path / 'prediction.json', 'w') as fo:
                json.dump(dict(spread=spread.tolist()), fo)
            fails = []
            if kb != kmax or ks != kmax:
                fails.append('leading block %d (sd %d), kmax %d' % (kb, ks, kmax))
            if not abs(spread[0]/DRHO0 - 1) < 1e-4:
                fails.append('linear spread at t = 0 is %.6g' % spread[0])
            if not (nsel >= AB.MIN_ROWS and spread.max() >= AB.WINDOW[1]):
                fails.append('window: %d rows, max spread %.3g' % (nsel, spread.max()))
            if not abs(gfit/gp - 1) <= GATE_FIT:
                fails.append('slope of the linear prediction/gamma_pred - 1 = %.3g' % (gfit/gp - 1))
            recs.append(dict(case=name, gamma_pred=gp, gamma_sd=gs, rel=gp/gs - 1, block=kb, nstep=n, t_end=n*dt,
                             omega_lab=info['omega_lab'], seed_amp=amp, fit_bias=gfit/gp - 1, rows=nsel,
                             gate_fails=fails))
            runs.append((cost, path))
    return runs, recs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default=str(REPO / 'tests/SRMHD_COMP_ISOTH/runs/a3b'))
    args = ap.parse_args()
    out = Path(args.out).resolve()
    if out.exists() and any(out.iterdir()):
        sys.exit('%s exists and is not empty' % out)
    r1, g1 = gen_short(out)
    r2, g2 = gen_rate(out)
    r3, g3, diss = gen_a3c(out)
    gates = dict(a3b_short=g1, a3b_rate=g2, a3c=g3, dissipation=diss)
    (out / 'gates.json').write_text(json.dumps(gates, indent=1))
    runs = sorted(r1 + r2 + r3, key=lambda x: -x[0])
    (out / 'cases.txt').write_text('\n'.join(os.path.relpath(p, REPO) for _, p in runs) + '\n')

    print('A3b(i): case, e_pred (n0, 2n0, 4n0), ratio_pred, max amplification, max rounding of every step')
    for r in g1:
        print('  %-20s %s  %s  %.3g  %.3g  %s' % (
            r['case'], ' '.join('%.2e' % x for x in r['e_pred']), ' '.join('%.3f' % x for x in r['ratio_pred']),
            max(a['amp'] for a in r['growth']), max(a['step'] for a in r['growth']), '; '.join(r['gate_fails'])))
    print('A3b(ii): case, gamma_pred, gamma_pred/gamma_sd - 1, block, omega_lab, nstep, rows in the window, '
          'slope of the linear prediction/gamma_pred - 1')
    for r in g2:
        print('  %-24s %.8f  %+.2e  %d  %+.4f  %d  %d  %+.2e %s' % (
            r['case'], r['gamma_pred'], r['rel'], r['block'], r['omega_lab'], r['nstep'], r['rows'], r['fit_bias'],
            '; '.join(r['gate_fails'])))
    print('A3c (c_h = %.10g, k_c = %g, k2_max = %g, rate at k = 1 = %.3g): case, e_pred, ratio_pred, max gamma '
          '(block), max amplification, max rounding of every step' % (diss['c_h'], diss['k_c'], diss['k2_max'],
                                                                      diss['rate_k1']))
    for r in g3:
        gm = max(r['growth'], key=lambda a: a['gamma'])
        print('  %-20s %s  %s  %.4f(%d)  %.3g  %.3g  %s' % (
            r['case'], ' '.join('%.2e' % x for x in r['e_pred']), ' '.join('%.3f' % x for x in r['ratio_pred']),
            gm['gamma'], gm['block'], max(a['amp'] for a in r['growth']), max(a['step'] for a in r['growth']),
            '; '.join(r['gate_fails'])))
    for name, rr in (('a3b_short', r1), ('a3b_rate', r2), ('a3c', r3)):
        steps = sum(json.load(open(p / 'case.json'))['nstep'] for _, p in rr)
        print('%s: %d runs, %d steps, %.3g cell-steps' % (name, len(rr), steps, sum(c for c, _ in rr)))
    nfail = sum(len(r['gate_fails']) for grp in (g1, g2, g3) for r in grp)
    print('%d runs in %s; gate failures: %d' % (len(runs), out / 'cases.txt', nfail))
    sys.exit(1 if nfail else 0)


if __name__ == '__main__':
    main()
