#!/usr/bin/env python3
"""Dry run of analyze_a3b.py on fabricated output (no Calliope run): the checks must pass on output that follows
the predictions and fail on output that is broken on purpose.

    python3 test_analyze_a3b.py WORK     (WORK: an empty or absent directory)

Runs gen_a3b.py into WORK/gen, copies a few cases to WORK/ok and WORK/bad and writes their output files:
  A3b(i), A3c  restart/, conservation.dat and budget.dat = prediction.json (test_analyze_a1a3.fake_a3);
  A3b(ii)      conservation.dat with rho_min, rho_max = 1 -+ s/2, s = the linear prediction of rho_max - rho_min
               (prediction.json, which holds the sampling wobble of the mode on the grid).
The broken copies add 1e-9 s_lnD cos(k_c x) to ln D (A3b(i): the cutoff mode, outside the helical class), add
1e-8 s_B cos 2x to By (A3c, test_analyze_a1a3.fake_a3), and multiply s by e^{0.03 gamma_pred t} (A3b(ii)).
"""
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_a1a3 as A        # noqa: E402
import gen_ic as G              # noqa: E402
import test_analyze_a1a3 as T   # noqa: E402

SHORT = ('cp_cold_s1_eta1', 'cp_cold_s100_eta0.5')
A3C = ('cp_hot_s10_eta1', 'cp_cold_s1_eta1')
RATE = ('cp_cold_s100_eta0.5_N32', 'cp_hot_s10_eta1_N64')
SHIFT = 0.03        # A3b(ii), broken copy: relative change of the growth rate


def fake_short(run, bad):
    T.fake_a3(run, False)
    if bad:
        cj = json.load(open(run / 'case.json'))
        g = A.grid_of(cj)
        lk, sk, bk, tt = G.read_restart(run / 'restart', g)
        kc = int(round(np.abs(g.kx.ravel())[g.mask[:, 0, 0] > 0].max()))     # largest kept |kx| (Lx = 2 pi)
        c = 0.5e-9*A.scale_vec(cj['scales'])[0]
        lk = lk.copy()
        lk[kc, 0, 0] += c
        lk[-kc, 0, 0] += c
        G.write_restart(run / 'restart', g, lk, sk, bk, tt=tt)


def fake_a3c(run, bad):
    T.fake_a3(run, bad)


def fake_rate(run, bad):
    cj = json.load(open(run / 'case.json'))
    g = A.grid_of(cj)
    n, dt = cj['nstep'], cj['dt']
    lk, sk, bk, _ = G.read_restart(run / 'ic', g)
    G.write_restart(run / 'restart', g, lk, sk, bk)
    T.common(run, cj, n*dt)
    t = dt*np.arange(n + 1)
    s = np.array(json.load(open(run / 'prediction.json'))['spread'])
    if bad:
        s = s*np.exp(SHIFT*cj['gamma_pred']*t)
    cons = np.ones((n + 1, 27))
    cons[:, 0] = t
    cons[:, 1] = dt
    cons[:, 3] = 0.0
    cons[:, 17] = 1 - s/2
    cons[:, 18] = 1 + s/2
    np.savetxt(run / 'conservation.dat', cons, header='fake', fmt='%26.17e')


def build(work, gen, name, bad):
    root = work / name
    for t, cases, fake in (('a3b_short', SHORT, fake_short), ('a3c', A3C, fake_a3c), ('a3b_rate', RATE, fake_rate)):
        for c in cases:
            shutil.copytree(gen / t / c, root / t / c)
            runs = [root / t / c] if t == 'a3b_rate' else [root / t / c / k for k in ('n1', 'n2', 'n4')]
            for run in runs:
                fake(run, bad)
    return root


def main():
    work = Path(sys.argv[1]).resolve()
    if work.exists() and any(work.iterdir()):
        sys.exit('%s is not empty' % work)
    gen = work / 'gen'
    subprocess.run([sys.executable, str(HERE / 'gen_a3b.py'), '--out', str(gen)], check=True,
                   stdout=subprocess.DEVNULL)
    ok = build(work, gen, 'ok', False)
    bad = build(work, gen, 'bad', True)
    p_ok = subprocess.run([sys.executable, str(HERE / 'analyze_a3b.py'), '--runs', str(ok)])
    p_bad = subprocess.run([sys.executable, str(HERE / 'analyze_a3b.py'), '--runs', str(bad)])
    s_ok = json.load(open(ok / 'summary.json'))
    s_bad = json.load(open(bad / 'summary.json'))
    fails = []
    if p_ok.returncode != 0:
        fails.append('ok: exit %d' % p_ok.returncode)
    if p_bad.returncode != 1:
        fails.append('bad: exit %d' % p_bad.returncode)
    for t, cases in (('a3b_short', SHORT), ('a3c', A3C), ('a3b_rate', RATE)):
        if len(s_ok[t]) != len(cases) or len(s_bad[t]) != len(cases):
            fails.append('%s: %d and %d results for %d cases' % (t, len(s_ok[t]), len(s_bad[t]), len(cases)))
        if not all(r['pass_'] for r in s_ok[t]):
            fails.append('ok: a FAIL in %s' % t)
        if any(r['pass_'] for r in s_bad[t]):
            fails.append('bad: a PASS in %s' % t)
    for t in ('a3b_short', 'a3c'):
        for r in s_ok[t]:
            if not all(abs(x/y - 1) < 1e-9 for x, y in zip(r['ratio'], r['ratio_pred'])):
                fails.append('ok: %s ratio %s, prediction %s' % (t, r['ratio'], r['ratio_pred']))
        for r in s_bad[t]:
            notes = ' '.join(sum((x['notes'] for x in r['runs']), []))
            miss = [w for w in ('helical', 'state - prediction') if w not in notes]
            if miss:
                fails.append('bad: %s %s lacks %s' % (t, r['case'], miss))
    for r in s_ok['a3b_rate']:
        if not abs(r['rel'] - (r['gamma_fit_pred']/r['gamma_pred'] - 1)) < 1e-6:
            fails.append('ok: %s rel %.3g, linear prediction %.3g' % (r['case'], r['rel'],
                                                                     r['gamma_fit_pred']/r['gamma_pred'] - 1))
    for r in s_bad['a3b_rate']:
        if not (abs(r['rel'] - SHIFT) < 1e-3 and 'gamma_meas/gamma_pred' in ' '.join(r['notes'])):
            fails.append('bad: %s rel %.4g, notes %s' % (r['case'], r['rel'], r['notes']))
    print('test_analyze_a3b: %s' % ('OK' if not fails else 'FAILED: ' + '; '.join(fails)))
    sys.exit(1 if fails else 0)


if __name__ == '__main__':
    main()
