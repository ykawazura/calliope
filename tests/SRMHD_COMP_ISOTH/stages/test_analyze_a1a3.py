#!/usr/bin/env python3
"""Dry run of analyze_a1a3.py on fabricated output (no Calliope run): the checks must pass on output that
follows the predictions and fail on output that is broken on purpose.

    python3 test_analyze_a1a3.py WORK     (WORK: an empty or absent directory)

Runs gen_a1a3.py into WORK/gen (needs mpmath), copies a few cases to WORK/ok and WORK/bad and writes their
output files:
  A1  restart/ = ic/, conservation.dat from the per-point formulas, budget.dat with zero rates;
  A2  restart/ = the linear mode advanced by the RK3 factor R(-i lambda dt)^n (sign convention of the code:
      f_k = FFT(f)/N, e^{-ikx} forward);
  A3  restart/, conservation.dat and budget.dat = prediction.json (the reduced ODE of gen_a1a3.py).
The broken copies shift ln D by 1e-10 (A1), use R(+i lambda dt)^n (A2: the mode runs the wrong way), and, in
A3, drop the heat bath (q = 0 in the reduced ODE, for the hot case) or add 1e-8 s_B cos 2x to By (cold case).
"""
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_a1a3 as A    # noqa: E402
import gen_a1a3 as GA       # noqa: E402
import gen_ic as G          # noqa: E402

A1 = ('rest_hot_1d', 'flow_hot_3d', 'flow_B0_1d')
A2 = ('static_hot_s10_a60_Fp', 'obl_cold_m2', 'par_hot_alfvenm', 'static_cold_s10_a30_Sp')
A3 = ('cp_hot_s100_eta2', 'cp_cold_s1_eta0.5')
A3_NOBATH = 'cp_hot_s100_eta2'      # the broken copy of this case drops q; the other gets By at k = +-2


def common(run, cj, tt):
    n, dt = cj['nstep'], cj['dt']
    (run / 'exit_status').write_text('exit 0\n')
    with open(run / 'restart' / 'time.dat', 'w') as f:
        f.write('   tt                            tst\n%30.21E%30.21E\n' % (tt, 0.0))
    rows = np.zeros((n, 7))
    rows[:, 0] = dt*np.arange(n)
    rows[:, 1] = dt
    rows[:, 2] = 0.06
    rows[:, 3:6] = (1.5, 0.7, 4)
    rows[:, 6] = 3.5
    np.savetxt(run / 'cfl.dat', rows, header='fake', fmt='%26.17e')


def write_cons(run, cj, row):
    n, dt = cj['nstep'], cj['dt']
    cons = np.tile(row, (n + 1, 1))
    cons[:, 3] = 0.0                        # (M - M0)/M0
    cons[:, 0] = dt*np.arange(n + 1)
    cons[:, 1] = dt
    np.savetxt(run / 'conservation.dat', cons, header='fake', fmt='%26.17e')


def fake_a1(run, bad):
    cj = json.load(open(run / 'case.json'))
    g = A.grid_of(cj)
    lk, sk, bk, _ = G.read_restart(run / 'ic', g)
    if bad:
        lk = lk.copy()
        lk[0, 0, 0] += 1e-10
    G.write_restart(run / 'restart', g, lk, sk, bk)
    common(run, cj, cj['nstep']*cj['dt'])
    col, q = A.monitor_uniform(cj['theta'], cj['rho0'], cj['v0'], cj['B0'], g.Lx*g.Ly*g.Lz)
    row = np.zeros(27)
    for c, v in col.items():
        row[c - 1] = v
    row[23:25] = (4, 3.5)
    write_cons(run, cj, row)
    bud = np.zeros((cj['nstep'], 20))
    bud[:, 0] = cj['dt']*np.arange(cj['nstep'])
    bud[:, 1] = cj['dt']
    bud[:, 18:20] = col[8]
    np.savetxt(run / 'budget.dat', bud, header='fake', fmt='%26.17e')


def fake_a2(run, bad):
    cj = json.load(open(run / 'case.json'))
    g = A.grid_of(cj)
    n, dt = cj['nstep'], cj['dt']
    amp = A.rk3_factor((1j if bad else -1j)*cj['lam']*dt)**n
    r, eps = np.array(cj['r']), cj['eps']
    rho, v, B = cj['rho0'], cj['v0'], cj['B0']
    cx = np.real(amp*np.exp(1j*g.X))
    lk, sk, bk = G.state_from_prim(g, cj['theta'], rho + eps*r[0]*cx,
                                   tuple(v[i] + eps*r[1 + i]*cx for i in range(3)),
                                   (B[0] + 0*cx, B[1] + eps*r[4]*cx, B[2] + eps*r[5]*cx))
    G.write_restart(run / 'restart', g, lk, sk, bk)
    common(run, cj, n*dt)
    write_cons(run, cj, np.ones(27))


def fake_a3(run, bad):
    cj = json.load(open(run / 'case.json'))
    g = A.grid_of(cj)
    n, dt = cj['nstep'], cj['dt']
    V = g.Lx*g.Ly*g.Lz
    nobath = bad and run.parent.name == A3_NOBATH
    if nobath:
        lk, sk, bk, _ = G.read_restart(run / 'ic', g)
        pr = GA.helical_run(cj['theta'], GA.helical_state(lk, sk, bk), dt, n, bath=False)
    else:
        pr = json.load(open(run / 'prediction.json'))
    U = A.helical_fields(g, pr['state'])
    if bad and not nobath:
        # By += 1e-8 s_B cos 2x: B+ at k = +2 and -2, outside the helical class
        s = A.scale_vec(cj['scales'])
        U[5, 2, 0, 0] += 0.5e-8*s[5]
        U[5, -2, 0, 0] += 0.5e-8*s[5]
    G.write_restart(run / 'restart', g, U[0], tuple(U[1:4]), tuple(U[4:7]))
    common(run, cj, n*dt)
    row = np.ones(27)
    row[5:7] = 0.0
    cons = np.tile(row, (n + 1, 1))
    cons[:, 0] = dt*np.arange(n + 1)
    cons[:, 1] = dt
    cons[:, 3] = 0.0
    cons[:, 4] = np.array(pr['Sx'])*V
    cons[:, 7] = np.array(pr['En'])*V
    np.savetxt(run / 'conservation.dat', cons, header='fake', fmt='%26.17e')
    bud = np.zeros((n, 20))
    bud[:, 0] = dt*np.arange(n)
    bud[:, 1] = dt
    bud[:, 8] = np.array(pr['qW'])*V
    bud[:, 15] = np.array(pr['qWvx'])*V
    bud[:, 18] = cons[:-1, 7]
    bud[:, 19] = cons[1:, 7]
    np.savetxt(run / 'budget.dat', bud, header='fake', fmt='%26.17e')


def build(work, gen, name, bad):
    root = work / name
    for t, cases, fake in (('a1', A1, fake_a1), ('a2', A2, fake_a2), ('a3', A3, fake_a3)):
        for c in cases:
            shutil.copytree(gen / t / c, root / t / c)
            runs = [root / t / c] if t == 'a1' else [root / t / c / k for k in ('n1', 'n2', 'n4')]
            for run in runs:
                fake(run, bad)
    return root


def main():
    work = Path(sys.argv[1]).resolve()
    if work.exists() and any(work.iterdir()):
        sys.exit('%s is not empty' % work)
    gen = work / 'gen'
    subprocess.run([sys.executable, str(HERE / 'gen_a1a3.py'), '--out', str(gen)], check=True,
                   stdout=subprocess.DEVNULL)
    ok = build(work, gen, 'ok', False)
    bad = build(work, gen, 'bad', True)
    p_ok = subprocess.run([sys.executable, str(HERE / 'analyze_a1a3.py'), '--runs', str(ok)])
    p_bad = subprocess.run([sys.executable, str(HERE / 'analyze_a1a3.py'), '--runs', str(bad)])
    s_ok = json.load(open(ok / 'summary.json'))
    s_bad = json.load(open(bad / 'summary.json'))
    fails = []
    if p_ok.returncode != 0:
        fails.append('ok: exit %d' % p_ok.returncode)
    if p_bad.returncode != 1:
        fails.append('bad: exit %d' % p_bad.returncode)
    for t in ('a1', 'a2', 'a3'):
        if not all(r['pass_'] for r in s_ok[t]):
            fails.append('ok: a FAIL in %s' % t)
        if any(r['pass_'] for r in s_bad[t]):
            fails.append('bad: a PASS in %s' % t)
    # A3: the fabricated output is the prediction, and each broken copy fails for its own reason
    for r in s_ok['a3']:
        if not all(abs(x/y - 1) < 1e-9 for x, y in zip(r['ratio'], r['ratio_pred'])):
            fails.append('ok: A3 ratio %s, prediction %s' % (r['ratio'], r['ratio_pred']))
    for r in s_bad['a3']:
        notes = ' '.join(sum((x['notes'] for x in r['runs']), []))
        want = ('int qW - prediction', 'state - prediction', 'En - prediction') if r['case'] == A3_NOBATH \
            else ('helical', 'state - prediction')
        miss = [w for w in want if w not in notes]
        if miss:
            fails.append('bad: %s lacks %s' % (r['case'], miss))
    print('test_analyze_a1a3: %s' % ('OK' if not fails else 'FAILED: ' + '; '.join(fails)))
    sys.exit(1 if fails else 0)


if __name__ == '__main__':
    main()
