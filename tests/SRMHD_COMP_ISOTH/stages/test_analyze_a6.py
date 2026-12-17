#!/usr/bin/env python3
"""Check analyze_a6.py on fabricated runs (no Calliope run).

    python3 test_analyze_a6.py WORK        (WORK: an empty or absent directory)

The runs are hot_A0.3_N32 of gen_a6.py (Theta = 1, the initial condition of gen_a6.setup) shortened to NSTEP = 16
steps of dt = T_A/(13 N f), with records every R0 = 2 f steps (gen_a6.gates passes for them). The tables
(budget.dat, conservation.dat) and the records are those of srmhd_rhs3d.Map.run; cfl.dat, restart/time.dat and
exit_status are written as the code and job-tsubame-cpu.sh write them, out3d as test_analyze_a4a5.write_out3d (a zero
record after each record, the final state twice), and reduced_a6.npz by reduce_a6.reduce_run. Runs (expected class,
pass):
  base, f2        the run at f = 1 and 2 (complete_resolved, pass)
  unres_res       base with col 10 of budget.dat raised so that |int res_N dt| = 2e-3 E_dB0 (complete_unresolved,
                  pass)
  unres_layer     base with the final record lifted (test_analyze_a4a5.lift_layer: layer ratio about 5e-2)
                  (complete_unresolved, pass)
  badclose        base with col 7 of one row of budget.dat changed by 1e-8 (E_0 - M_0)/dt (fail)
  nfail           base with nfail = 1 at one record of reduced_a6.npz (fail)
  norecord        base without the record at step 4 (fail)
  shock           base with the last record replaced by a sawtooth along x (rho = exp L, L = 0.2 sum_{m<=10}
                  sin(m x)/m, v_x = -0.1 sum sin(m x)/m (converging at x = 0), v_y = 0.1 sin x, the field of the
                  run): a shock candidate at that record only, (i), (ii), (iii) with 16 of 16 cells converging;
                  the sawtooth fills the layer k_c, so the run is unresolved (layer ratio > LAYER at that record
                  only) (complete_unresolved, pass)
  shock_sol       shock with v_y + W_SOL sin(K_SOL x) (solenoidal, in the outer layers): (ii) and (iii) as in shock,
                  but chi_hi < chi_all (both from the amplitudes of v), so (i) fails and no record is a candidate
                  (complete_unresolved, pass)
  stop_rec        recovery failure at step 9: tables to step 8, records to step 8, 3 points in two files,
                  "ABORT: recovery failed at 3 points" (stopped, pass; cause, points, step, stage, t, W = sqrt(1 + y))
  stop_rec_bad    the same with "4 points" (stopped, fail)
  stop_clo        closure failure (stopped, pass)
  stop_nan        "invalid state" lines and the ABORT of a non-finite value (stopped, pass; fields)
  stop_nan_bare   that ABORT without "invalid state" lines (stopped, fail)
  dtstop          exit_status dt_stop (stopped, pass)
  incomplete      exit_status incomplete, chunk_1 and the run directory (run_failure, fail; the tables of both read)
  exit1           exit 1 without an ABORT line (run_failure, fail)
  nostatus        calliope.out.std without exit_status (run_failure, fail)
  notrun          only case.json (not_run, fail)
  reg22           base with reg_on in case.json and budget.dat of 22 columns (v2, stage 1c): col 21 = REG_FRAC of
                  col 10 in rows 3-5, col 22 = 0 (complete_resolved, pass; I_reg, I_resN_noreg, I_Mreg at the end)
  reg20           base with reg_on in case.json and budget.dat of 20 columns (not judged, fail; note of sr_checks)
Checked besides: the time series at t = 0 against case.json (dB = A, sigma_b, beta, e = 1, E_fluc) and at the end
against Map.prim of the final state (v_rms, u_rms, M_s); c_f of M_f against v_A^2 = sigma/(1 + sigma); the monitors
of the records against conservation.dat (1e-12); |lambda| <= bound (1 + 1e-12) and < 1 at every record of base;
char_along along x against srmhd_ref.char_speeds in the native order, its invariance under a rotation of (e2, e3)
and under a rotation of the state with n; converging on states with known signs; layer_ratio; the convergence
pairs on synthetic series and on base and f2 (max |de| against e from conservation.dat); the exit code with
--batch (0 for the passing runs, 1 with a failing run and a missing one).
Exit code 0 only if every check passes. Needs srmhd_ref.py (mpmath), so it runs on the local machine.
"""
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'ref'))
import analyze_a6 as A6          # noqa: E402
import gen_a6 as G6              # noqa: E402
import gen_ic as G               # noqa: E402
import reduce_a6 as RA           # noqa: E402
import srmhd_ref as R            # noqa: E402
import test_analyze_a4a5 as TA   # noqa: E402

TH, A, N = 1.0, 0.3, 32
NSTEP, R0 = 16, 2
STOP = 9            # step of the stops: the tables and records end at step STOP - 1
W_SOL, K_SOL = 0.05, 8   # solenoidal v_y of the run shock_sol (K_SOL in [k_c//2, k_c] = [5, 10])
REG_FRAC = 0.25     # reg22: eps_reg over res_N in rows 3-5
TOL = 1e-12
FAILS = []


def check(name, ok, detail=''):
    print('  %-62s %s  %s' % (name, 'PASS' if ok else 'FAIL', detail), flush=True)
    if not ok:
        FAILS.append(name)


# ---------------------------------------------------------------- fabricated runs

def make_case(f):
    g, m, u0, info = G6.setup(N, TH, A, G6.base_field())
    dt, n = info['T_A']/(G6.DIV*N*f), NSTEP*f
    intvl = (R0 + G6.DELTA)*info['T_A']/(G6.DIV*N)
    keep = [R0*f*j for j in range(NSTEP//R0 + 1)]
    r, fails = G6.gates(g, m, u0, info, dt, n, intvl, keep)
    assert not fails, fails
    case = 'hot_A%g_N%d_f%d' % (A, N, f)
    info.update(case=case, state='hot', N=N, f=f, t_end=n*dt, write_intvl_3D=intvl, record_steps=keep,
                grid=[N, N, N], nproc=8, dt=dt, nstep=n)
    return g, m, u0, json.loads(json.dumps(info))


def write_run(run, cj, out, upto=None, status='exit 0', states=None):
    """The files of a run that ends after step upto (default nstep) from the output of Map.run."""
    run.mkdir(parents=True)
    (run / 'case.json').write_text(json.dumps(cj, indent=1))
    n = cj['nstep'] if upto is None else upto
    cons, bud = out['cons'][:n + 1], out['budget'][:n]
    dt = cj['dt']
    if status is not None:
        (run / 'exit_status').write_text(status + '\n')
    TA.write_tt(run / 'restart', cons[-1, 0])
    TA.savetab(run / 'conservation.dat', cons)
    TA.savetab(run / 'budget.dat', bud)
    TA.savetab(run / 'cfl.dat', TA.sr_cfl(cons[:-1, 0], dt))
    steps = [s for s in cj['record_steps'] if s <= n]
    st = states or {}
    recs = [st.get(s, out['kept'][s]) for s in steps]
    t = [cons[s, 0] for s in steps]
    if upto is None:                       # the final state again
        recs.append(recs[-1])
        t.append(t[-1])
    TA.write_out3d(run / 'out3d', t, recs)
    (run / 'calliope.out.std').write_text(' fake run\nwall 1 s\n')


def copy_run(work, src, name, cj_extra=None):
    dst = work / name
    shutil.copytree(src, dst)
    cj = json.load(open(dst / 'case.json'))
    cj.update(case=name, state=name, **(cj_extra or {}))
    (dst / 'case.json').write_text(json.dumps(cj, indent=1))
    return dst, cj


def sawtooth(g, u, w=0.0):
    """The state of the run shock (w = 0) or shock_sol (w = W_SOL): the sawtooth along x with the field of u."""
    B = np.array([g.ifft(u[n]) for n in (4, 5, 6)])
    m = np.arange(1, 11)[:, None, None, None]
    sx = (np.sin(m*g.X[None])/m).sum(0)
    rho = np.exp(0.2*sx)
    v = np.array([-0.1*sx, 0.1*np.sin(g.X) + w*np.sin(K_SOL*g.X), 0*sx])
    D, S = G.cons_from_prim(TH, rho, v, B)
    return np.array([g.fft(np.log(D))] + [g.fft(c) for c in S] + [u[4], u[5], u[6]])


def stop_files(run, cj, out, kind):
    """Output of a stop at step STOP: calliope.out.std, failure files, exit_status."""
    t = out['cons'][STOP - 1, 0]
    lines = [' fake run']
    if kind in ('rec', 'rec_bad'):
        rows = {0: [(1, 2, 3, 1e-3), (4, 5, 6, 2e-3)], 5: [(7, 8, 9, 4e-3)]}
        for p, rr in rows.items():
            with open(run / ('recovery_fail_p%06d.dat' % p), 'w') as f:
                f.write('# step t ix iy iz x y z status nit res D Sx Sy Sz Bx By Bz y(=W^2-1 at the end)\n')
                for ix, iy, iz, y in rr:
                    ln = ('%10d%24.16E%7d%7d%7d%24.16E%24.16E%24.16E %16s%6d' % (STOP, t, ix, iy, iz, 0.1, 0.2, 0.3,
                                                                              'no_convergence', 100)
                          + '%24.16E'*9 % (1e-9, 1.0, 0.1, 0.2, 0.3, 1.0, 2.0, 3.0, y))
                    f.write(ln + '\n')
                    lines.append('[proc %6d] recovery failure (stage  2): %s' % (p, ln))
                f.write('# %10d failures on this rank (at most 100 listed)\n' % len(rr))
        npts = 3 if kind == 'rec' else 4
        lines.append('[proc %6d] ABORT: recovery failed at %12d points (step %10d, stage  2); see recovery_fail_p*.dat'
                     % (0, npts, STOP))
    elif kind == 'clo':
        with open(run / 'closure_fail_p000002.dat', 'w') as f:
            f.write('# step t ix iy iz x y z den(=1+Theta W^2 v.rho_S) q D rho W |v|\n')
            ln = '%10d%24.16E%7d%7d%7d' % (STOP, t, 3, 4, 5) + '%24.16E'*9 % (0.1, 0.2, 0.3, -1e-3, 0.5, 1.0, 1.1,
                                                                             1.2, 0.5)
            f.write(ln + '\n# %10d failures on this rank (at most 100 listed)\n' % 1)
        lines.append('[proc %6d] closure failure (stage  1) at (ix, iy, iz) = (%7d%7d%7d): den = %24.16E, q = %24.16E'
                     % (2, 3, 4, 5, -1e-3, 0.5))
        lines.append('[proc %6d] ABORT: closure of q failed at %12d points (step %10d, stage  1); see '
                     'closure_fail_p*.dat' % (2, 1, STOP))
    elif kind in ('nan', 'nan_bare'):
        if kind == 'nan':
            lines.append('[proc %6d] invalid state at t = %24.16E, step %10d, stage  3: sx(ix, iy, iz) = (%8d,%8d,%8d)'
                         ' = %24s' % (3, t, STOP, 1, 2, 3, 'NaN'))
            lines.append('[proc %6d] invalid state at t = %24.16E, step %10d, stage  3: bz(ix, iy, iz) = (%8d,%8d,%8d)'
                         ' = %24.16E' % (3, t, STOP, 4, 5, 6, float('inf')))
            lines.append('[proc %6d] %10d invalid values on this rank (at most 20 printed)' % (3, 2))
        lines.append('[proc %6d] ABORT: non-finite value or |ln D| > s_abort' % 3)
    (run / 'calliope.out.std').write_text('\n'.join(lines) + '\nwall 1 s\n')


# ---------------------------------------------------------------- unit checks

def unit_checks():
    lr = A6.layer_ratio
    check('layer_ratio 0/0 = 0, 1/0 = inf, 1/4, floor EPS_LAYER sum',
          lr([0.0, 0.0, 0.0], 2) == 0.0 and lr([1.0, 0.0, 1.0], 2) == float('inf') and lr([1.0, 4.0, 1.0], 2) == 0.25
          and lr([1.0, 2e-25, 1e-25], 2) == 0.0 and lr([1.0, 1e-26, 5e-24], 2) == float('inf')
          and lr([1.0, 2e-23, 1e-23], 2) == 0.5)
    rng = np.random.default_rng(1)
    k = 12
    prim = np.column_stack([np.exp(0.3*rng.standard_normal(k)), 0.4*rng.uniform(-1, 1, (k, 3)) / math.sqrt(3),
                            3*rng.standard_normal((k, 3))])
    nx = np.tile([1.0, 0.0, 0.0], (k, 1))
    lam = A6.char_along(TH, prim, nx)
    ref = R.char_speeds(TH, np.array([prim[:, 0], prim[:, 1], prim[:, 2], prim[:, 3], prim[:, 5], prim[:, 6]]),
                        prim[:, 4])
    ref = np.take_along_axis(ref, np.argsort(ref.real, axis=1), axis=1)
    check('char_along x = char_speeds (rho, vx, vy, vz, By, Bz; Bx)', np.abs(lam - ref).max() <= TOL,
          '%.1e' % np.abs(lam - ref).max())
    n = rng.standard_normal((k, 3))
    n /= np.linalg.norm(n, axis=1)[:, None]
    e2, e3 = A6.frame(n)
    orth = max(np.abs((n*e2).sum(1)).max(), np.abs((n*e3).sum(1)).max(), np.abs((e2*e3).sum(1)).max(),
               np.abs(np.linalg.norm(e2, axis=1) - 1).max(), np.abs(np.linalg.norm(e3, axis=1) - 1).max())
    check('frame orthonormal', orth <= TOL, '%.1e' % orth)
    l1 = A6.char_along(TH, prim, n)
    th = 0.7
    f2, f3 = math.cos(th)*e2 + math.sin(th)*e3, -math.sin(th)*e2 + math.cos(th)*e3
    v, B = prim[:, 1:4], prim[:, 4:7]
    P = np.array([prim[:, 0], (v*n).sum(1), (v*f2).sum(1), (v*f3).sum(1), (B*f2).sum(1), (B*f3).sum(1)])
    l2 = R.char_speeds(TH, P, (B*n).sum(1))
    l2 = np.take_along_axis(l2, np.argsort(l2.real, axis=1), axis=1)
    check('char_along invariant under a rotation of (e2, e3)', np.abs(l1 - l2).max() <= TOL,
          '%.1e' % np.abs(l1 - l2).max())
    q, _ = np.linalg.qr(rng.standard_normal((3, 3)))
    pq = np.column_stack([prim[:, 0], v @ q.T, B @ q.T])
    l3 = A6.char_along(TH, pq, n @ q.T)
    check('char_along covariant under a rotation of the state and n', np.abs(l1 - l3).max() <= TOL,
          '%.1e' % np.abs(l1 - l3).max())
    # converging: 4 cells with v_n = +0.1 at - and -0.1 at + (converge), 3 reversed, 2 without n
    base = np.array([1.0, 0, 0, 0, 0.5, 1.0, 0.3])
    sm, sp, nn = [], [], []
    for s, c in ((1, 4), (-1, 3), (1, 2)):
        for _ in range(c):
            a, b = base.copy(), base.copy()
            a[1], b[1] = 0.1*s, -0.1*s
            sm.append(a)
            sp.append(b)
    nn = [[1.0, 0, 0]]*7 + [[0.0, 0, 0]]*2
    res = A6.converging(TH, np.array(sm), np.array(sp), np.array(nn))
    check('converging: 7 valid, 4 fast, 4 slow, 4 either', res == (7, 4, 4, 4), str(res))
    # convergence pairs on synthetic series
    t1 = np.arange(5)*0.1
    t2 = np.arange(9)*0.05
    ser = dict(a=dict(t=t1, e=1 - t1), b=dict(t=t2, e=1 - t2 + 1e-3*np.sin(40*t2)), c=dict(t=t2, e=1 - t2),
               d=dict(t=t1))
    res = [dict(case='a', state='s', A=1, N=32, f=1, cls='complete_resolved', I_errt_end=1e-6),
           dict(case='b', state='s', A=1, N=64, f=1, cls='stopped', I_errt_end=2e-6),
           dict(case='c', state='s', A=1, N=32, f=2, cls='complete_resolved', I_errt_end=3e-6),
           dict(case='d', state='t', A=1, N=32, f=1, cls='run_failure')]
    conv = A6.convergence(res, ser)
    want = np.abs(1e-3*np.sin(40*t2[::2])).max()
    ok = (len(conv) == 2 and {(c['a'], c['b'], c['kind']) for c in conv} == {('a', 'b', 'N'), ('a', 'c', 'dt')}
          and all(c['t_mismatch'] <= 1e-15 for c in conv))
    cb = [c for c in conv if c['b'] == 'b']
    ok = ok and abs(cb[0]['max_de'] - want) <= TOL and cb[0]['complete'] == [True, False]
    check('convergence pairs (N, 2N) and (f = 1, 2), max |de|', ok, str([(c['a'], c['b'], c['max_de']) for c in conv]))


# ---------------------------------------------------------------- main

def main():
    work = Path(sys.argv[1]).resolve()
    if work.exists() and any(work.iterdir()):
        sys.exit('%s exists and is not empty' % work)
    work.mkdir(parents=True, exist_ok=True)
    unit_checks()

    g, m, u0, cj1 = make_case(1)
    _, m2, _, cj2 = make_case(2)
    out1 = m.run(u0, cj1['dt'], cj1['nstep'], keep=cj1['record_steps'])
    out2 = m2.run(u0, cj2['dt'], cj2['nstep'], keep=cj2['record_steps'])
    base = work / cj1['case']
    write_run(base, cj1, out1)
    write_run(work / cj2['case'], cj2, out2)
    RA.reduce_run(base)
    RA.reduce_run(work / cj2['case'])
    E_dB0, dt, n = cj1['E_dB0'], cj1['dt'], cj1['nstep']

    d, _ = copy_run(work, base, 'unres_res')
    b = out1['budget'].copy()
    b[:, 9] += 2e-3*E_dB0/(n*dt)
    TA.savetab(d / 'budget.dat', b)

    sc, kc = cj1['scales'], cj1['k_c']
    lift = TA.lift_layer(g, out1['kept'][n], sc, kc)
    d = work / 'unres_layer'
    write_run(d, dict(cj1, case='unres_layer', state='unres_layer'), out1, states={n: lift})
    RA.reduce_run(d)

    d, _ = copy_run(work, base, 'badclose')
    b = out1['budget'].copy()
    b[3, 6] += 1e-8*(cj1['E0'] - cj1['M0'])/dt
    TA.savetab(d / 'budget.dat', b)

    d, _ = copy_run(work, base, 'nfail')
    r = dict(np.load(d / 'reduced_a6.npz'))
    r['nfail'] = r['nfail'].copy()
    r['nfail'][3] = 1
    np.savez_compressed(d / 'reduced_a6.npz', **r)

    d = work / 'norecord'
    cjn = dict(cj1, case='norecord', state='norecord')
    write_run(d, cjn, out1)
    keep = [s for s in cj1['record_steps'] if s != 4]
    TA.write_out3d(d / 'out3d', [out1['cons'][s, 0] for s in keep] + [out1['cons'][n, 0]],
                   [out1['kept'][s] for s in keep] + [out1['kept'][n]])
    RA.reduce_run(d)

    d = work / 'shock'
    write_run(d, dict(cj1, case='shock', state='shock'), out1, states={n: sawtooth(g, out1['kept'][n])})
    RA.reduce_run(d)
    d = work / 'shock_sol'
    write_run(d, dict(cj1, case='shock_sol', state='shock_sol'), out1, states={n: sawtooth(g, out1['kept'][n], W_SOL)})
    RA.reduce_run(d)

    stops = dict(stop_rec=('rec', 'exit 1'), stop_rec_bad=('rec_bad', 'exit 1'), stop_clo=('clo', 'exit 1'),
                 stop_nan=('nan', 'exit 1'), stop_nan_bare=('nan_bare', 'exit 1'), dtstop=(None, 'dt_stop'))
    for name, (kind, st) in stops.items():
        d = work / name
        write_run(d, dict(cj1, case=name, state=name), out1, upto=STOP - 1, status=st)
        if kind:
            stop_files(d, cj1, out1, kind)
        RA.reduce_run(d)

    d = work / 'incomplete'
    write_run(d, dict(cj1, case='incomplete', state='incomplete'), out1, upto=STOP - 1, status='incomplete')
    c1 = d / 'chunk_1'
    c1.mkdir()
    TA.savetab(c1 / 'conservation.dat', out1['cons'][:5])
    TA.savetab(c1 / 'budget.dat', out1['budget'][:4])
    TA.savetab(c1 / 'cfl.dat', TA.sr_cfl(out1['cons'][:4, 0], dt))
    (c1 / 'exit_status').write_text('incomplete\n')
    TA.savetab(d / 'conservation.dat', out1['cons'][4:STOP])
    TA.savetab(d / 'budget.dat', out1['budget'][4:STOP - 1])
    d = work / 'exit1'
    write_run(d, dict(cj1, case='exit1', state='exit1'), out1, upto=STOP - 1, status='exit 1')
    (d / 'calliope.out.std').write_text(' fake run\nforrtl: severe (174): SIGSEGV, segmentation fault occurred\n')
    d = work / 'nostatus'
    write_run(d, dict(cj1, case='nostatus', state='nostatus'), out1, upto=STOP - 1, status=None)
    d = work / 'notrun'
    d.mkdir()
    (d / 'case.json').write_text(json.dumps(dict(cj1, case='notrun', state='notrun')))
    breg = np.hstack([out1['budget'], np.zeros((n, 2))])
    breg[3:6, 20] = REG_FRAC*breg[3:6, 9]
    d, _ = copy_run(work, base, 'reg22', dict(reg=dict(reg_on=True)))
    TA.savetab(d / 'budget.dat', breg)
    d, _ = copy_run(work, base, 'reg20', dict(reg=dict(reg_on=True)))

    passing = [cj1['case'], cj2['case'], 'unres_res', 'unres_layer', 'shock', 'shock_sol', 'stop_rec', 'stop_clo',
               'stop_nan', 'dtstop', 'reg22']
    (work / 'cases_1.txt').write_text('\n'.join('tests/SRMHD_COMP_ISOTH/runs/x/' + c for c in passing) + '\n')
    (work / 'cases_2.txt').write_text('\n'.join('x/' + c for c in (cj1['case'], 'exit1', 'gone')) + '\n')

    py = sys.executable
    p = subprocess.run([py, str(HERE / 'analyze_a6.py'), '--runs', str(work)], capture_output=True, text=True)
    print(p.stdout + p.stderr, flush=True)
    check('exit code 1 over all runs', p.returncode == 1, str(p.returncode))
    S = json.load(open(work / 'summary.json'))
    C = {c['case']: c for c in S['cases']}
    ser = np.load(work / 'series_a6.npz')

    want = {cj1['case']: ('complete_resolved', True), cj2['case']: ('complete_resolved', True),
            'unres_res': ('complete_unresolved', True), 'unres_layer': ('complete_unresolved', True),
            'badclose': ('complete_resolved', False), 'nfail': ('complete_resolved', False),
            'norecord': (None, False), 'shock': ('complete_unresolved', True),
            'shock_sol': ('complete_unresolved', True),
            'stop_rec': ('stopped', True), 'stop_rec_bad': ('stopped', False), 'stop_clo': ('stopped', True),
            'stop_nan': ('stopped', True), 'stop_nan_bare': ('stopped', False), 'dtstop': ('stopped', True),
            'incomplete': ('run_failure', False), 'exit1': ('run_failure', False),
            'nostatus': ('run_failure', False), 'notrun': ('not_run', False),
            'reg22': ('complete_resolved', True), 'reg20': (None, False)}
    check('all runs judged', set(C) == set(want), str(sorted(set(C) ^ set(want))))
    for c, (cls, ok) in want.items():
        x = C.get(c, {})
        check('%-14s %s, %s' % (c, cls, 'pass' if ok else 'fail'), x.get('cls') == cls and x.get('pass_') == ok,
              '%s %s %s' % (x.get('cls'), x.get('pass_'), '; '.join(x.get('notes', []))))
    check('classes counted', S['classes'] == {'complete_resolved': 5, 'complete_unresolved': 4, 'stopped': 6,
                                              'run_failure': 3, 'not_run': 1}, str(S['classes']))

    # time series against case.json and against the final state
    b0 = C[cj1['case']]
    k = cj1['case'] + '/'
    t0 = dict(dB=(ser[k + 'dB'][0], A), sigma_b=(ser[k + 'sigma_b'][0], cj1['sigma_b0']),
              beta=(ser[k + 'beta'][0], cj1['beta_b0']), e=(ser[k + 'e'][0], 1.0))
    err = max(abs(a/b - 1) for a, b in t0.values())
    check('series at t = 0: dB = A, sigma_b, beta, e', err <= TOL, '%.1e' % err)
    check('E_fluc at t = 0 against case.json', b0['E_fluc_vs_case'] <= TOL, '%.1e' % b0['E_fluc_vs_case'])
    pf = m.prim(out1['u'])
    v2 = (pf['v']**2).sum(0)
    vr, ur = math.sqrt(v2.mean()), math.sqrt((pf['W']**2*v2).mean())
    err = max(abs(ser[k + 'v_rms'][-1]/vr - 1), abs(ser[k + 'u_rms'][-1]/ur - 1),
              abs(ser[k + 'M_s'][-1]/(vr/cj1['a']) - 1))
    check('v_rms, u_rms, M_s at the end against Map.prim', err <= TOL, '%.1e' % err)
    sig = ser[k + 'sigma_b']
    va2 = sig/(1 + sig)
    cf = np.sqrt(va2 + cj1['a']**2*(1 - va2))
    err = float(np.abs(ser[k + 'M_f']*cf/ser[k + 'v_rms'] - 1)[1:].max())
    check('M_f: c_f^2 = v_A^2 + a^2 (1 - v_A^2), v_A^2 = sigma/(1+sigma)', err <= TOL, '%.1e' % err)
    check('series rows: nstep + 1 and nstep', len(ser[k + 't']) == n + 1 and len(ser[k + 't_b']) == n)
    ie = (out1['budget'][:, 11]*dt).sum()/E_dB0
    check('I_errt at the end', abs(b0['I_errt_end'] - ie) <= TOL*abs(ie), '%.3e' % b0['I_errt_end'])

    # records of base
    rb = b0['records']
    check('base: 9 records at the steps of record_steps', [x['step'] for x in rb] == cj1['record_steps'],
          str([x['step'] for x in rb]))
    check('base: monitors of the records against conservation.dat', b0['mon_vs_cons'] <= TOL,
          '%.1e' % b0['mon_vs_cons'])
    check('base: |lambda| <= bound (1 + 1e-12) and < 1', b0['lam_over_bound'] <= 1 + TOL and b0['lam_max'] < 1,
          '%.6f %.6f' % (b0['lam_over_bound'], b0['lam_max']))
    check('base: lam_imag = 0', b0['lam_imag'] <= TOL, '%.1e' % b0['lam_imag'])
    check('base: t = 0 layer 0 (0/0), no candidate', rb[0]['layer'] == 0.0 and not rb[0]['candidate'],
          '%s %s' % (rb[0]['layer'], rb[0]['candidate']))
    x0 = rb[0]
    check('base: t = 0 (v = 0): chi NaN, no (i)-(iii), no cell with n',
          math.isnan(x0['chi_hi']) and math.isnan(x0['chi_all']) and not (x0['i'] or x0['ii'] or x0['iii'])
          and x0['n_valid'] == 0, '%s %s %s %d' % (x0['i'], x0['ii'], x0['iii'], x0['n_valid']))
    check('base: layer ratio <= 1e-2 at every record', b0['layer_max'] <= A6.LAYER, '%.3g' % b0['layer_max'])
    check('base: no shock candidate', b0['shock_candidates_TA'] == [], str(b0['shock_candidates_TA']))
    x6 = rb[3]
    check('base: step 6: (i), (iii), r_Bperp < r_lnrho < STEEP, no cand.',
          x6['step'] == 6 and x6['i'] and x6['iii'] and x6['r_lnrho'] > x6['r_Bperp'] and x6['r_lnrho'] < A6.STEEP
          and not x6['ii'] and not x6['candidate'],
          'step %d r_lnrho %.3g r_Bperp %.3g' % (x6['step'], x6['r_lnrho'], x6['r_Bperp']))
    lu = C['unres_layer']['records'][-1]['layer']
    check('unres_layer: layer ratio > LAYER at the last record only',
          lu > A6.LAYER and all(x['layer'] <= A6.LAYER for x in C['unres_layer']['records'][:-1]), '%.6g' % lu)
    check('nfail: note', any('reduce_a6 failed' in s for s in C['nfail']['notes']), str(C['nfail']['notes']))
    check('norecord: note', any('0 records at step 4' in s for s in C['norecord']['notes']), str(C['norecord']['notes']))
    check('badclose: note', any('does not close' in s for s in C['badclose']['notes']), str(C['badclose']['notes']))

    # v2: budget.dat of 22 columns with reg_on
    x = C['reg22']
    want_r = dict(I_reg_end=(breg[:, 20]*dt).sum()/E_dB0, I_resN_noreg_end=((breg[:, 9] - breg[:, 20])*dt).sum()/E_dB0,
                  I_resN_end=(breg[:, 9]*dt).sum()/E_dB0, I_errt_end=(breg[:, 11]*dt).sum()/E_dB0)
    err = max(abs(x.get(k, math.nan) - v) for k, v in want_r.items())
    check('reg22: I_reg, I_resN_noreg, I_resN, I_errt at the end', err <= TOL*abs(want_r['I_resN_end']) and
          want_r['I_reg_end'] != 0, '%.1e' % err)
    check('reg22: I_Mreg_end = 0, same E_close as base', x.get('I_Mreg_end') == 0.0
          and x.get('E_close') == b0.get('E_close'), '%s %s' % (x.get('I_Mreg_end'), x.get('E_close')))
    check('reg22: series I_reg; base has none', ('reg22/I_reg' in ser.files) and (k + 'I_reg') not in ser.files
          and 'I_reg_end' not in b0)
    check('reg20: note of 22 columns', any('22 columns' in s for s in C['reg20']['notes']), str(C['reg20']['notes']))

    # shock
    sr = C['shock']['records']
    last = sr[-1]
    check('shock: candidate at the last record only', [x['candidate'] for x in sr] == [False]*8 + [True],
          str([x['candidate'] for x in sr]))
    check('shock: (i), (ii), (iii), 16 of 16 cells converge', last['i'] and last['ii'] and last['iii']
          and last['n_valid'] == 16 and last['n_conv'] == 16 and last['n_fast'] == 16,
          'chi %.3f/%.3f r_lnrho %.3g r_Bperp %.3g n %d/%d/%d' % (last['chi_hi'], last['chi_all'], last['r_lnrho'],
                                                               last['r_Bperp'], last['n_valid'], last['n_fast'],
                                                               last['n_conv']))
    check('shock: layer ratio > LAYER at the last record only', last['layer'] > A6.LAYER
          and all(x['layer'] <= A6.LAYER for x in sr[:-1]), '%.6g' % last['layer'])
    check('shock: r_lnrho = (1/10)^2/(1/5)^2 = 0.25', abs(last['r_lnrho'] - 0.25) <= 1e-10, '%.12g' % last['r_lnrho'])
    check('shock: chi_hi = 1 (no solenoidal v beyond |k| = 1)', abs(last['chi_hi'] - 1) <= TOL, '%.15g' % last['chi_hi'])
    # shock_sol: E of the mode m of v_x (compressive) = (0.1/m)^2/2, of v_y (solenoidal) = 0.1^2/2 (m = 1), W_SOL^2/2
    kc = cj1['k_c']
    s_hi, s_all = sum(1/m**2 for m in range(kc//2, 11)), sum(1/m**2 for m in range(1, 11))
    want_hi = 0.01*s_hi/(0.01*s_hi + W_SOL**2)
    want_all = 0.01*s_all/(0.01*s_all + 0.01 + W_SOL**2)
    ss = C['shock_sol']['records']
    ls = ss[-1]
    check('shock_sol: chi_hi, chi_all from the amplitudes of v', abs(ls['chi_hi'] - want_hi) <= 1e-10
          and abs(ls['chi_all'] - want_all) <= 1e-10, '%.12g %.12g (%.12g %.12g)' % (ls['chi_hi'], ls['chi_all'],
                                                                                      want_hi, want_all))
    check('shock_sol: (ii), (iii), not (i), no candidate at any record',
          not ls['i'] and ls['ii'] and ls['iii'] and ls['n_conv'] >= A6.SHK_MIN
          and not any(x['candidate'] for x in ss) and C['shock_sol']['shock_candidates_TA'] == [],
          '(i) %s (ii) %s (iii) %s n %d/%d/%d' % (ls['i'], ls['ii'], ls['iii'], ls['n_valid'], ls['n_fast'],
                                                 ls['n_conv']))

    # stops
    s = C['stop_rec']['stop']
    W = [math.sqrt(1 + y) for y in (1e-3, 2e-3, 4e-3)]
    ok = (s['cause'] == 'recovery' and s['n_points'] == 3 and s['step'] == STOP and s['stage'] == 2
          and s['n_files'] == 2 and s['n_listed'] == 3 and s['t'] == out1['cons'][STOP - 1, 0]
          and abs(s['W_max'] - W[2]) <= TOL and s['nit_max'] == 100 and s['statuses'] == ['no_convergence']
          and sorted(tuple(x['cell']) for x in s['rows']) == [(1, 2, 3), (4, 5, 6), (7, 8, 9)])
    check('stop_rec: cause, points, step, stage, t, cells, W, nit, status', ok, str({k: s.get(k) for k in (
        'cause', 'n_points', 'step', 'stage', 't', 'W_max')}))
    check('stop_rec: recovery_failures 1, points 3', C['stop_rec']['recovery_failures'] == 1
          and C['stop_rec']['recovery_failed_points'] == 3)
    check('stop_rec: 5 records (steps 0-8), series to step 8',
          [x['step'] for x in C['stop_rec']['records']] == [0, 2, 4, 6, 8]
          and len(ser['stop_rec/t']) == STOP and C['stop_rec']['t_last'] == out1['cons'][STOP - 1, 0])
    s = C['stop_clo']['stop']
    check('stop_clo: cause, points, cell, den, q', s['cause'] == 'closure' and s['n_points'] == 1
          and s['rows'][0]['cell'] == [3, 4, 5] and s['rows'][0]['den'] == -1e-3 and s['rows'][0]['q'] == 0.5,
          str(s.get('rows')))
    s = C['stop_nan']['stop']
    check('stop_nan: invalid state, 2 values, fields bz sx, step, stage', s['cause'] == 'invalid_state'
          and s['n_points'] == 2 and s['fields'] == ['bz', 'sx'] and s['step'] == STOP and s['stage'] == 3
          and math.isnan(s['rows'][0]['value']), str(s))
    check('dtstop: cause cfl', C['dtstop']['stop']['cause'] == 'cfl')
    check('incomplete: tables of chunk_1 and the run directory', len(ser['incomplete/t']) == STOP
          and np.all(np.diff(ser['incomplete/t']) > 0), str(len(ser['incomplete/t'])))
    check('notrun: status missing', C['notrun']['status'] == 'missing')

    # convergence of base and f2
    cv = [c for c in S['convergence'] if c['a'] == cj1['case']]
    e1 = out1['cons'][:, 7] - out1['cons'][:, 2]*(1 + 3*TH) - out1['cons'][:, 11]
    e2 = out2['cons'][::2, 7] - out2['cons'][::2, 2]*(1 + 3*TH) - out2['cons'][::2, 11]
    want_de = float(np.abs(e1/e1[0] - e2/e2[0]).max())
    check('convergence base/f2: one pair, max |de| from conservation.dat', len(cv) == 1 and cv[0]['kind'] == 'dt'
          and abs(cv[0]['max_de'] - want_de) <= TOL*max(want_de, 1e-300) + 1e-16 and cv[0]['n_rows'] == n + 1,
          '%s %.3e' % (cv[0]['kind'] if cv else '-', cv[0]['max_de'] if cv else float('nan')))

    # exit code with --batch
    p1 = subprocess.run([py, str(HERE / 'analyze_a6.py'), '--runs', str(work), '--batch', '1', '--out',
                         str(work / 's1.json')], capture_output=True, text=True)
    p2 = subprocess.run([py, str(HERE / 'analyze_a6.py'), '--runs', str(work), '--batch', '2', '--out',
                         str(work / 's2.json')], capture_output=True, text=True)
    s2 = json.load(open(work / 's2.json'))
    check('--batch 1: exit 0 (the passing runs)', p1.returncode == 0, p1.stdout.strip().splitlines()[-1])
    check('--batch 2: exit 1, gone missing', p2.returncode == 1 and s2['missing'] == ['gone'] and s2['n_cases'] == 2,
          p2.stdout.strip().splitlines()[-1])

    print('%d failures' % len(FAILS) + (': ' + '; '.join(FAILS) if FAILS else ''))
    sys.exit(1 if FAILS else 0)


if __name__ == '__main__':
    main()
