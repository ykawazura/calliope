#!/usr/bin/env python3
"""Checks of analyze_reg (the judgement of stage 0) on fabricated runs of the code and outputs of srmhd_reg.

1. e(t): analyze_reg.e_of equals the e of analyze_a6.series on a fabricated conservation.dat bit for bit.
2. 0-1 of a stopped run (cold_A1_N32; the code: 6 rows, W_max 1, 1, 1, 1, 20, 30, recovery at step 6, stage 3):
   a copy equal to the code passes and its stop agrees in step, stage and cause; |de| = 5e-7 at a row with
   W_max <= 10 passes, 2e-6 fails; |de| = 1 at the row with W_max = 30 passes and shows in max_de_all; a copy
   stopped after 3 rows (a missing row with W_max <= 10) fails; a time shift of 1e-3 dt fails (not comparable).
3. 01r: equal to 01 passes; one ulp in one row element, a different stats array, a different stop reason or no
   01r fails, and the field of repro that differs is the one changed.
4. A completed run (hot_A0.1_N32, exit 0) passes without 01r; a check_state stop of the code (cold_A2_N32, an
   "invalid state" line) and of the copy is read as invalid_state at the same step and stage.
5. judge_01 over the three runs: n_pass and pass_ follow the runs; main writes summary_01.json and returns 1
   when a run fails.
6. 0a on fabricated outputs of the 10 runs (T_A = 1, t_s(m) chosen per run): blow-up (two runs, one with m = 2,
   4, 8 for cold_A0.3 at 64^3), instability by t_s(16) >= 2 t_s(1) and by m = 16 reaching its last step, both,
   unclassified by |t_s(16) - t_s(8)| > 0.01 T_A and by |t_s(16) - t_s(8)| > |t_s(8) - t_s(4)|, incomplete by a
   missing output and by a run that ends early without a stop; main writes summary_0a.json and returns 1.
7. 0b1 on fabricated outputs of the 10 floorless candidates in the 8 groups (32^3; the code's div B at most
   8e-19 and 8e-18): Q1, Q2 (ratio = |de|/Q2_REF at the perturbed row; infinity for a stop and for a time shift of
   1e-3 dt), Q3 (div B max 9e-17 fails), the records (nu/Delta, dt nu K2, dM and dP against v1), the order and
   the top 2; a tie of the key at places 2 and 3 is flagged; a missing output gives no order.
8. 0b2 with the top 2 of summary_0b1.json: a floorless candidate meets Q1 in all 5 groups, so floored
   candidates with better values are not ordered; when no floorless candidate that meets Q3 meets Q1 in all 5
   (one that fails Q3 still does), all candidates that meet Q3 are ordered.
9. 0b3 with the top 2 of summary_0b2.json at 64^3: Q1-Q3, the order without a selection, and max |e_32 - e_64|
   (row 2j against row j) of the groups done at both N.
Exit status 0 if all pass.
"""
import json
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'ref'))
import analyze_a6 as A6       # noqa: E402
import analyze_reg as AR      # noqa: E402
import srmhd_reg as RG        # noqa: E402

results = []
THETA, DT = 0.01, 0.015


def ok(name, cond):
    results.append(bool(cond))
    print('%-4s %s' % ('OK' if cond else 'FAIL', name))


def cons_rows(n, W):
    """n rows of 27 columns with t = i dt, a varying E and the columns read by e and series."""
    rng = np.random.default_rng(7)
    a = np.zeros((n, 27))
    a[:, 0] = DT*np.arange(n)
    a[:, 1] = DT
    a[:, 2] = 100.0 + 1e-3*rng.standard_normal(n)       # M
    a[:, 7] = 130.0 + 0.1*rng.standard_normal(n)        # E
    a[:, 11] = 20.0                                      # E_Bm
    a[:, 12] = 2.0 + 0.1*rng.random(n)                   # E_dB
    a[:, 13] = 100.0                                     # int rho
    a[:, 14] = 40.0 + rng.random(n)                      # int b^2
    a[:, 15] = 0.5 + rng.random(n)                       # int v^2
    a[:, 16] = 0.5 + rng.random(n)                       # int u^2
    a[:, 17], a[:, 18], a[:, 21] = 0.5, 1.5, W
    return a


def write_code(runs, case, cons, exit_line, stdout=''):
    d = runs / (case + '_f1')
    d.mkdir(parents=True)
    (d / 'case.json').write_text(json.dumps(dict(case=case + '_f1', dt=DT, theta=THETA, h=1 + 4*THETA,
                                                 volume=(2*np.pi)**3, a=0.1)))
    with open(d / 'conservation.dat', 'w') as f:
        f.write('# 1:t ...\n# header\n')
        np.savetxt(f, cons, fmt='%25.17E')
    (d / 'exit_status').write_text(exit_line + '\n')
    (d / 'calliope.out.std').write_text(stdout)
    return d


def write_copy(out, phase, case, rows, stop, stats=None):
    meta = dict(case=case + '_f1', cand='v1', m=1, dt=DT, stop=stop,
                steps_done=len(rows) - 1 if stop is None else stop['step'] - 1)
    RG.save(dict(rows=rows, stats=np.zeros((0, len(RG.STATS))) if stats is None else stats, meta=meta),
            out / phase / 'v1' / (case + '_m1'))


def test_e():
    cons = cons_rows(5, 1.0)
    cj = dict(theta=THETA, h=1 + 4*THETA, volume=(2*np.pi)**3, a=0.1)
    ok('1 e_of equals analyze_a6.series e bit for bit', AR.same(AR.e_of(cons, THETA), A6.series(cj, None, cons)['e']))


def fixture(tmp):
    """Fabricated code runs and outputs of 01 and 01r; returns (runs, out, dict of the arrays)."""
    runs, out = tmp / 'runs', tmp / 'out'
    W = np.array([1, 1, 1, 1, 20, 30.0])
    cons = cons_rows(6, W)
    # the code reads the table back from the text file; the copy uses the same printed values
    write_code(runs, 'cold_A1_N32', cons, 'exit 1',
               '[proc    0] ABORT: recovery failed at            3 points (step          6, stage  3); see '
               'recovery_fail_p*.dat\n')
    rows = np.loadtxt(runs / 'cold_A1_N32_f1' / 'conservation.dat')
    st = dict(step=6, stage=3, t=float(rows[-1, 0]), reason='recovery failed at 2 points')
    write_copy(out, '01', 'cold_A1_N32', rows, st)
    write_copy(out, '01r', 'cold_A1_N32', rows.copy(), dict(st))
    cd = cons_rows(4, 1.0)
    write_code(runs, 'hot_A0.1_N32', cd, 'exit 0')
    write_copy(out, '01', 'hot_A0.1_N32', np.loadtxt(runs / 'hot_A0.1_N32_f1' / 'conservation.dat'), None)
    cs = cons_rows(4, np.array([1, 1, 1, 50.0]))
    write_code(runs, 'cold_A2_N32', cs, 'exit 1',
               '[proc    0] ABORT: non-finite value or |ln D| > s_abort\n'
               '[proc    0] invalid state at t =  6.0E-002, step     5, stage  1: lnD(ix, iy, iz) = (   20,   23,    2)'
               ' = -1.0393912794853638E+002\n'
               '[proc    0]     2 invalid values on this rank\n')
    rs = np.loadtxt(runs / 'cold_A2_N32_f1' / 'conservation.dat')
    st2 = dict(step=5, stage=1, t=float(rs[-1, 0]) + DT, reason='check_state: 2 points; (ix, iy, iz, lnD) = []')
    write_copy(out, '01', 'cold_A2_N32', rs, st2)
    write_copy(out, '01r', 'cold_A2_N32', rs.copy(), dict(st2))
    return runs, out, dict(rows=rows, st=st, rs=rs, st2=st2)


def test_01():
    tmp = Path(tempfile.mkdtemp())
    try:
        runs, out, a = fixture(tmp)
        rows, st = a['rows'], a['st']
        x = AR.check_01(runs, out, 'cold_A1_N32')
        ok('2 equal copy passes (max_de %s)' % x['max_de'], x['pass_'] and x['pass_e'] and x['pass_r'])
        ok('2 rows judged 4, over W 2, missing 0', (x['rows_judged'], x['rows_over_W'], x['rows_missing']) == (4, 2, 0))
        ok('2 stops: same step, stage and cause; points 2 and 3',
           x['stop_same_step_stage'] and x['stop_copy']['n_points'] == 2 and x['stop_code']['n_points'] == 3
           and x['stop_code']['cause'] == 'recovery' and (x['stop_code']['step'], x['stop_code']['stage']) == (6, 3))
        ef0 = rows[0, 7] - rows[0, 2]*(1 + 3*THETA) - rows[0, 11]
        for amp, row, want in ((5e-7, 2, True), (2e-6, 2, False), (1.0, 5, True)):
            r = rows.copy()
            r[row, 7] += amp*ef0
            write_copy(out, '01', 'cold_A1_N32', r, st)
            x = AR.check_01(runs, out, 'cold_A1_N32')
            ok('2 |de| = %g at row %d (W %g): pass_e %s (max_de %.3e, all %.3e)'
               % (amp, row, rows[row, 21], want, x['max_de'], x['max_de_all']),
               x['pass_e'] == want and abs(x['max_de_all'] - amp) <= 1e-9*max(amp, 1))
        write_copy(out, '01', 'cold_A1_N32', rows[:3], dict(st, step=4))
        x = AR.check_01(runs, out, 'cold_A1_N32')
        ok('2 copy with 3 rows: missing 1, fails', x['rows_missing'] == 1 and not x['pass_e'])
        r = rows.copy()
        r[:, 0] += 1e-3*DT
        write_copy(out, '01', 'cold_A1_N32', r, st)
        x = AR.check_01(runs, out, 'cold_A1_N32')
        ok('2 time shift 1e-3 dt: not comparable, fails', not x['comparable'] and not x['pass_e'])
        write_copy(out, '01', 'cold_A1_N32', rows, st)
        # 01r
        r = rows.copy()
        r[3, 7] = np.nextafter(r[3, 7], np.inf)
        cases = [('one ulp in rows', dict(rows=r), 'rows'),
                 ('other stats', dict(stats=np.ones((1, len(RG.STATS)))), 'stats'),
                 ('other reason', dict(stop=dict(st, reason='recovery failed at 3 points')), 'stop')]
        for name, kw, field in cases:
            write_copy(out, '01r', 'cold_A1_N32', kw.get('rows', rows), kw.get('stop', st), kw.get('stats'))
            x = AR.check_01(runs, out, 'cold_A1_N32')
            ok('3 01r %s: fails on %s only' % (name, field),
               x['pass_e'] and not x['pass_r'] and not x['pass_']
               and [k for k, v in x['repro'].items() if not v] == [field])
        for f in RG.out_paths(out / '01r' / 'v1' / 'cold_A1_N32_m1'):
            f.unlink()
        x = AR.check_01(runs, out, 'cold_A1_N32')
        ok('3 no 01r: fails', x['pass_e'] and not x['pass_r'] and not x['pass_'])
        write_copy(out, '01r', 'cold_A1_N32', rows, st)
        # completed and check_state
        x = AR.check_01(runs, out, 'hot_A0.1_N32')
        ok('4 completed run passes without 01r', x['pass_'] and 'pass_r' not in x and x['stop_code'] is None
           and x['stop_copy'] is None and x['stop_same_step_stage'])
        x = AR.check_01(runs, out, 'cold_A2_N32')
        ok('4 check_state: invalid_state at step 5, stage 1 in both, 2 points',
           x['pass_'] and x['stop_same_step_stage'] and x['stop_code']['cause'] == 'invalid_state'
           and (x['stop_code']['step'], x['stop_code']['stage'], x['stop_code']['n_points']) == (5, 1, 2)
           and x['stop_copy']['cause'] == 'invalid_state' and x['rows_over_W'] == 1)
        # judge and main
        cs = ['cold_A1_N32', 'hot_A0.1_N32', 'cold_A2_N32']
        s = AR.judge_01(runs, out, cs)
        ok('5 judge_01: 3 of 3 pass', (s['n_cases'], s['n_pass'], s['pass_']) == (3, 3, True))
        r = rows.copy()
        r[2, 7] += 2e-6*ef0
        write_copy(out, '01', 'cold_A1_N32', r, st)
        sys.argv = ['analyze_reg.py', '01', '--runs', str(runs), '--out', str(out), '--cases', ','.join(cs)]
        rc = AR.main()
        sj = json.loads((out / 'summary_01.json').read_text())
        ok('5 main: rc 1, summary_01.json with 2 of 3', rc == 1 and (sj['n_pass'], sj['pass_']) == (2, False))
    finally:
        shutil.rmtree(tmp)


# ---------------------------------------------------------------- 0a

def put(out, phase, cand, grp, N, m, rows, stop, n, dt, T_A, theta=THETA, stats=None):
    """A fabricated output of srmhd_reg.run_case."""
    meta = dict(case='%s_N%d_f1' % (grp, N), cand=cand or 'v1', m=m, dt=dt, n=n, N=N, T_A=T_A, theta=theta,
                steps_done=len(rows) - 1 if stop is None else stop['step'] - 1, stop=stop, Delta=2*np.pi/N)
    if stats is None:
        stats = np.zeros((meta['steps_done'], len(RG.STATS)))
        stats[:, RG.STATS.index('nu_max')] = 0.25*meta['Delta']
    RG.save(dict(rows=rows, stats=stats, meta=meta), Path(out) / phase / (cand or 'v1') / ('%s_N%d_m%d' % (grp, N, m)))


def put_0a(out, phase, grp, N, m, mode, t, n, dt):
    """mode 'stop' at t (a multiple of dt/m), 'end' (n steps, no stop) or 'short' (n - 5 steps, no stop); a row
    at the start of every step and at the end."""
    dm = dt/m
    if mode == 'stop':
        step = int(round(t/dm)) + 1
        rows = np.zeros((step, 27))
        rows[:, 0] = dm*np.arange(step)
        stop = dict(step=step, stage=1, t=float(rows[-1, 0]), reason='recovery failed at 3 points (fabricated)')
    else:
        k = n if mode == 'end' else n - 5
        rows = np.zeros((k + 1, 27))
        rows[:, 0] = dm*np.arange(k + 1)
        stop = None
    rows[:, 17], rows[:, 21] = 0.5, 1.0 + rows[:, 0]
    put(out, phase, None, grp, N, m, rows, stop, n, dm, 1.0)


A0 = {('cold_A0.3', 32): (0.30, {2: 0.31, 4: 0.32, 8: 0.325, 16: 0.326875}, 'blowup'),
      ('cold_A0.3', 64): (0.40, {2: 0.45, 4: 0.46, 8: 0.4625}, 'blowup'),
      ('cold_A1', 32): (0.50, {2: 0.52, 4: 0.53, 8: 0.535, 16: 'end'}, 'instability'),
      ('cold_A1', 64): (0.12, {2: 0.30, 4: 0.30, 8: 0.305, 16: 0.306875}, 'both'),
      ('cold_A2', 32): (0.50, {2: 0.50, 4: 0.50, 8: 0.52, 16: 0.55}, 'unclassified'),
      ('cold_A2', 64): (0.50, {2: 0.50, 4: 0.50, 8: 0.5025, 16: 0.506875}, 'unclassified'),
      ('hot_A1', 32): (0.50, {2: 0.52, 4: 0.53, 8: None, 16: 0.536875}, 'incomplete'),
      ('hot_A1', 64): (0.50, {2: 0.52, 4: 0.53, 8: 0.535, 16: 'short'}, 'incomplete'),
      ('hot_A2', 32): (0.20, {2: 0.30, 4: 0.30, 8: 0.35, 16: 0.41}, 'instability'),
      ('hot_A2', 64): (0.30, {2: 0.30, 4: 0.31, 8: 0.315, 16: 0.31625}, 'blowup')}


def test_0a():
    tmp = Path(tempfile.mkdtemp())
    try:
        out, dt = tmp / 'out', 0.01
        for (g, N), (t1, _, _) in A0.items():
            put_0a(out, '01', g, N, 1, 'stop', t1, 26*N, dt)
        for j in RG.jobs('0a', tmp / 'runs', out):
            g, N, m = AR.case_of(j)
            v = A0[(g, N)][1][m]
            if v is not None:
                put_0a(out, '0a', g, N, m, v if isinstance(v, str) else 'stop', v if not isinstance(v, str) else 0.0,
                       j['nmax'], dt)
        s = AR.judge_0a(tmp / 'runs', out)
        got = {(x['group'], x['N']): x['cls'] for x in s['cases']}
        bad = [k for k, v in A0.items() if got[k] != v[2]]
        for x in s['cases']:
            print('     ' + AR.line_0a(x))
        ok('6 0a: the classes of the 10 runs (mismatches %s)' % bad, not bad)
        x = [c for c in s['cases'] if (c['group'], c['N']) == ('cold_A0.3', 64)][0]
        ok('6 0a: cold_A0.3 at 64^3 uses m = 1, 2, 4, 8; |t_s(8) - t_s(4)| = 0.0025 T_A',
           x['ms'] == [1, 2, 4, 8] and abs(x['dts_hi_TA'] - 0.0025) < 1e-9)
        ok('6 0a: counts', s['counts'] == dict(blowup=3, instability=2, both=1, unclassified=2, incomplete=2)
           and not s['complete'])
        sys.argv = ['analyze_reg.py', '0a', '--runs', str(tmp / 'runs'), '--out', str(out)]
        rc = AR.main()
        sj = json.loads((out / 'summary_0a.json').read_text())
        ok('6 0a main: rc 1 (incomplete), summary_0a.json', rc == 1 and sj['counts'] == s['counts'])
    finally:
        shutil.rmtree(tmp)


# ---------------------------------------------------------------- 0b

NST = {32: 6, 64: 12}
DTN = {32: 0.015, 64: 0.0075}
TA = 0.045
ALL = RG.GROUPS_STOP + RG.GROUPS_DONE


def base_rows(g, N):
    """Rows of a run of group g done to 2 T_A; those of 32^3 are the even rows of 64^3."""
    rng = np.random.default_rng(100 + ALL.index(g))
    n = NST[64] + 1
    a = np.zeros((n, 27))
    a[:, 0] = DTN[64]*np.arange(n)
    a[:, 1] = DTN[64]
    a[:, 2] = 100.0
    a[:, 7] = 130.0 + 0.1*rng.standard_normal(n)
    a[:, 11] = 20.0
    a[:, 17], a[:, 21] = 0.5, 1.2
    a[:, 25], a[:, 26] = 1e-19, 1e-18
    if N == 32:
        a = a[::2].copy()
        a[:, 1] = DTN[32]
    return a


def ef0(a):
    return a[0, 7] - a[0, 2]*(1 + 3*THETA) - a[0, 11]


def fixture_0b(tmp):
    """The code's runs (case.json, conservation.dat) and the 01 outputs of v1 at N = 32 and 64."""
    runs, out = tmp / 'runs', tmp / 'out'
    for N in (32, 64):
        for i, g in enumerate(ALL):
            d = runs / ('%s_N%d_f1' % (g, N))
            d.mkdir(parents=True)
            (d / 'case.json').write_text(json.dumps(dict(case=d.name, N=N, dt=DTN[N], nstep=NST[N], T_A=TA,
                                                         theta=THETA)))
            cons = base_rows(g, N)
            cons[:, 25], cons[:, 26] = 1e-19*(i + 1), 1e-18*(i + 1)
            with open(d / 'conservation.dat', 'w') as f:
                f.write('# header\n')
                np.savetxt(f, cons, fmt='%25.17E')
            b = base_rows(g, N)
            if g in RG.GROUPS_STOP:
                put(out, '01', None, g, N, 1, b[:4], dict(step=4, stage=3, t=float(b[3, 0]), reason='recovery failed '
                    'at 2 points'), NST[N], DTN[N], TA)
            else:
                put(out, '01', None, g, N, 1, b, None, NST[N], DTN[N], TA)
    return runs, out


def put_cand(out, phase, cand, N, nq1, ratios, edit=None):
    """Candidate cand in the 8 groups: the first nq1 stopped groups done, the others stopped at step 3; done
    group i has e - e_v1 = ratios[i] Q2_REF at row 2 (row 4 at 64^3), or stops at step 3 if ratios[i] is None.
    edit(g, rows) may change the rows."""
    for g in ALL:
        b = base_rows(g, N)
        if g in RG.GROUPS_STOP:
            done = RG.GROUPS_STOP.index(g) < nq1
        else:
            r = ratios[RG.GROUPS_DONE.index(g)]
            done = r is not None
            if done:
                b[2 if N == 32 else 4, 7] += r*AR.Q2_REF[(g, N)]*ef0(b)
        if edit:
            edit(g, b)
        if done:
            put(out, phase, cand, g, N, 1, b, None, NST[N], DTN[N], TA)
        else:
            put(out, phase, cand, g, N, 1, b[:3], dict(step=3, stage=2, t=float(b[2, 0]), reason='recovery failed '
                'at 1 points'), NST[N], DTN[N], TA)


def edit_rjl(g, b):
    if g == 'hot_A0.3':
        b[3, 26] = 9e-17


def edit_shift(g, b):
    if g == 'cold_A0.1':
        b[:, 0] += 1e-3*DTN[32]


def edit_dmp(g, b):
    if g == 'cold_A1':
        b[1, 2] += 1e-3*100.0
        b[2, 5] += 2e-3*100.0


SPEC1 = {'R4-0.5L': (5, (0.1, 0.2, 0.3), edit_dmp), 'R4-0.5D': (5, (0.1, 0.5, 0.2), None),
         'RJL': (5, (0.05, 0.05, 0.05), edit_rjl), 'R1-0.5L': (4, (0.01, 0.01, 0.01), None),
         'R1-0.25D': (5, (0.1, 1.5, 0.1), None), 'R1-0.5D': (0, (0.1, 0.1, None), None),
         'R4-0.25L': (0, (0.1, 0.1, 0.1), edit_shift), 'R1-0.25L': (0, (0.1, 0.1, 0.1), None),
         'R4-0.25D': (0, (0.1, 0.1, 0.1), None), 'RJD': (0, (0.1, 0.1, 0.1), None)}
ORDER1 = ['R4-0.5L', 'R4-0.5D', 'R1-0.25D', 'R1-0.5L', 'R1-0.25L', 'R4-0.25D', 'RJD', 'R1-0.5D', 'R4-0.25L']
SPEC2 = {'R4-0.5L+F1e-3': (5, (0.01, 0.01, 0.01)), 'F1e-3': (5, (0.2, 0.2, 0.2)), 'F1e-4': (0, (0.1, 0.1, 0.1)),
         'R4-0.5L+F1e-4': (0, (0.1, 0.1, 0.1)), 'R4-0.5D+F1e-4': (0, (0.1, 0.1, 0.1)),
         'R4-0.5D+F1e-3': (0, (0.1, 0.1, 0.1))}


def test_0b():
    tmp = Path(tempfile.mkdtemp())
    try:
        runs, out = fixture_0b(tmp)
        for c, (k, r, e) in SPEC1.items():
            put_cand(out, '0b1', c, 32, k, r, e)
        # 7. 0b1
        sys.argv = ['analyze_reg.py', '0b1', '--runs', str(runs), '--out', str(out)]
        rc = AR.main()
        s = json.loads((out / 'summary_0b1.json').read_text())
        cs = {c['cand']: c for c in s['candidates']}
        by = s['runs_by_cand']
        ok('7 0b1: divb reference 8e-19, 8e-18', np.allclose(s['divb_ref']['32'], [8e-19, 8e-18], rtol=1e-12, atol=0))
        ok('7 0b1: Q1 and Q2 counts', all((cs[c]['nQ1'], cs[c]['nQ2']) == (k, sum(x is not None and x <= 1 for x in r)
                                                                            - (c == 'R4-0.25L'))
                                          for c, (k, r, _) in SPEC1.items()))
        ok('7 0b1: ratio of R4-0.5D = 0.5, of R1-0.5D and R4-0.25L infinite',
           abs(cs['R4-0.5D']['max_ratio'] - 0.5) < 1e-9 and cs['R1-0.5D']['max_ratio'] == AR.INF
           and cs['R4-0.25L']['max_ratio'] == AR.INF)
        x = [y for y in by['R4-0.25L'] if y['group'] == 'cold_A0.1'][0]
        ok('7 0b1: time shift 1e-3 dt is not comparable (ratio inf)',
           not x['cmp_v1']['comparable'] and x['ratio'] == AR.INF and x['done'])
        ok('7 0b1: Q3 fails for RJL only', [c for c in cs if not cs[c]['q3']] == ['RJL'])
        x = [y for y in by['R4-0.5L'] if y['group'] == 'cold_A1'][0]
        d32 = 2*np.pi/32
        ok('7 0b1: records of R4-0.5L cold_A1: nu/Delta 0.25, dt nu K2 (lnD), dM 1e-3, dP 2e-3, steps 6',
           abs(x['stats']['nu_Delta_max'] - 0.25) < 1e-12
           and abs(x['stats']['dt_nu_K2_lnD'] - DTN[32]*0.25*d32*675) < 1e-12
           and abs(x['dM_rel'] - 1e-3) < 1e-12 and abs(x['dP_rel'] - 2e-3) < 1e-12 and x['stats']['steps'] == 6)
        sel = s['selection']
        ok('7 0b1: order %s, top2, no tie, rc 0' % sel['order'],
           sel['order'] == ORDER1 and sel['top2'] == ORDER1[:2] and sel['tie_2_3'] is False and rc == 0
           and sel['excluded_q3'] == ['RJL'])
        # 8. 0b2 with the top 2 of summary_0b1.json
        for c, (k, r) in SPEC2.items():
            put_cand(out, '0b2', c, 32, k, r)
        sys.argv = ['analyze_reg.py', '0b2', '--runs', str(runs), '--out', str(out)]
        rc = AR.main()
        s2 = json.loads((out / 'summary_0b2.json').read_text())
        sel = s2['selection']
        ok('8 0b2: cands from summary_0b1.json, 16 candidates, only floorless, order of 0b1',
           s2['cands'] == ORDER1[:2] and len(s2['candidates']) == 16 and sel['only_floorless'] is True
           and sel['order'] == ORDER1 and sel['top2'] == ORDER1[:2] and rc == 0)
        # 9. 0b3 with the top 2 of summary_0b2.json
        put_cand(out, '0b3', 'R4-0.5L', 64, 5, (0.0, 0.5, 0.0))
        put_cand(out, '0b3', 'R4-0.5D', 64, 4, (0.0, 0.0, 0.0))
        sys.argv = ['analyze_reg.py', '0b3', '--runs', str(runs), '--out', str(out)]
        rc = AR.main()
        s3 = json.loads((out / 'summary_0b3.json').read_text())
        cs3 = {c['cand']: c for c in s3['candidates']}
        sel = s3['selection']
        ok('9 0b3: Q1 5 and 4, Q2 3 and 3, ratio 0.5, order without selection, rc 0',
           (cs3['R4-0.5L']['nQ1'], cs3['R4-0.5D']['nQ1'], cs3['R4-0.5L']['nQ2'], cs3['R4-0.5D']['nQ2']) == (5, 4, 3, 3)
           and abs(cs3['R4-0.5L']['max_ratio'] - 0.5) < 1e-9 and sel['order'] == ['R4-0.5L', 'R4-0.5D']
           and sel['top2'] is None and rc == 0 and s3['cands'] == ['R4-0.5L', 'R4-0.5D'])
        e = {(c, x['group']): x.get('e32_e64') for c, lst in s3['runs_by_cand'].items() for x in lst}
        want = abs(0.2*AR.Q2_REF[('hot_A0.1', 32)] - 0.5*AR.Q2_REF[('hot_A0.1', 64)])
        ok('9 0b3: e32 - e64 of R4-0.5L hot_A0.1 = %.6e, cold_A0.1 = 0.1 Q2_REF(32), R4-0.5D hot_A2 not compared'
           % want, abs(e[('R4-0.5L', 'hot_A0.1')]['max_de_e32_e64'] - want) < 1e-12
           and abs(e[('R4-0.5L', 'cold_A0.1')]['max_de_e32_e64'] - 0.1*AR.Q2_REF[('cold_A0.1', 32)]) < 1e-12
           and 'max_de_e32_e64' not in e[('R4-0.5D', 'hot_A2')] and e[('R4-0.5D', 'hot_A0.1')]['phase32'] == '0b1')
        # 7. tie at places 2 and 3, and a missing output
        put_cand(out, '0b1', 'R1-0.25D', 32, 5, (0.1, 0.5, 0.2))
        sel = AR.judge_0b('0b1', runs, out)['selection']
        ok('7 0b1: tie of R1-0.25D and R4-0.5D at places 2 and 3 flagged (order %s)' % sel['order'][:3],
           sel['tie_2_3'] is True and sel['order'][:3] == ['R4-0.5L', 'R1-0.25D', 'R4-0.5D'])
        k, r, ed = SPEC1['R1-0.25D']
        put_cand(out, '0b1', 'R1-0.25D', 32, k, r, ed)
        f = RG.out_paths(out / '0b1' / 'RJD' / 'hot_A1_N32_m1')
        keep = [x.read_bytes() for x in f]
        f[1].unlink()
        sel = AR.judge_0b('0b1', runs, out)['selection']
        ok('7 0b1: a missing output gives no order (incomplete %s)' % sel['incomplete'],
           sel['order'] is None and sel['top2'] is None and sel['incomplete'] == ['RJD'])
        for x, b in zip(f, keep):
            x.write_bytes(b)
        # 8. no floorless candidate that meets Q3 meets Q1 in all 5 (RJL does, but fails Q3)
        for c in ('R4-0.5L', 'R4-0.5D', 'R1-0.25D'):
            k, r, ed = SPEC1[c]
            put_cand(out, '0b1', c, 32, 4, r, ed)
        sel = AR.judge_0b('0b2', runs, out, ORDER1[:2])['selection']
        ok('8 0b2: all candidates ordered, top2 R4-0.5L+F1e-3 and F1e-3 (order %s)' % sel['order'][:4],
           sel['only_floorless'] is False and sel['top2'] == ['R4-0.5L+F1e-3', 'F1e-3']
           and 'RJL' not in sel['order'] and len(sel['order']) == 15)
    finally:
        shutil.rmtree(tmp)


if __name__ == '__main__':
    for t in (test_e, test_01, test_0a, test_0b):
        t()
    nf = results.count(False)
    print('%d failures of %d checks' % (nf, len(results)))
    sys.exit(0 if nf == 0 else 1)
