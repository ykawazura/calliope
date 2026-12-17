#!/usr/bin/env python3
"""Check compare_a6_v2.py on fabricated tables (no Calliope run, no copy's output).

    python3 test_compare_a6_v2.py WORK        (WORK: an empty or absent directory)

WORK/a6_v2 holds runs of v2 (conservation.dat 27 columns, budget.dat 22, reg.dat 6, exit_status, calliope.out.std
with the timer lines), WORK/a6 the v1 runs of the same names (budget.dat 20 columns), and summary.json of
analyze_a6.py for both are written by hand. analyze_v2.check_t5 is replaced by a stub that records its arguments,
so (c) is checked for the runs it is called on and for the reference path, not for the comparison itself
(test_analyze_v2.py checks that). Runs of v2 (expected (b), overall):
  cold_A0.1_N32_f1   complete; (c) with 0b1/RJD/cold_A0.1_N32_m1; class complete_unresolved in v2 against
                     complete_resolved in v1 (flag); e of v1 lower by DE at one row (max|e2 - e1| = DE)  (pass, pass)
  cold_A0.1_N64_f1   complete; (c) with 0b3/RJD/cold_A0.1_N64_m1 whose stub fails                      (pass, fail)
  cold_A0.1_N128_f1  complete in chunk_1 and the run directory, the seam row repeated in conservation.dat and
                     reg.dat; no (c); the step time summed over the two chunks                         (pass, pass)
  cold_A0.1_N64_f2   complete; no (c)                                                                   (pass, pass)
  hot_A0.1_N32_f1    complete with the last row of reg.dat missing                                      (fail, fail)
  hot_A0.1_N64_f1    complete with t of row 5 of reg.dat off by 1e-9 dt                                 (fail, fail)
  hot_A0.1_N128_f1   complete with 20 columns of budget.dat                                             (fail, fail)
  cold_A0.3_N32_f1, cold_A0.3_N64_f1   complete; cold_A0.3_N128_f1 stopped (exit 1, rows to step STOP); v1 of all
                     three stopped (flag: completes at 32 and 64, stops at 128)                         (pass, pass)
  hot_A0.3_N32_f1    complete with dM/dt_reg = 1e-10 M0/t_end in every row (flag); not in summary.json of v2
                     ((a) not judged)                                                                   (pass, fail)
Checked besides: the amounts of reg.dat and budget.dat columns 21-22 against sums of the fabricated values; the
convergence pairs with v1 values; --batch 1 with a passing run only (exit 0) and with a missing run (exit 1);
the exit code 1 and n_pass 0 without summary.json of v2.
Exit code 0 only if every check passes.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import compare_a6_v2 as CV       # noqa: E402

TH, M0, EB, E_dB0 = 1.0, 1.0, 0.5, 1.0
NSTEP, STOP, DE = 12, 7, 3e-3
TOL = 1e-12
FAILS = []
CALLS = []


def check(name, ok, detail=''):
    print('  %-62s %s  %s' % (name, 'PASS' if ok else 'FAIL', detail), flush=True)
    if not ok:
        FAILS.append(name)


def savetab(path, a):
    np.savetxt(path, a, header='fake', fmt='%26.17e')


def case(name):
    grp, rest = name.rsplit('_N', 1)
    N, f = (int(x) for x in rest.split('_f'))
    state, A = grp.split('_A')
    dt = 0.1/(N*f)
    return dict(case=name, state=state, A=float(A), N=N, f=f, theta=TH, dt=dt, nstep=NSTEP, t_end=NSTEP*dt,
                T_A=1.0, E_dB0=E_dB0, M0=M0, reg=dict(reg_on=True))


def tables(cj, n, v2=True, shift=None, nu_rows=(), dMdt=0.0):
    """conservation.dat (n + 1 rows), budget.dat and reg.dat (n rows) of a run that ends after step n."""
    dt = cj['dt']
    t = np.arange(n + 1)*dt
    cons = np.zeros((n + 1, 27))
    ef = 1 - 0.01*np.arange(n + 1)
    if shift is not None:
        ef[shift] -= DE
    cons[:, 0], cons[:, 2], cons[:, 11], cons[:, 7], cons[:, 21] = t, M0, EB, M0*(1 + 3*TH) + EB + ef, 1.0
    bud = np.zeros((n, 22 if v2 else 20))
    bud[:, 0], bud[:, 1], bud[:, 9] = t[:-1], dt, 0.02
    reg = np.zeros((n, 6))
    reg[:, 0], reg[:, 1], reg[:, 2] = t[:-1], dt, 0.03
    if v2:
        for i in (i for i in nu_rows if i < n):
            reg[i, 3], reg[i, 4], bud[i, 20] = 0.2 + 0.1*i, 0.01*i, 0.005
        bud[:, 21] = dMdt
    return cons, bud, reg


def timer(solve, steps):
    return (' fake run\n   step (solve)                  %.4E  %.4E  100.00 %%\n # of steps advanced        %d\n'
            'wall 1 s\n' % (0.9*solve, solve, steps))


def write(run, cj, cons, bud, reg, status, solve, v2=True):
    run.mkdir(parents=True)
    (run / 'case.json').write_text(json.dumps(cj, indent=1))
    (run / 'exit_status').write_text(status + '\n')
    savetab(run / 'conservation.dat', cons)
    savetab(run / 'budget.dat', bud)
    if v2:
        savetab(run / 'reg.dat', reg)
    (run / 'calliope.out.std').write_text(timer(solve, len(bud)))


def stub(run, ref):
    CALLS.append((Path(run).name, Path(ref)))
    ok = Path(ref).name != 'cold_A0.1_N64_m1'
    return dict(pass_=ok, notes=[] if ok else ['stub fails'])


def run_main(argv):
    CALLS.clear()
    rc = CV.main(argv)
    return rc, json.loads(Path(argv[argv.index('--out') + 1]).read_text())


def main():
    work = Path(sys.argv[1]).resolve()
    if work.exists() and any(work.iterdir()):
        sys.exit('%s exists and is not empty' % work)
    v2d, v1d, regd = work / 'a6_v2', work / 'a6', work / 'reg'
    for d in (v2d, v1d, regd):
        d.mkdir(parents=True)
    CV.AV.check_t5 = stub

    names = ['cold_A0.1_N32_f1', 'cold_A0.1_N64_f1', 'cold_A0.1_N128_f1', 'cold_A0.1_N64_f2', 'hot_A0.1_N32_f1',
             'hot_A0.1_N64_f1', 'hot_A0.1_N128_f1', 'cold_A0.3_N32_f1', 'cold_A0.3_N64_f1', 'cold_A0.3_N128_f1',
             'hot_A0.3_N32_f1']
    cjs = {x: case(x) for x in names}
    nu_rows = (3, 4, 8)
    for x in names:
        cj = cjs[x]
        stopped = x == 'cold_A0.3_N128_f1'
        n = STOP if stopped else NSTEP
        cons, bud, reg = tables(cj, n, nu_rows=nu_rows,
                                dMdt=1e-10*M0/cj['t_end'] if x == 'hot_A0.3_N32_f1' else 0.0)
        if x == 'hot_A0.1_N32_f1':
            reg = reg[:-1]
        if x == 'hot_A0.1_N64_f1':
            reg[4, 0] += 1e-9*cj['dt']
        if x == 'hot_A0.1_N128_f1':
            bud = bud[:, :20]
        run = v2d / x
        if x == 'cold_A0.1_N128_f1':
            k = 5      # chunk_1 ends after step k; the run directory repeats row k of conservation.dat and reg.dat
            c1 = run / 'chunk_1'
            write(c1, cj, cons[:k + 1], bud[:k], reg[:k + 1], 'incomplete', 2.0)
            (c1 / 'case.json').unlink()
            (run / 'case.json').write_text(json.dumps(cj, indent=1))
            (run / 'exit_status').write_text('exit 0\n')
            savetab(run / 'conservation.dat', cons[k:])
            savetab(run / 'budget.dat', bud[k:])
            savetab(run / 'reg.dat', reg[k:])
            (run / 'calliope.out.std').write_text(timer(3.0, n - k))
        else:
            write(run, cj, cons, bud, reg, 'exit 1' if stopped else 'exit 0', 1.5*n)
        # v1: e lower by DE at row 6 for cold_A0.1_N32_f1; cold A0.3 stopped at step 4
        st1 = x.startswith('cold_A0.3')
        c1, b1, r1 = tables(cj, 4 if st1 else NSTEP, v2=False, shift=6 if x == 'cold_A0.1_N32_f1' else None)
        write(v1d / x, cj, c1, b1, r1, 'exit 1' if st1 else 'exit 0', 0.5*len(b1), v2=False)

    def summ(cls, conv):
        return dict(cases=[dict(case=x, cls=c, pass_=True) for x, c in cls.items()], convergence=conv)
    conv2 = [dict(a='cold_A0.1_N32_f1', b='cold_A0.1_N64_f1', kind='N', max_de=0.02, complete=[True, True]),
             dict(a='cold_A0.3_N32_f1', b='cold_A0.3_N64_f1', kind='N', max_de=0.25, complete=[True, True])]
    conv1 = [dict(a='cold_A0.1_N32_f1', b='cold_A0.1_N64_f1', kind='N', max_de=0.0239, complete=[True, True])]
    cls2 = {x: ('stopped' if x == 'cold_A0.3_N128_f1' else 'complete_resolved') for x in names if x != 'hot_A0.3_N32_f1'}
    cls2['cold_A0.1_N32_f1'] = 'complete_unresolved'
    cls1 = {x: ('stopped' if x.startswith('cold_A0.3') else 'complete_resolved') for x in names}
    (v2d / 'summary.json').write_text(json.dumps(summ(cls2, conv2)))
    (v1d / 'summary.json').write_text(json.dumps(summ(cls1, conv1)))

    base = ['--runs', str(v2d), '--a6', str(v1d), '--reg', str(regd)]
    rc, S = run_main(base + ['--out', str(work / 's.json')])
    C = {c['case']: c for c in S['cases']}
    want_b = {x: x not in ('hot_A0.1_N32_f1', 'hot_A0.1_N64_f1', 'hot_A0.1_N128_f1') for x in names}
    want = dict(want_b, **{'cold_A0.1_N64_f1': False, 'hot_A0.3_N32_f1': False})
    got_b = {x: C[x]['b_pass'] for x in names}
    got = {x: C[x]['pass_'] for x in names}
    check('(b) per run', got_b == want_b, str({x: v for x, v in got_b.items() if v != want_b[x]}))
    check('overall per run', got == want, str({x: v for x, v in got.items() if v != want[x]}))
    check('exit 1 with failing runs; n_pass', rc == 1 and S['n_pass'] == sum(want.values()), '%d %d' % (rc, S['n_pass']))
    check('hot_A0.1_N32_f1: note of the rows of reg.dat',
          any('reg.dat has 11 rows, nstep = 12' in s for s in C['hot_A0.1_N32_f1']['b_notes']),
          str(C['hot_A0.1_N32_f1']['b_notes']))
    check('hot_A0.1_N64_f1: note of t of row 5',
          any(s.startswith('t of reg.dat row 5') for s in C['hot_A0.1_N64_f1']['b_notes'])
          and abs(C['hot_A0.1_N64_f1']['b']['t_mismatch_dt'] - 1e-9) < 1e-12,
          str(C['hot_A0.1_N64_f1']['b_notes']))
    check('hot_A0.1_N128_f1: note of 20 columns',
          any('budget.dat has 20 columns' in s for s in C['hot_A0.1_N128_f1']['b_notes']),
          str(C['hot_A0.1_N128_f1']['b_notes']))
    check('cold_A0.3_N128_f1: stopped, (b) on the common rows', C['cold_A0.3_N128_f1']['b_pass']
          and not C['cold_A0.3_N128_f1']['b']['complete'] and C['cold_A0.3_N128_f1']['exit'] == 'exit 1')
    ch = C['cold_A0.1_N128_f1']['b']
    check('cold_A0.1_N128_f1: seam rows dropped, nstep rows', ch['reg_rows_dropped'] == 1
          and ch['cons_rows_dropped'] == 1 and ch['rows_reg'] == NSTEP and ch['rows_budget'] == NSTEP, str(ch))
    check('hot_A0.3_N32_f1: (a) not judged', not C['hot_A0.3_N32_f1']['a_judged'] and C['hot_A0.3_N32_f1']['b_pass'])

    # (c): the runs and reference paths of the stub
    wc = sorted((x, regd / ('0b1' if cjs[x]['N'] == 32 else '0b3') / 'RJD' / ('%s_N%d_m1' % (x.rsplit('_N', 1)[0],
                                                                                         cjs[x]['N'])))
                for x in names if cjs[x]['f'] == 1 and cjs[x]['N'] in (32, 64))
    check('(c): check_t5 for N = 32, 64, f = 1 with 0b1, 0b3', sorted(CALLS) == wc,
          '%d calls, want %d' % (len(CALLS), len(wc)))
    check('(c): n_c, n_c_pass', S['n_c'] == len(wc) and S['n_c_pass'] == len(wc) - 1, '%d %d' % (S['n_c'], S['n_c_pass']))

    # amounts
    x = C['cold_A0.1_N32_f1']
    cj = cjs['cold_A0.1_N32_f1']
    r = x['reg']
    ok = (r['steps_nu_pos'] == len(nu_rows) and abs(r['nu_max_over_C2Delta'] - 1.0) <= TOL
          and abs(r['frac_max'] - 0.08) <= TOL and abs(r['t_first_nu'] - 3*cj['dt']) <= TOL
          and abs(r['I_reg_end'] - 3*0.005*cj['dt']/E_dB0) <= TOL
          and abs(r['I_resN_noreg_end'] - (NSTEP*0.02 - 3*0.005)*cj['dt']/E_dB0) <= TOL
          and r['I_Mreg_end'] == 0 and r['dM_reg_bound'] == 0 and abs(r['dt_reg'] - 0.03) <= TOL)
    check('amounts of reg.dat and budget.dat columns 21-22', ok, json.dumps(r))
    v = x['v1']
    check('v1: max|e2 - e1| = DE/ef_0, comparable, class', abs(v['max_de'] - DE) <= 1e-12 and v['comparable']
          and v['v1_cls'] == 'complete_resolved' and v['rows_common'] == NSTEP + 1, json.dumps(v))
    check('step time: v2 1.5, v1 0.5, ratio 3', abs(v['step_s_v2'] - 1.5) <= TOL and abs(v['step_s_v1'] - 0.5) <= TOL
          and abs(v['step_ratio'] - 3) <= TOL, '%s %s' % (v.get('step_s_v2'), v.get('step_s_v1')))
    v = C['cold_A0.1_N128_f1']['v1']
    check('step time over the chunks: (2 + 3)/12', abs(v['step_s_v2'] - 5/NSTEP) <= TOL, str(v.get('step_s_v2')))
    v = C['cold_A0.3_N128_f1']['v1']
    check('stopped v1: t_last and rows common', v['v1_status'] == 'exit 1' and abs(v['v1_t_last_TA'] - 4*cjs[
        'cold_A0.3_N128_f1']['dt']) <= TOL and v['rows_common'] == 5, json.dumps(v))

    # convergence and flags
    cv = {(c['a'], c['b']): c for c in S['convergence']}
    check('convergence: v2 and v1 values', cv[('cold_A0.1_N32_f1', 'cold_A0.1_N64_f1')]['max_de_v1'] == 0.0239
          and cv[('cold_A0.3_N32_f1', 'cold_A0.3_N64_f1')]['max_de_v1'] is None
          and cv[('cold_A0.3_N32_f1', 'cold_A0.3_N64_f1')]['max_de_v2'] == 0.25, json.dumps(S['convergence']))
    fl = S['flags']
    check('flag: complete_resolved in v1, not in v2', any(f.startswith('cold_A0.1_N32_f1: complete_resolved in v1')
                                                          for f in fl), str(fl))
    check('flag: dM/dt_reg', any(f.startswith('hot_A0.3_N32_f1: max|dM/dt_reg|') for f in fl), str(fl))
    check('flag: cold A0.3 completes at 32, 64, stops at 128', any(f.startswith('cold A = 0.3') for f in fl), str(fl))
    check('flags: 3 in all', len(fl) == 3, str(fl))

    # --batch
    (v2d / 'cases_1.txt').write_text('x/a6_v2/cold_A0.1_N64_f2\nx/a6_v2/cold_A0.1_N128_f1\n')
    (v2d / 'cases_2.txt').write_text('x/a6_v2/cold_A0.1_N64_f2\nx/a6_v2/gone\n')
    rc1, s1 = run_main(base + ['--batch', '1', '--out', str(work / 's1.json')])
    rc2, s2 = run_main(base + ['--batch', '2', '--out', str(work / 's2.json')])
    check('--batch 1: exit 0, 2 runs', rc1 == 0 and s1['n_cases'] == 2 and s1['n_pass'] == 2, '%d %d' % (rc1, s1['n_cases']))
    check('--batch 2: exit 1, gone missing', rc2 == 1 and s2['missing'] == ['gone'] and s2['n_cases'] == 1,
          '%d %s' % (rc2, s2['missing']))

    # without summary.json of v2
    (v2d / 'summary.json').rename(work / 'summary_v2_a.json')
    rc3, s3 = run_main(base + ['--batch', '1', '--out', str(work / 's3.json')])
    check('no summary.json of v2: exit 1, n_pass 0', rc3 == 1 and s3['n_pass'] == 0 and not s3['summary_a6_v2'],
          '%d %d' % (rc3, s3['n_pass']))
    shutil.move(str(work / 'summary_v2_a.json'), str(v2d / 'summary.json'))

    print('%d failures' % len(FAILS) + (': ' + '; '.join(FAILS) if FAILS else ''))
    sys.exit(1 if FAILS else 0)


if __name__ == '__main__':
    main()
