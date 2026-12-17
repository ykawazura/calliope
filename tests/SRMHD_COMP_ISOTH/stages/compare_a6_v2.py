#!/usr/bin/env python3
"""Stage 1c of SRMHD_COMP_ISOTH (tests/SRMHD_COMP_ISOTH/README.md, #### 段階 1c: A6 の v2 での走らせ直し, written
before the runs): the criteria (b) and (c), the verdict of 1c with (a) taken from analyze_a6.py, and the items
recorded without a pass or fail.

    python3 compare_a6_v2.py [--runs DIR] [--a6 DIR] [--a6-summary FILE] [--reg DIR] [--out FILE] [--batch 1|2]
        defaults: --runs tests/SRMHD_COMP_ISOTH/runs/a6_v2 (gen_v2.py --stage 1c), --a6 runs/a6 (the v1 runs),
        --a6-summary A6/summary.json (analyze_a6.py of v1; if it does not exist the v1 class is the status only),
        --reg runs/reg_20261204 (the copy), --out RUNS/summary_v2.json; --batch b checks only the runs of
        RUNS/cases_<b>.txt. Exits with 0 only if every run checked passes (a), (b) and, where it applies, (c).

(a) the case of RUNS/summary.json (analyze_a6.py --runs RUNS) with pass_ true; a run absent from it is not judged
    and fails.
(b) tables of v2, chunks concatenated (analyze_a4a5.cat_table) and rows of the same t as the row before dropped
    (analyze_a4a5.dedup_t): reg.dat has 6 columns and budget.dat 22. A complete run (exit 0): reg.dat has nstep
    rows and budget.dat nstep rows, and row i of reg.dat has the t of row i of conservation.dat to TOL_T dt.
    Any other run: the same t over the rows both have; a run without reg.dat, budget.dat or conservation.dat
    fails.
(c) the runs with N = 32, 64 and f = 1: analyze_v2.check_t5 against REG/0b1/RJD/<group>_N32_m1 and
    REG/0b3/RJD/<group>_N64_m1.

Recorded without a pass or fail:
  v1: the status, class (from A6/summary.json) and t of the last row of conservation.dat of the v1 run of the same
      name, and max|e_v2 - e_v1| over the common rows (e of analyze_reg.e_of, the same as analyze_a6.series;
      comparable when t agrees to TOL_T dt over those rows).
  regularization: rows of reg.dat with nu > 0, max nu/(C2 Delta), max frac, t of the first row with nu > 0;
      int eps_reg dt/E_dB0 (col 21), int dM/dt_reg dt/M0 (col 22), max|dM/dt_reg| t_end/M0 (t_end of case.json;
      above DM_REG it is listed in flags), int res_N_noreg dt/E_dB0 (col 10 - col 21).
  time per step: the rank maximum of 'step (solve)' of the timer over '# of steps advanced', each summed over
      the chunks, for v2 and for the v1 run, and their ratio.
  convergence: the pairs of RUNS/summary.json with max|de| of v2 and of the same pair of v1 (A6/summary.json).
  flags (the branches of the README): a run complete_resolved in v1 that (a) classes otherwise in v2; a group
      of a run stopped in v1 that completes at N = 32 and 64 and stops at N = 128; max|dM/dt_reg| t_end/M0 > DM_REG.
"""
import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_a4a5 as AA     # noqa: E402
import analyze_v2 as AV       # noqa: E402

RUNS = HERE.parent / 'runs'
TOL_T = 1e-11                  # |t_reg - t_cons| <= TOL_T dt (both written with 17 digits)
DM_REG = 1e-12                 # max|dM/dt_reg| t_end/M0 above this is reported
NREG, NBUD = 6, 22             # columns of reg.dat and of budget.dat with reg_on
RE_SOLVE = re.compile(r'^\s+step \(solve\)\s+(\S+)\s+(\S+)\s+\S+ %', re.M)
RE_STEPS = re.compile(r'^\s*# of steps advanced\s+(\d+)', re.M)
REF = {32: ('0b1', 'RJD'), 64: ('0b3', 'RJD')}


def table(run, name):
    a = AA.cat_table(run, name)
    if a is None:
        return None, 0
    if a.ndim == 1:
        a = a[None, :]
    return AA.dedup_t(a)


def check_b(run, cj):
    """(b) for one run: (pass, notes, record)."""
    n, dt = cj['nstep'], cj['dt']
    notes, rec = [], {}
    reg, nd_reg = table(run, 'reg.dat')
    bud = AA.cat_table(run, 'budget.dat')
    cons, nd_cons = table(run, 'conservation.dat')
    complete = AV.exit_of(run) == 'exit 0'
    rec.update(complete=complete, rows_reg=None if reg is None else int(reg.shape[0]), reg_rows_dropped=nd_reg,
               rows_budget=None if bud is None else int(bud.shape[0]), cons_rows_dropped=nd_cons)
    for name, a in (('reg.dat', reg), ('budget.dat', bud), ('conservation.dat', cons)):
        if a is None:
            notes.append('no %s' % name)
    if notes:
        return False, notes, rec
    if bud.ndim == 1:
        bud = bud[None, :]
    if reg.shape[1] != NREG:
        notes.append('reg.dat has %d columns, not %d' % (reg.shape[1], NREG))
    if bud.shape[1] != NBUD:
        notes.append('budget.dat has %d columns, not %d' % (bud.shape[1], NBUD))
    if complete:
        if reg.shape[0] != n:
            notes.append('reg.dat has %d rows, nstep = %d' % (reg.shape[0], n))
        if bud.shape[0] != n:
            notes.append('budget.dat has %d rows, nstep = %d' % (bud.shape[0], n))
    m = min(reg.shape[0], cons.shape[0])      # a complete run: reg.dat has nstep rows (above), conservation.dat n + 1
    if complete and cons.shape[0] < n:
        notes.append('conservation.dat has %d rows after dropping %d, fewer than nstep = %d'
                     % (cons.shape[0], nd_cons, n))
    if m > 0:
        dtm = float(np.abs(reg[:m, 0] - cons[:m, 0]).max())
        rec['t_mismatch_dt'] = dtm/dt
        if not dtm <= TOL_T*dt:
            i = int(np.argmax(np.abs(reg[:m, 0] - cons[:m, 0]) > TOL_T*dt))
            notes.append('t of reg.dat row %d is %r, conservation.dat %r' % (i + 1, reg[i, 0], cons[i, 0]))
    else:
        notes.append('no common rows of reg.dat and conservation.dat')
    return not notes, notes, rec


def reg_amounts(run, cj):
    """The regularization recorded without a pass or fail."""
    reg, _ = table(run, 'reg.dat')
    bud = AA.cat_table(run, 'budget.dat')
    r = {}
    if reg is not None and reg.shape[1] == NREG:
        on = np.flatnonzero(reg[:, 3] > 0)
        r.update(steps_nu_pos=int(on.size), nu_max_over_C2Delta=float(reg[:, 3].max()), frac_max=float(reg[:, 4].max()),
                 t_first_nu=float(reg[on[0], 0]) if on.size else None,
                 t_first_nu_TA=float(reg[on[0], 0]/cj['T_A']) if on.size else None,
                 dt_reg=float(reg[0, 2]))
    if bud is not None and bud.ndim == 2 and bud.shape[1] == NBUD:
        dt = bud[:, 1]
        r.update(I_reg_end=float(np.sum(bud[:, 20]*dt)/cj['E_dB0']), I_Mreg_end=float(np.sum(bud[:, 21]*dt)/cj['M0']),
                 dM_reg_bound=float(np.abs(bud[:, 21]).max()*cj['t_end']/cj['M0']),
                 I_resN_noreg_end=float(np.sum((bud[:, 9] - bud[:, 20])*dt)/cj['E_dB0']))
    return r


def step_time(run):
    """(sum over chunks of the rank maximum of 'step (solve)' [s], sum of '# of steps advanced'), or None."""
    tot, steps, found = 0.0, 0, False
    for d in AA.chunk_dirs(Path(run)):
        p = d / 'calliope.out.std'
        if not p.exists():
            continue
        s = p.read_text(errors='replace')
        a, b = RE_SOLVE.search(s), RE_STEPS.search(s)
        if a and b:
            tot += float(a.group(2))
            steps += int(b.group(1))
            found = True
    return (tot, steps) if found and steps > 0 else None


def e_series(run, cj):
    """t and e of conservation.dat (chunks concatenated, repeated rows dropped), or None."""
    cons, _ = table(run, 'conservation.dat')
    if cons is None or cons.shape[1] != 27:
        return None
    return dict(t=cons[:, 0], e=AV.AR.e_of(cons, cj['theta']))


def vs_v1(run, cj, v1, v1_case):
    """v2 against the v1 run v1 (a directory) of the same name."""
    r = dict(v1_status=AV.exit_of(v1) or 'missing')
    if v1_case is not None:
        r['v1_cls'] = v1_case['cls']
    s2, s1 = e_series(run, cj), e_series(v1, cj)
    if s1 is not None:
        r['v1_t_last_TA'] = float(s1['t'][-1]/cj['T_A'])
    if s2 is not None:
        r['v2_t_last_TA'] = float(s2['t'][-1]/cj['T_A'])
    if s1 is not None and s2 is not None:
        m = min(len(s1['t']), len(s2['t']))
        r.update(rows_common=int(m), t_mismatch_dt=float(np.abs(s1['t'][:m] - s2['t'][:m]).max()/cj['dt']),
                 max_de=float(np.abs(s1['e'][:m] - s2['e'][:m]).max()))
        r['comparable'] = r['t_mismatch_dt'] <= TOL_T
    t2, t1 = step_time(run), step_time(v1)
    if t2:
        r['step_s_v2'] = t2[0]/t2[1]
    if t1:
        r['step_s_v1'] = t1[0]/t1[1]
    if t2 and t1:
        r['step_ratio'] = r['step_s_v2']/r['step_s_v1']
    return r


def ref_of(reg, run, cj):
    """The copy's run for (c), or None if (c) does not apply (the group is the name before _N, as check_t5)."""
    if cj['f'] != 1 or cj['N'] not in REF:
        return None
    sub, cand = REF[cj['N']]
    return Path(reg) / sub / cand / ('%s_N%d_m1' % (run.name.rsplit('_N', 1)[0], cj['N']))


def load_json(p):
    p = Path(p)
    return json.loads(p.read_text()) if p.exists() else None


def flags_of(res):
    fl = []
    for x in res:
        if x['a_judged'] and x['v1'].get('v1_cls') == 'complete_resolved' and x['a_cls'] != 'complete_resolved':
            fl.append('%s: complete_resolved in v1, %s in v2' % (x['case'], x.get('a_cls')))
        b = x['reg'].get('dM_reg_bound')
        if b is not None and b > DM_REG:
            fl.append('%s: max|dM/dt_reg| t_end/M0 = %.3g > %.0e' % (x['case'], b, DM_REG))
    grp = {}
    for x in res:
        if x['f'] == 1:
            grp.setdefault((x['state'], x['A']), {})[x['N']] = x
    for (st, A), by in sorted(grp.items()):
        if not all(N in by for N in (32, 64, 128)):
            continue
        if any(by[N]['v1'].get('v1_status') == 'exit 0' for N in by):
            continue
        done = {N: by[N]['exit'] == 'exit 0' for N in by}
        if done[32] and done[64] and not done[128]:
            fl.append('%s A = %g: stopped in v1, completes at N = 32 and 64 and stops at N = 128 in v2' % (st, A))
    return fl


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--runs', default=str(RUNS / 'a6_v2'))
    ap.add_argument('--a6', default=str(RUNS / 'a6'))
    ap.add_argument('--a6-summary', default=None)
    ap.add_argument('--reg', default=str(RUNS / 'reg_20261204'))
    ap.add_argument('--out', default=None)
    ap.add_argument('--batch', type=int, choices=(1, 2))
    a = ap.parse_args(argv)
    root, a6 = Path(a.runs).resolve(), Path(a.a6).resolve()
    out = Path(a.out) if a.out else root / 'summary_v2.json'
    paths = AA.cases_of(root, '.')
    missing = []
    if a.batch:
        names = {Path(x).name for x in (root / ('cases_%d.txt' % a.batch)).read_text().split()}
        missing = sorted(names - {p.parent.name for p in paths})
        paths = [p for p in paths if p.parent.name in names]
    sa = load_json(root / 'summary.json')
    a_by = {c['case']: c for c in sa['cases']} if sa else {}
    s1 = load_json(a.a6_summary or a6 / 'summary.json')
    v1_by = {c['case']: c for c in s1['cases']} if s1 else {}
    res = []
    for p in paths:
        run = p.parent
        cj = json.loads(p.read_text())
        x = dict(case=run.name, state=cj['state'], A=cj['A'], N=cj['N'], f=cj['f'], exit=AV.exit_of(run))
        ca = a_by.get(run.name)
        x.update(a_judged=ca is not None, a_pass=bool(ca and ca['pass_']), a_cls=ca['cls'] if ca else None)
        x['b_pass'], x['b_notes'], x['b'] = check_b(run, cj)
        ref = ref_of(a.reg, run, cj)
        if ref is not None:
            c = AV.check_t5(run, ref)
            x['c'] = c
            x['c_pass'] = bool(c['pass_'])
        x['reg'] = reg_amounts(run, cj)
        x['v1'] = vs_v1(run, cj, a6 / run.name, v1_by.get(run.name))
        x['pass_'] = bool(x['a_pass'] and x['b_pass'] and x.get('c_pass', True))
        res.append(x)
        c = x.get('c', {})
        print('  %-20s %-4s a %-4s %-19s b %-4s c %-4s | v1 %-6s %s max|e2-e1| %s | nu>0 %s steps, I_reg %s, '
              'dM %s | step %s s (v1 %s s)%s'
              % (x['case'], 'PASS' if x['pass_'] else 'FAIL', 'PASS' if x['a_pass'] else ('FAIL' if x['a_judged'] else '-'),
                 x['a_cls'] or '-', 'PASS' if x['b_pass'] else 'FAIL',
                 ('PASS' if x['c_pass'] else 'FAIL') if 'c_pass' in x else '-',
                 x['v1'].get('v1_status', '-'), x['v1'].get('v1_cls', '-'),
                 '%.3e' % x['v1']['max_de'] if 'max_de' in x['v1'] else '-',
                 x['reg'].get('steps_nu_pos', '-'),
                 '%.4g' % x['reg']['I_reg_end'] if 'I_reg_end' in x['reg'] else '-',
                 '%.2g' % x['reg']['dM_reg_bound'] if 'dM_reg_bound' in x['reg'] else '-',
                 '%.4g' % x['v1']['step_s_v2'] if 'step_s_v2' in x['v1'] else '-',
                 '%.4g' % x['v1']['step_s_v1'] if 'step_s_v1' in x['v1'] else '-',
                 ('  [' + '; '.join(x['b_notes'] + c.get('notes', [])) + ']') if x['b_notes'] or c.get('notes') else ''),
              flush=True)
    for m in missing:
        print('  %-20s FAIL no case.json' % m)
    conv = []
    if sa:
        v1c = {(c['a'], c['b']): c for c in s1['convergence']} if s1 else {}
        for c in sa['convergence']:
            y = v1c.get((c['a'], c['b']))
            conv.append(dict(a=c['a'], b=c['b'], kind=c['kind'], max_de_v2=c['max_de'], complete_v2=c['complete'],
                             max_de_v1=y['max_de'] if y else None, complete_v1=y['complete'] if y else None))
    fl = flags_of(res)
    npass = sum(x['pass_'] for x in res)
    s = dict(criteria=dict(TOL_T=TOL_T, DM_REG=DM_REG, TOL_E=AV.AR.TOL_E, W_CUT=AV.AR.W_CUT, TOL_T_C=AV.AR.TOL_T),
             runs=str(root), a6=str(a6), reg=str(Path(a.reg).resolve()), batch=a.batch, summary_a6_v2=bool(sa),
             summary_a6_v1=bool(s1), cases=res, missing=missing, convergence=conv, flags=fl, n_cases=len(res),
             n_pass=npass, n_c=sum('c_pass' in x for x in res), n_c_pass=sum(x.get('c_pass', False) for x in res))
    out.write_text(json.dumps(s, indent=1, default=float))
    for c in conv:
        print('  record  %-20s %-20s max|de| v2 %s v1 %s'
              % (c['a'], c['b'], '%.3e' % c['max_de_v2'],
                 '%.3e' % c['max_de_v1'] if c['max_de_v1'] is not None else '-'))
    for f in fl:
        print('  flag    ' + f)
    print('%d of %d runs pass (a), (b) and (c); (c) %d of %d%s%s'
          % (npass, len(res), s['n_c_pass'], s['n_c'], ', %d missing' % len(missing) if missing else '',
             '' if sa else '; no summary.json of analyze_a6.py, (a) not judged'))
    return 0 if res and npass == len(res) and not missing else 1


if __name__ == '__main__':
    sys.exit(main())
