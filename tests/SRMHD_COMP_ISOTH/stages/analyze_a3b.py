#!/usr/bin/env python3
"""Checks of A3b and A3c of SRMHD_COMP_ISOTH. The criteria are in tests/SRMHD_COMP_ISOTH/README.md (written before
the runs).

    python3 analyze_a3b.py [--runs DIR] [--out FILE]    (default tests/SRMHD_COMP_ISOTH/runs/a3b, DIR/summary.json)

A3b(i) (a3b_short) and A3c (a3c): analyze_a1a3.check_a3, the criteria of A3. In A3c prediction.json holds
ref_state (the reduced ODE with the damping at dt(4 n0)/8), which replaces the exact wave in the error e.
A3b(ii) (a3b_rate): the common checks of analyze_a1a3.run_checks (exit 0, no failure files, final time, cfl.dat),
conservation.dat with nstep + 1 rows, and the least-squares slope gamma_meas of ln(rho_max - rho_min) (columns 19
and 18) against t (column 1) over the rows with rho_max - rho_min in WINDOW. PASS if the window holds at least
MIN_ROWS rows and |gamma_meas/gamma_pred - 1| <= TOL_RATE (gamma_pred: the discrete step map of cutoff.py, in
case.json). Recorded only: the slope of the linear prediction of the spread (prediction.json, fitted the same way),
gamma_pred/gamma_sd - 1, and gamma_pred(N = 64)/gamma_pred(N = 32).
Exit 0 if every run passes.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
import analyze_a1a3 as A    # noqa: E402

WINDOW = (1e-8, 1e-5)   # A3b(ii): rho_max - rho_min of the fit (seed 1e-10, end 1e-4)
TOL_RATE = 0.01         # A3b(ii): |gamma_meas/gamma_pred - 1|
MIN_ROWS = 20           # A3b(ii): rows in the window


def fit_rate(t, spread, window=WINDOW):
    """(slope of ln(spread) against t over the rows with spread in window, number of those rows)."""
    t, spread = np.asarray(t, dtype=float), np.asarray(spread, dtype=float)
    sel = (spread >= window[0]) & (spread <= window[1])
    nsel = int(sel.sum())
    if nsel < 2:
        return float('nan'), nsel
    return float(np.polyfit(t[sel], np.log(spread[sel]), 1)[0]), nsel


def check_rate(run, cj):
    ok, notes, d = A.run_checks(run, cj)
    n, dt = cj['nstep'], cj['dt']
    pr = A.load(run / 'prediction.json')
    res = dict(case=cj['case'], N=cj['N'], pass_=False, notes=notes, gamma_pred=cj['gamma_pred'],
               gamma_sd=cj['gamma_sd'], rel_sd=cj['gamma_pred']/cj['gamma_sd'] - 1, omega_lab=cj['omega_lab'],
               gamma_fit_pred=fit_rate(dt*np.arange(n + 1), pr['spread'])[0])
    if d is None:
        return res
    cons = d['conservation.dat']
    if cons is None or cons.shape != (n + 1, 27):
        notes.append('conservation.dat: shape %s' % (None if cons is None else cons.shape,))
        return res
    spread = cons[:, 18] - cons[:, 17]
    gm, nsel = fit_rate(cons[:, 0], spread)
    rel = gm/cj['gamma_pred'] - 1
    res.update(gamma_meas=gm, rel=rel, rows=nsel, spread0=float(spread[0]), spread_end=float(spread[-1]),
               nit_max=d['nit_max'])
    if not nsel >= MIN_ROWS:
        ok = False
        notes.append('%d rows in the window' % nsel)
    if not abs(rel) <= TOL_RATE:
        ok = False
        notes.append('gamma_meas/gamma_pred - 1 = %.4g' % rel)
    res['pass_'] = ok
    return res


def a3_line(tag, r):
    return '%s %-22s %s  e %s  ratio %s  d %.1e  hel %.1e  resN %.1e  qW %.1e  P %.1e  E %.1e %s' % (
        tag, r['case'], 'PASS' if r['pass_'] else 'FAIL',
        ' '.join('%.1e' % x.get('e', np.nan) for x in r['runs']),
        ' '.join('%.3f%s' % (x, '' if c else '*') for x, c in zip(r.get('ratio', []), r.get('ratio_checked', []))),
        *(max(x.get(k, np.nan) for x in r['runs']) for k in ('d', 'helical', 'resN', 'qW', 'dP', 'dE')),
        '; '.join(r['notes'] + sum((x['notes'] for x in r['runs']), [])))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--runs', default=str(REPO / 'tests/SRMHD_COMP_ISOTH/runs/a3b'))
    ap.add_argument('--out', default=None)
    args = ap.parse_args()
    root = Path(args.runs).resolve()
    out = dict(a3b_short=[], a3b_rate=[], a3c=[])
    for grp, tag in (('a3b_short', 'A3b(i)'), ('a3c', 'A3c')):
        if not (root / grp).is_dir():
            continue
        for case in sorted((root / grp).iterdir()):
            cjs = {k: A.load(case / k / 'case.json') for k in ('n1', 'n2', 'n4')}
            r = A.check_a3(case, cjs)
            out[grp].append(r)
            print(a3_line(tag, r))
    if (root / 'a3b_rate').is_dir():
        for run in sorted((root / 'a3b_rate').iterdir()):
            r = check_rate(run, A.load(run / 'case.json'))
            out['a3b_rate'].append(r)
            print('A3b(ii) %-26s %s  gamma_meas %.6f  pred %.6f  rel %+.2e  rows %s  (linear prediction %+.2e, '
                  'pred/sd - 1 %+.1e) %s' % (
                      r['case'], 'PASS' if r['pass_'] else 'FAIL', r.get('gamma_meas', np.nan), r['gamma_pred'],
                      r.get('rel', np.nan), r.get('rows', '-'), r['gamma_fit_pred']/r['gamma_pred'] - 1,
                      r['rel_sd'], '; '.join(r['notes'])))
        byname = {r['case']: r for r in out['a3b_rate']}
        for name, r in sorted(byname.items()):
            if name.endswith('_N32') and name[:-3] + 'N64' in byname:
                print('  %s: gamma_pred(N = 64)/gamma_pred(N = 32) = %.4f' % (
                    name[:-4], byname[name[:-3] + 'N64']['gamma_pred']/r['gamma_pred']))
    npass = {t: sum(r['pass_'] for r in out[t]) for t in out}
    for t in out:
        print('%s: %d/%d PASS' % (t, npass[t], len(out[t])))
    (Path(args.out) if args.out else root / 'summary.json').write_text(json.dumps(out, indent=1))
    sys.exit(0 if all(out[t] and npass[t] == len(out[t]) for t in out) else 1)


if __name__ == '__main__':
    main()
