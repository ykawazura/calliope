#!/usr/bin/env python3
"""Tables of the sigma0 = 1, 10, 100 runs of A6 (v1) side by side, as tests/SRMHD_COMP_ISOTH/README.md
(#### σ0 = 1、100（v1）) lists them: the runs of the same (state, A, N, f), the values from the summary.json
that analyze_a6.py wrote for each sigma0. No pass or fail is given here.

    python3 compare_sigma0.py [--s1 FILE] [--s10 FILE] [--s100 FILE] [--json FILE]
        (defaults tests/SRMHD_COMP_ISOTH/runs/a6_s1/summary.json, runs/a6/summary.json, runs/a6_s100/summary.json;
        a missing file gives '-' in its column)

Only the runs with A = 0.1, 0.3 are compared (sigma0 = 10 also has A = 1, 2, which sigma0 = 1, 100 did not run).
The maxima, minima and end values of summary.json include the last row of conservation.dat. For a stopped run that
row is the state just before the stop (after step S - 2 or S - 1), where W, 1/rho and e jump, so for a stopped run
the table gives instead the values over the rows without the last one, from series_a6.npz next to summary.json, and
marks them with '*' (as the table of the stopped runs of sigma0 = 10 in the README). The layer ratio is over the
out3d records and is taken from summary.json for every run. The convergence column gives max_t|e_1 - e_2| of
summary.json and, for a pair with a stopped run, the value without the last row compared in parentheses.
"""
import argparse
import json
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
RUNS = REPO / 'tests/SRMHD_COMP_ISOTH/runs'
SIGMAS = (1, 10, 100)
AS = (0.1, 0.3)

# (key of a case in summary.json, label, format, series of series_a6.npz and its reduction without the last row
# for a stopped run; None keeps the summary value)
ITEMS = [('M_s_max', 'M_s の最大', '%.4g', 'M_s', 'max'), ('M_f_max', 'M_f の最大', '%.4g', 'M_f', 'max'),
         ('v_rms_max', 'v_rms の最大', '%.4g', 'v_rms', 'max'), ('rho_min_min', 'ρ の最小', '%.3g', 'rho_min', 'min'),
         ('rho_max_max', 'ρ の最大', '%.4g', 'rho_max', 'max'), ('W_max_max', 'W の最大', '%.5g', 'W_max', 'max'),
         ('nit_max_max', '回復の反復数の最大', '%d', 'nit_max', 'max'), ('e_end', 'e の終わり', '%.6g', 'e', 'end'),
         ('I_qW_end', '熱浴の累積/E_dB0', '%.4g', 'I_qW', 'end'), ('I_diss_end', '散逸の累積/E_dB0', '%.4g', 'I_diss', 'end'),
         ('layer_max', '層の比の最大', '%.3g', None, None)]


def load(path):
    p = Path(path)
    if not p.exists():
        return None
    s = json.load(open(p))
    z = np.load(p.with_name('series_a6.npz'))
    cases = {(c['state'], c['A'], c['N'], c['f']): c for c in s['cases'] if c['A'] in AS}
    ser = {c['case']: {k: z[c['case'] + '/' + k] for k in ('t', 'e', 'M_s', 'M_f', 'v_rms', 'rho_min', 'rho_max',
                                                            'W_max', 'nit_max', 'I_qW', 'I_diss')}
           for c in cases.values()}
    return dict(path=str(p), n_pass=s['n_pass'], n_cases=s['n_cases'], cases=cases, ser=ser,
                conv={(c['a'], c['b']): c for c in s['convergence']})


def stopped(c):
    return c['cls'] == 'stopped'


def without_last(d, c, name, how):
    """The value of a stopped run over the rows of conservation.dat without the last one."""
    x = d['ser'][c['case']][name][:-1]
    return x.max() if how == 'max' else x.min() if how == 'min' else x[-1]


def de_rows(d, a, b):
    """max_t|e_a - e_b| over the rows of a that b has every 2 rows (as analyze_a6.compare), with and without the
    last row compared."""
    ea, eb = d['ser'][a]['e'], d['ser'][b]['e'][::2]
    n = min(len(ea), len(eb))
    de = np.abs(ea[:n] - eb[:n])
    return de.max(), (de[:-1].max() if n > 1 else None)


def stop_text(c):
    if c['cls'] != 'stopped':
        return c['cls']
    sp = c.get('stop', {})
    return 'stopped %.4g T_A (step %s, stage %s, %s)' % (c['t_last_TA'], sp.get('step'), sp.get('stage'),
                                                         sp.get('cause'))


def keys(data):
    ks = set()
    for d in data.values():
        if d is not None:
            ks |= set(d['cases'])
    return sorted(ks)


def name(k):
    return '%s_A%s_N%d_f%d' % k


def cell(d, k, f):
    if d is None or k not in d['cases']:
        return '-'
    v = f(d['cases'][k])
    return '-' if v is None else v


def fmt_val(d, key, fmt, name, how):
    def f(c):
        if name is not None and stopped(c):
            return fmt % without_last(d, c, name, how) + '*'
        v = c.get(key)
        return None if v is None else fmt % v
    return f


def tables(data):
    ks = keys(data)
    head = '| run | ' + ' | '.join('σ0 = %d' % s for s in SIGMAS) + ' |\n|---|' + '---|'*len(SIGMAS)
    out = []
    out.append('### 分類と停止\n\n' + head)
    for k in ks:
        out.append('| %s | %s |' % (name(k), ' | '.join(cell(data[s], k, stop_text) for s in SIGMAS)))
    for key, label, fmt, sname, how in ITEMS:
        out.append('\n### %s\n\n%s' % (label, head))
        for k in ks:
            out.append('| %s | %s |' % (name(k), ' | '.join(
                cell(data[s], k, fmt_val(data[s], key, fmt, sname, how)) for s in SIGMAS)))
    out.append('\n### 衝撃波の候補（t/T_A）\n\n' + head)
    for k in ks:
        out.append('| %s | %s |' % (name(k), ' | '.join(
            cell(data[s], k, lambda c: ' '.join('%.2f' % t for t in c.get('shock_candidates_TA', [])) or 'なし')
            for s in SIGMAS)))
    out.append('\n### 収束の max_t|e_1 − e_2|\n\n' + head)
    pairs = []
    for (st, A, N, f) in ks:
        if f == 1 and (st, A, 2*N, 1) in ks:
            pairs.append(((st, A, N, 1), (st, A, 2*N, 1)))
        if f == 1 and (st, A, N, 2) in ks:
            pairs.append(((st, A, N, 1), (st, A, N, 2)))
    for a, b in pairs:
        row = []
        for s in SIGMAS:
            d = data[s]
            c = None if d is None else d['conv'].get((name(a), name(b)))
            if c is None:
                row.append('-')
                continue
            m, m1 = de_rows(d, name(a), name(b))
            if abs(m - c['max_de']) > 1e-12*max(1.0, m):
                raise SystemExit('%s %s: max|de| %.17g of series_a6.npz differs from %.17g of summary.json'
                                 % (name(a), name(b), m, c['max_de']))
            row.append('%.4g%s (to %.4g T_A%s)' % (
                c['max_de'], '' if all(c['complete']) or m1 is None else ' (%.4g)' % m1,
                c['t_end']/d['cases'][a]['t_last']*d['cases'][a]['t_last_TA'],
                '' if all(c['complete']) else ', stopped'))
        out.append('| %s / %s | %s |' % (name(a), name(b), ' | '.join(row)))
    return '\n'.join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--s1', default=str(RUNS / 'a6_s1/summary.json'))
    ap.add_argument('--s10', default=str(RUNS / 'a6/summary.json'))
    ap.add_argument('--s100', default=str(RUNS / 'a6_s100/summary.json'))
    ap.add_argument('--json')
    a = ap.parse_args()
    data = {1: load(a.s1), 10: load(a.s10), 100: load(a.s100)}
    for s in SIGMAS:
        d = data[s]
        print('sigma0 = %d: %s' % (s, 'missing' if d is None else '%s (%d of %d pass; %d runs with A = 0.1, 0.3)'
                                   % (d['path'], d['n_pass'], d['n_cases'], len(d['cases']))))
    print()
    print(tables(data))
    if a.json:
        json.dump({str(s): (None if d is None else dict(path=d['path'], cases={name(k): v for k, v in d['cases'].items()}))
                   for s, d in data.items()}, open(a.json, 'w'), indent=1)


if __name__ == '__main__':
    main()
