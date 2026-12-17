#!/usr/bin/env python3
"""Dry test of analyze_stop_a6.py on fabricated diagnostics (no out3d, no run):
  crossings and (d)  W_max = exp(g n) (growth per step) in both runs of a pair gives r = 1 (per_step); W_max =
                     exp(g t) with dt(f = 2) = dt(f = 1)/2 gives r = 2 (per_time); thresholds exceeded at the first
                     row are left out; a pair of thresholds crossed at the same step of f = 1 has no ratio;
  classes            grid_class and d_class at their bounds;
  rules              rule_table against diag_stop_a6.rules, record by record, with one focus of each rule;
  run_summary        the flags string, the first t of each rule, the (b) factor and the last judged record of a
                     fabricated run of 3 records (the middle one not judged);
  grid               records of the same number, the ratio of J_rho and a record left out for |t_N - t_2N| >= dt.
    python3 test_analyze_stop_a6.py     (exit 0 if every check passes)
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_stop_a6 as A    # noqa: E402
import diag_stop_a6 as D       # noqa: E402

FAILS = []


def check(name, ok, info=''):
    print('%-4s %s %s' % ('ok' if ok else 'FAIL', name, info))
    if not ok:
        FAILS.append(name)


def cons_of(W, dt):
    c = np.zeros((len(W), 24))
    c[:, 0] = np.arange(len(W))*dt
    c[:, A.W_COL] = W
    return c


def test_d():
    dt = 0.01
    n = np.arange(200)
    c = A.crossings(cons_of(1.5*np.exp(0.05*n), dt), dt)
    exp = {thr: int(np.nonzero(1.5*np.exp(0.05*n) > thr)[0][0]) for thr in A.THR if 1.5*np.exp(0.05*199) > thr}
    check('crossings per step', c == exp, str(c))
    c0 = A.crossings(cons_of(3.0*np.exp(0.05*n), dt), dt)
    check('threshold of the first row left out', 2.0 not in c0 and 5.0 in c0)

    def run(f, W, dtf):
        return dict(cj=dict(state='cold', A=1.0, N=64, f=f, dt=dtf), cons=cons_of(W, dtf), meta=dict(S=len(W)))
    g = 0.05
    dat = {'a': run(1, 1.5*np.exp(g*np.arange(600)), dt), 'b': run(2, 1.5*np.exp(g*np.arange(600)), dt/2)}
    p = [x for x in A.pairs_d(dat) if x['state'] == 'cold' and x['A'] == 1.0][0]
    rs = [x['ratio'] for x in p['rows'] if x['ratio'] is not None]
    check('per step: r near 1', len(rs) >= 5 and all(x['cls'] in ('per_step', None) for x in p['rows'])
          and p['counts']['per_step'] >= 5, str([round(x, 3) for x in rs]))
    dat = {'a': run(1, 1.5*np.exp(g*np.arange(600)), dt), 'b': run(2, 1.5*np.exp(g/2*np.arange(1200)), dt/2)}
    p = [x for x in A.pairs_d(dat) if x['state'] == 'cold' and x['A'] == 1.0][0]
    rs = [x['ratio'] for x in p['rows'] if x['ratio'] is not None]
    check('per time: r near 2', len(rs) >= 5 and p['counts']['per_time'] >= 5 and p['counts']['per_step'] == 0,
          str([round(x, 3) for x in rs]))
    W = np.array([1.5, 1.8, 30.0, 40.0, 60.0, 120.0])
    dat = {'a': run(1, W, dt), 'b': run(2, W, dt/2)}
    p = [x for x in A.pairs_d(dat) if x['state'] == 'cold' and x['A'] == 1.0][0]
    r0 = [x for x in p['rows'] if x['lo'] == 2.0 and x['hi'] == 5.0]
    check('same step of f = 1: no ratio', len(r0) == 1 and r0[0]['dn1'] == 0 and r0[0]['ratio'] is None
          and r0[0]['cls'] is None and p['counts']['none'] >= 1)
    check('missing pair reported', any('missing' in x for x in A.pairs_d(dat)))


def test_classes():
    check('grid_class bounds', [A.grid_class(x) for x in (0.6, 0.6000001, 0.8999999, 0.9, float('nan'))]
          == ['resolved', 'undecided', 'undecided', 'grid', None])
    lo, hi = 2**-0.25, 2**0.25
    check('d_class bounds', [A.d_class(x) for x in (lo*1.0000001, hi*0.9999999, hi*1.001, 2*lo*1.0000001,
                                                   2*hi*0.9999999, 2*hi*1.001, None, 0.0)]
          == ['per_step', 'per_step', 'undecided', 'per_time', 'per_time', 'undecided', None, None])


def fabricated():
    """3 records, 5 foci (DYN and rep0); record 1 is not judged. Focus 0 meets (a), 1 (b) with the D factor, 2 (c),
    3 none, 4 (rep0) meets (b0) only at record 2."""
    nrec, nf = 3, len(D.DYN) + 1
    J = np.full((nrec, nf, 3, 3), 0.2)
    NX = np.zeros((nrec, nf, 3), int)
    HP = np.zeros((nrec, nf, 3))
    RAT = np.zeros((nrec, nf))
    pv = np.ones((nrec, nf, len(D.PV)))
    DEV = np.zeros((nrec, nf, 2))
    J[:, 0, 1, 0], RAT[:, 0] = 1.5, 0.8                       # (a) on the y axis
    pv[:, 1, 2], DEV[:, 1] = 1e-3, [-2.0, 0.5]                # (b), factor D
    NX[:, 2, 2], HP[:, 2, 0] = 4, 0.1                         # (c)
    pv[2, 4, 2], J[2, 4, 0, 0] = 5e-3, 1.2                    # (b0) only at record 2 (J_rho >= 1)
    judged = np.array([True, False, True])
    t = np.array([0.0, 0.5, 1.0])
    meta = dict(case='x', cause='recovery', S=150, stage=2, n_points=3, nclus=1, clus_sizes=[3], reps=[[1, 2, 3]],
                i_start=None, rp_stop=None)
    return dict(J=J, NX=NX, HP=HP, RAT=RAT, pv=pv, DEV=DEV, judged=judged, t=t, n=np.array([0, 50, 100]),
                idx=np.zeros((nrec, nf, 3), int), glob=np.ones((nrec, len(D.GLOB))), meta=meta,
                cj=dict(state='cold', A=1.0, N=64, f=1, dt=0.01, T_A=2.0))


def test_rules():
    o = fabricated()
    flags, rd = A.rule_table(o)
    ok = flags[1].tolist() == [-1]*flags.shape[1]
    for i in (0, 2):
        for j in range(flags.shape[1]):
            r = D.rules(o['J'][i, j], o['NX'][i, j], o['HP'][i, j], o['RAT'][i, j], o['pv'][i, j, 2])
            ok &= flags[i, j] == sum(A.FLAG[k] for k in A.RULES if r[k])
    check('rule_table = diag_stop_a6.rules', bool(ok), str(flags.tolist()))
    check('one rule per fabricated focus', flags[0].tolist() == [1, 2 | 4, 8, 0, 0] and flags[2, 4] == 2,
          str(flags.tolist()))
    s = A.run_summary(o)
    fo = s['foci']
    check('flags string', fo['W_max']['flags'] == '1.1' and fo['rho_min']['flags'] == '6.6'
          and fo['rep0']['flags'] == '0.2', str({k: v['flags'] for k, v in fo.items()}))
    check('first t/T_A', fo['W_max']['first_t_TA']['a'] == 0.0 and fo['rep0']['first_t_TA']['b0'] == 0.5
          and fo['rep0']['first_t_TA']['b'] is None and s['rep_first_t_TA']['b0'] == 0.5
          and s['any_first_t_TA']['c'] == 0.0)
    check('(b) factor', fo['rho_min']['b_factor_first']['factor'] == 'D' and fo['rho_min']['last']['factor'] == 'D')
    check('last judged record', s['i_last'] == 2 and s['n_last'] == 100 and s['njudged'] == 2
          and fo['W_max']['last']['J_axis'] == 1 and fo['rep0']['last']['rules']['b0']
          and not fo['rep0']['last']['rules']['b'])
    check('summary is JSON', len(json.dumps(s)) > 0)
    check('t_stop', math.isclose(s['t_stop_TA'], 149*0.01/2.0))


def test_grid():
    def run(N, dt, Jv, t):
        o = fabricated()
        o['cj'] = dict(state='hot', A=2.0, N=N, f=1, dt=dt, T_A=2.0)
        o['judged'] = np.array([True, True, True])
        o['t'] = np.array(t)
        o['J'][:, 0, :, 0] = Jv
        o['J'][:, 1, :, 0] = 2*Jv
        return o
    dat = {'32': run(32, 0.02, 1.0, [0.0, 0.5, 1.0]), '64': run(64, 0.01, 0.5, [0.0, 0.515, 1.0]),
           '128': run(128, 0.005, 0.5, [0.0, 0.5, 1.0])}
    g = A.grid(dat)
    a = [x for x in g if x['N'] == 32][0]
    b = [x for x in g if x['N'] == 64][0]
    check('grid pairs', len(g) == 2 and a['N2'] == 64 and b['N2'] == 128)
    check('ratio 0.5 resolved', a['n_common'] == 3 and a['counts']['W_max']['resolved'] == 3
          and a['last']['rho_min']['ratio'] == 0.5)
    check('ratio 1 grid; t mismatch left out', b['n_common'] == 2 and b['n_bad_t'] == 1
          and b['counts']['W_max']['grid'] == 2, '%d %d' % (b['n_common'], b['n_bad_t']))


def main():
    test_d()
    test_classes()
    test_rules()
    test_grid()
    print('%d failed' % len(FAILS))
    return 1 if FAILS else 0


if __name__ == '__main__':
    sys.exit(main())
