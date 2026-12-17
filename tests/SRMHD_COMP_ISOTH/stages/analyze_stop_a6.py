#!/usr/bin/env python3
"""Rules of the stop diagnosis of A6 (tests/SRMHD_COMP_ISOTH/README.md, #### 停止の原因の切り分け) applied to
RUN/diag_stop_a6.npz of the stopped reruns (written on TSUBAME by diag_stop_a6.py). Only numpy is needed;
diag_stop_a6 is imported for the rules and the constants, so the rules are those tested by test_diag_stop_a6.py.

    python3 analyze_stop_a6.py [--runs DIR] [--out FILE]
        (default tests/SRMHD_COMP_ISOTH/runs/a6_rerun, the runs of DIR/cases.txt, and DIR/stop_diag.json)

Per run:
  rules    diag_stop_a6.rules at every judged record and focus (the DYN foci W_max, rho_min, D_min, divv_min, then
           the representatives rep0, rep1, ... of the clusters of failure points): the flags of each record as one
           hex digit (a = 1, b0 = 2, b = 4, c = 8; '.' for a record that is not judged), the first t of each rule
           per focus, and the indicators at the last judged record. For (b) the main factor is D if
           |dev ln D| >= |dev ln W| (DEV), else W.
  replay   the stop of the map against that of the code (overlap of the points), the checks of the replay (max of
           rp_rel per column of check_stop_a6.COLS over the rows with a row of the code, max of rp_rec_err), the
           grid max W, min D, min rho at every logged stage, the logged stage of the largest ratio of max W to that
           of the stage before, and RV at the representatives and the argmax W cell at the last logged stage.
Across runs:
  grid     per (state, A), the f = 1 runs of N = 32, 64, 128, and per pair (N, 2N) the records of the same number
           judged in both with |t_N - t_2N| < max(dt_N, dt_2N): J_rho (max over the 3 axes) and HP_lnD of the
           moving foci W_max and rho_min, and the ratio J_rho(2N)/J_rho(N): resolved if <= R_RES, grid if
           >= R_GRID, else undecided.
  (d)      the pairs f = 1, 2 of N = 64 (cold A0.3, cold A1, hot A1): per threshold of THR (1, 2, 5 sequence from
           2), the first row of conservation.dat (the copy cons of the npz) with W_max (column 22, index 21) above
           it, n = rint(t/dt) of that row, and for adjacent thresholds crossed in both runs (thresholds exceeded at
           the first row left out) dn = n(upper) - n(lower) and r = dn(f = 2)/dn(f = 1): per_step if
           |log2 r| <= TOL_D, per_time if |log2 r - 1| <= TOL_D, else undecided; no r if dn(f = 1) = 0.
Nothing here passes or fails; the exit code is 1 only if a run of cases.txt has no diag_stop_a6.npz.
"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import diag_stop_a6 as D       # noqa: E402

REPO = HERE.parents[2]
RUNS = REPO / 'tests/SRMHD_COMP_ISOTH/runs/a6_rerun'
FLAG = dict(a=1, b0=2, b=4, c=8)
RULES = tuple(FLAG)
W_COL = 21
THR = tuple(m*10.0**e for e in range(0, 12) for m in (1, 2, 5) if m*10.0**e >= 2)
TOL_D = 0.25
PAIRS = (('cold', 0.3), ('cold', 1.0), ('hot', 1.0))
GRID_FOCI = ('W_max', 'rho_min')


def jf(x):
    """JSON value of a number: None for nan and inf."""
    x = float(x)
    return x if math.isfinite(x) else None


def load(run):
    z = np.load(run / 'diag_stop_a6.npz')
    o = {k: z[k] for k in z.files}
    o['meta'] = json.loads(str(o['meta']))
    o['cj'] = json.load(open(run / 'case.json'))
    return o


def labels(o):
    return list(D.DYN) + ['rep%d' % q for q in range(len(o['meta']['reps']))]


def rule_table(o):
    """flags[i, j] (int, -1 if not judged) and the rule dicts of the judged records."""
    nrec, nf = o['pv'].shape[:2]
    flags = np.full((nrec, nf), -1, int)
    rd = {}
    for i in np.nonzero(o['judged'])[0]:
        for j in range(nf):
            r = D.rules(o['J'][i, j], o['NX'][i, j], o['HP'][i, j], o['RAT'][i, j], o['pv'][i, j, 2])
            flags[i, j] = sum(FLAG[k] for k in RULES if r[k])
            rd[i, j] = r
    return flags, rd


def factor(dev):
    return 'D' if abs(dev[0]) >= abs(dev[1]) else 'W'


def run_summary(o):
    m, cj = o['meta'], o['cj']
    TA, dt, S = cj['T_A'], cj['dt'], m['S']
    lab = labels(o)
    flags, rd = rule_table(o)
    t = o['t']
    jud = np.nonzero(o['judged'])[0]
    il = int(jud[-1]) if len(jud) else None
    foci = {}
    for j, name in enumerate(lab):
        first, nrules = {}, {}
        for k in RULES:
            hit = [i for i in jud if flags[i, j] & FLAG[k]]
            first[k] = jf(t[hit[0]]/TA) if hit else None
            nrules[k] = len(hit)
        f = dict(flags=''.join('.' if x < 0 else '%x' % x for x in flags[:, j]), first_t_TA=first, n_records=nrules)
        hb = [i for i in jud if flags[i, j] & FLAG['b']]
        if hb:
            f['b_factor_first'] = dict(factor=factor(o['DEV'][hb[0], j]), dev_lnD=jf(o['DEV'][hb[0], j, 0]),
                                       dev_lnW=jf(o['DEV'][hb[0], j, 1]))
        if il is not None:
            r = rd[il, j]
            f['last'] = dict(cell=[int(x) for x in o['idx'][il, j]],
                             pv={q: jf(o['pv'][il, j, k]) for k, q in enumerate(D.PV)},
                             J_axis=r['axis'], J={q: jf(o['J'][il, j, r['axis'], k]) for k, q in enumerate(D.JQ)},
                             NX=[int(x) for x in o['NX'][il, j]], HP={q: jf(o['HP'][il, j, k]) for k, q in enumerate(D.HP)},
                             ratio=jf(o['RAT'][il, j]), dev=[jf(x) for x in o['DEV'][il, j]],
                             rules={k: r[k] for k in RULES}, factor=factor(o['DEV'][il, j]))
        foci[name] = f
    s = dict(case=m['case'], state=cj['state'], A=cj['A'], N=cj['N'], f=cj['f'], dt=dt, T_A=TA, cause=m['cause'],
             S=S, stage=m['stage'], t_stop_TA=(S - 1)*dt/TA, n_points=m['n_points'], nclus=m['nclus'],
             clus_sizes=m['clus_sizes'], reps=m['reps'], nrec=int(len(t)), njudged=int(len(jud)),
             i_last=il, n_last=int(o['n'][il]) if il is not None else None,
             t_last_TA=jf(t[il]/TA) if il is not None else None, foci=foci,
             glob_last={q: jf(o['glob'][il, k]) for k, q in enumerate(D.GLOB)} if il is not None else None)
    rep_first = {k: min([foci[x]['first_t_TA'][k] for x in lab if x.startswith('rep')
                         and foci[x]['first_t_TA'][k] is not None], default=None) for k in RULES}
    all_first = {k: min([foci[x]['first_t_TA'][k] for x in lab if foci[x]['first_t_TA'][k] is not None],
                        default=None) for k in RULES}
    s.update(rep_first_t_TA=rep_first, any_first_t_TA=all_first)
    s['replay'] = replay_summary(o, lab)
    return s


def replay_summary(o, lab):
    m = o['meta']
    if m.get('i_start') is None:
        return None
    st, sg, ok = o['rp_step'], o['rp_stage'], o['rp_ok']
    g = o['rp_glob']
    W = g[:, 0]
    rat = np.full(len(W), np.nan)
    rat[1:] = W[1:]/W[:-1]
    jmax = int(np.nanargmax(rat)) if np.any(np.isfinite(rat)) else None
    rel = o['rp_rel']
    has = np.all(np.isfinite(rel), axis=1)
    cols = list(m['COLS'])
    last = int(np.nonzero(ok)[0][-1]) if np.any(ok) else None
    rv = None
    if last is not None:
        names = [x for x in lab if x.startswith('rep')] + ['W_argmax']
        rv = {nm: dict(cell=[int(x) for x in o['rp_cells'][last, k]],
                       vals={q: jf(o['rp_vals'][last, k, i]) for i, q in enumerate(D.RV)})
              for k, nm in enumerate(names)}
    out = dict(n_start=m['n_start'], t_start=jf(o['t'][m['i_start']]), stop=m['rp_stop'],
               fail_kind=m.get('rp_fail_kind'), overlap=m.get('rp_overlap'),
               same_stop=bool(m['rp_stop'] is not None and m['rp_stop']['step'] == m['S']
                              and m['rp_stop']['stage'] == m['stage']),
               n_rows_compared=int(has.sum()),
               max_rel={c: jf(rel[has, k].max()) if has.any() else None for k, c in enumerate(cols)},
               rec_n=[int(x) for x in o['rp_rec_n']],
               max_rec_err=jf(o['rp_rec_err'].max()) if o['rp_rec_err'].size else None,
               stages=dict(step=[int(x) for x in st], stage=[int(x) for x in sg], ok=[bool(x) for x in ok],
                           W_max=[jf(x) for x in W], D_min=[jf(x) for x in g[:, 1]], rho_min=[jf(x) for x in g[:, 2]]),
               jump=dict(step=int(st[jmax]), stage=int(sg[jmax]), ratio=jf(rat[jmax]), W_before=jf(W[jmax - 1]),
                         W=jf(W[jmax])) if jmax is not None else None,
               last_stage=dict(step=int(st[last]), stage=int(sg[last])) if last is not None else None, rv=rv)
    if 'rp_fail_vals' in o:
        fv = o['rp_fail_vals']
        out['fail'] = dict(n=int(len(fv)), col0_min=jf(np.nanmin(fv[:, 0])) if len(fv) else None,
                           col0_max=jf(np.nanmax(fv[:, 0])) if len(fv) else None,
                           W_max=jf(np.nanmax(fv[:, 3])) if len(fv) and np.any(np.isfinite(fv[:, 3])) else None)
    return out


def grid_class(r):
    if not math.isfinite(r):
        return None
    return 'resolved' if r <= D.R_RES else 'grid' if r >= D.R_GRID else 'undecided'


def grid(dat):
    out = []
    for (state, A) in sorted({(o['cj']['state'], o['cj']['A']) for o in dat.values()}):
        runs = {o['cj']['N']: o for o in dat.values()
                if o['cj']['state'] == state and o['cj']['A'] == A and o['cj']['f'] == 1}
        for N in sorted(runs):
            if 2*N not in runs:
                continue
            o1, o2 = runs[N], runs[2*N]
            dtm = max(o1['cj']['dt'], o2['cj']['dt'])
            rows, bad_t = [], 0
            for i in range(min(len(o1['t']), len(o2['t']))):
                if not (o1['judged'][i] and o2['judged'][i]):
                    continue
                if abs(o1['t'][i] - o2['t'][i]) >= dtm:
                    bad_t += 1
                    continue
                row = dict(i=i, t_TA=jf(o1['t'][i]/o1['cj']['T_A']))
                for fn in GRID_FOCI:
                    j = D.DYN.index(fn)
                    J1, J2 = float(np.max(o1['J'][i, j, :, 0])), float(np.max(o2['J'][i, j, :, 0]))
                    r = J2/J1 if J1 > 0 else np.nan
                    row[fn] = dict(J1=jf(J1), J2=jf(J2), ratio=jf(r), cls=grid_class(r),
                                   HP1=jf(o1['HP'][i, j, 0]), HP2=jf(o2['HP'][i, j, 0]))
                rows.append(row)
            cnt = {fn: {c: sum(1 for r in rows if r[fn]['cls'] == c) for c in ('resolved', 'undecided', 'grid')}
                   for fn in GRID_FOCI}
            out.append(dict(state=state, A=A, N=N, N2=2*N, n_common=len(rows), n_bad_t=bad_t, counts=cnt,
                            last=rows[-1] if rows else None, rows=rows))
    return out


def crossings(cons, dt):
    """{threshold: n of the first row with W_max > threshold}, thresholds exceeded at the first row left out."""
    W = cons[:, W_COL]
    n = np.rint(cons[:, 0]/dt).astype(int)
    out = {}
    for thr in THR:
        k = np.nonzero(W > thr)[0]
        if len(k) and k[0] > 0:
            out[thr] = int(n[k[0]])
    return out


def d_class(r):
    if r is None or not math.isfinite(r) or r <= 0:
        return None
    x = math.log2(r)
    return 'per_step' if abs(x) <= TOL_D else 'per_time' if abs(x - 1) <= TOL_D else 'undecided'


def pairs_d(dat):
    out = []
    for state, A in PAIRS:
        rr = {o['cj']['f']: o for o in dat.values()
              if o['cj']['state'] == state and o['cj']['A'] == A and o['cj']['N'] == 64}
        if 1 not in rr or 2 not in rr:
            out.append(dict(state=state, A=A, missing=sorted(rr)))
            continue
        c1, c2 = crossings(rr[1]['cons'], rr[1]['cj']['dt']), crossings(rr[2]['cons'], rr[2]['cj']['dt'])
        both = [x for x in THR if x in c1 and x in c2]
        rows = []
        for lo, hi in zip(both[:-1], both[1:]):
            if THR.index(hi) != THR.index(lo) + 1:
                continue
            d1, d2 = c1[hi] - c1[lo], c2[hi] - c2[lo]
            r = d2/d1 if d1 > 0 else None
            rows.append(dict(lo=lo, hi=hi, dn1=d1, dn2=d2, ratio=jf(r) if r is not None else None, cls=d_class(r)))
        cnt = {c: sum(1 for x in rows if x['cls'] == c) for c in ('per_step', 'undecided', 'per_time')}
        cnt['none'] = sum(1 for x in rows if x['cls'] is None)
        out.append(dict(state=state, A=A, dt1=rr[1]['cj']['dt'], dt2=rr[2]['cj']['dt'], cross1=c1, cross2=c2,
                        W0=[jf(rr[1]['cons'][0, W_COL]), jf(rr[2]['cons'][0, W_COL])],
                        W_last=[jf(rr[1]['cons'][-1, W_COL]), jf(rr[2]['cons'][-1, W_COL])],
                        S=[rr[1]['meta']['S'], rr[2]['meta']['S']], rows=rows, counts=cnt))
    return out


def fmt(x, f='%.3g'):
    return '-' if x is None else f % x


def tables(res):
    print('## runs (flags at the last judged record: a = 1, b0 = 2, b = 4, c = 8; first t/T_A over the reps)')
    print('%-18s %-13s %5s %4s %4s %4s  %-14s %-24s %s' % ('case', 'cause', 'S/st', 'npt', 'nlst', 'dn', 'dyn flags',
                                                        'rep flags', 'first a/b0/b/c (reps)'))
    for s in res['runs']:
        fo = s['foci']
        dyn = ''.join(fo[x]['flags'][s['i_last']] for x in D.DYN) if s['i_last'] is not None else '-'
        rep = ''.join(fo[x]['flags'][s['i_last']] for x in fo if x.startswith('rep')) if s['i_last'] is not None else '-'
        rf = s['rep_first_t_TA']
        print('%-18s %-13s %4d/%d %4d %4s %4s  %-14s %-24s %s' % (
            s['case'], s['cause'], s['S'], s['stage'], s['n_points'], fmt(s['n_last'], '%d'),
            fmt(s['S'] - s['n_last'] if s['n_last'] is not None else None, '%d'), dyn, rep,
            '/'.join(fmt(rf[k], '%.4f') for k in RULES)))
    print('\n## replay')
    for s in res['runs']:
        r = s['replay']
        if r is None:
            print('%-18s no replay' % s['case'])
            continue
        st = r['stop']
        jp = [fmt(r['jump'][k], '%g') for k in ('step', 'stage', 'ratio')] if r['jump'] else ['-']*3
        print('%-18s from n %4d: %s; same stop %s; overlap %s; max rel %s; rec err %s; jump step %s stage %s x%s'
              % (s['case'], r['n_start'], 'stop %d/%d %s' % (st['step'], st['stage'], r['fail_kind']) if st else 'no stop',
                 r['same_stop'], r['overlap'], fmt(max([v for v in r['max_rel'].values() if v is not None], default=None)),
                 fmt(r['max_rec_err']), *jp))
    print('\n## grid (J_rho(2N)/J_rho(N) of the moving foci; counts resolved/undecided/grid; last common record)')
    for g in res['grid']:
        la = g['last']
        print('%-5s A %-4g N %3d-%3d common %2d bad_t %d  W_max %s  rho_min %s  last t/T_A %s: %s' % (
            g['state'], g['A'], g['N'], g['N2'], g['n_common'], g['n_bad_t'],
            '/'.join(str(g['counts']['W_max'][c]) for c in ('resolved', 'undecided', 'grid')),
            '/'.join(str(g['counts']['rho_min'][c]) for c in ('resolved', 'undecided', 'grid')),
            fmt(la['t_TA'], '%.4f') if la else '-',
            ', '.join('%s %s (%s)' % (fn, fmt(la[fn]['ratio']), la[fn]['cls']) for fn in GRID_FOCI) if la else '-'))
    print('\n## (d) dn(f=2)/dn(f=1) of W_max thresholds')
    for p in res['pairs_d']:
        if 'missing' in p:
            print('%s A %g: missing %s' % (p['state'], p['A'], p['missing']))
            continue
        print('%s A %g (S %s, W0 %s, W_last %s): %s; counts %s' % (
            p['state'], p['A'], p['S'], [fmt(x) for x in p['W0']], [fmt(x) for x in p['W_last']],
            ', '.join('%g-%g %d/%d=%s' % (x['lo'], x['hi'], x['dn2'], x['dn1'], fmt(x['ratio'])) for x in p['rows']),
            p['counts']))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--runs', default=str(RUNS))
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    runs = Path(a.runs)
    out = Path(a.out) if a.out else runs / 'stop_diag.json'
    cases = [Path(x).name for x in (runs / 'cases.txt').read_text().split()]
    missing = [c for c in cases if not (runs / c / 'diag_stop_a6.npz').exists()]
    dat = {c: load(runs / c) for c in cases if c not in missing}
    res = dict(criteria=dict(J_A=D.J_A, RATIO_A=D.RATIO_A, NEXT_A=D.NEXT_A, RHO_B=D.RHO_B, NEXT_C=D.NEXT_C,
                             HP_C=D.HP_C, R_RES=D.R_RES, R_GRID=D.R_GRID, TOL_D=TOL_D, THR=THR, FLAG=FLAG),
               runs_dir=str(runs), missing=missing,
               runs=[run_summary(dat[c]) for c in cases if c in dat], grid=grid(dat), pairs_d=pairs_d(dat))
    out.write_text(json.dumps(res, indent=1, ensure_ascii=False))
    tables(res)
    print('\nwrote %s; %d runs, %d missing' % (out, len(dat), len(missing)))
    return 1 if missing else 0


if __name__ == '__main__':
    sys.exit(main())
