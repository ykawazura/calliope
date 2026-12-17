#!/usr/bin/env python3
"""Causes of the stop of cold_A1_N128_f1 in stage 1c (tests/SRMHD_COMP_ISOTH/README.md, #### 段階 1d: cold A1 128³
の停止の原因): indicators read from the outputs of six runs of runs/a6_v2 (no job, no replay). Only numpy and the
modules of this folder are needed (none is changed), so it runs on the TSUBAME login node.

    python3 stop_v2.py [--runs DIR] [--out PREFIX]
        defaults: --runs tests/SRMHD_COMP_ISOTH/runs/a6_v2, --out DIR/stop_1d (writes PREFIX.json and PREFIX.npz)

The README states the indicators and the rules of the sentences; this docstring states how they are computed.
Columns are 1-based as in the README.
  tables      conservation.dat, reg.dat (6 columns) and budget.dat (22 columns) of each run through
              compare_a6_v2.table (chunks concatenated, a row with the t of the row before it dropped).
  x           t/T_A with T_A of case.json. x_s is x of the last row of conservation.dat of STOP. The window of a run
              is its rows with x <= x_s (relative slack X_REL); for budget.dat, x is that of the start of the step.
  saturated   a row of reg.dat with |nu_max/(C2 Delta) - 1| <= SAT_TOL (column 4).
  reg         x of the first row with column 4 > 0 and of the first saturated row; the fraction of saturated rows
              from the first saturated row to the last; the longest run of consecutive saturated rows over all
              rows (the rule of H1) and over the window (recorded only); max of column 5 (frac) and of column 6
              (max|R_lnD|) over the window; min and max of dt/dt_reg (column 2/column 3) over all rows; the number of
              saturated rows among the last NLAST_SAT.
  growth      i_g is the smallest row index i of conservation.dat with W_max(j + 1) > W_max(j) for every j >= i;
              n_g = (number of rows) - 1 - i_g, x_g = x(i_g). Per-row ratios W_max(i + 1)/W_max(i) (max) and
              rho_min(i + 1)/rho_min(i) (min) over all rows and without the ratio that involves the last row.
              x_g of STOP sets the window [0, x_g] of every run.
  state       for rho_min, D_min (min) and W_max, |v|_max, nit_max (max) of conservation.dat (check_stop_a6.COLS):
              the extreme over the window and over [0, x_g], and the values at the last row of the window.
  budget      rate T_A per row of col 21/E_dB0 (eps_reg), col 10/E_dB0 (res_N), col 9/E_dB0 (int qW), col 5/M0
              (dM/dt of the diffusion of v1) and col 22/M0 (dM/dt_reg), E_dB0 and M0 of case.json: max of the
              absolute value over the window and the values of the last NLAST_BUD rows.
  N           the four runs of cold A1 (COLD_A1): min rho_min and max W_max over [0, x_s] and [0, x_g]; the rule of H2
              uses those with f = 1 (COLD_F1).
  f pair      PAIR_F: the rows of f = 1 whose t matches a row of f = 2 within TOL_TPAIR dt (dt of f = 1);
              max |q2 - q1|/|q1| for q = rho_min and W_max over the matched rows in the window and over all of them.
  failure     diag_stop_a6.failure_points of STOP: cause, step, stage, the listed points (cells 1-based; for a
              recovery failure D, |S|, |B| and W = sqrt(1 + y)), |S|/(h D) with h of case.json, and the max periodic
              Chebyshev distance between the points.
  record      the record of out3d (diag_stop_a6.read_out3d) whose x is closest to X_REC, used if within TOL_XREC,
              recovered with diag_stop_a6.RecordDiag.fields (kc = k_c of case.json, s_abort = S_ABORT). nu is
              srmhd_reg.RegMap(g, theta, srmhd_rhs3d.hyper(c_h), **parse_cand(CAND)).viscosity of rho of the record;
              J is recomputed with the loop of viscosity (max over the active axes and both neighbours of the
              absolute difference of ln rho), and nu is checked to equal C2 Delta <clip(2 J - 1, 0, 1)> bit for bit.
              check: the row of reg.dat with |t_reg - t_rec| <= TOL_TREC dt; the record agrees with it when
              |nu_max/(C2 Delta) - col 4| <= TOL_NU and |frac(nu > 0) - col 5| <= TOL_FRAC_CELLS/(number of cells).
              The spatial indicators of a record that does not agree are written with interpret = False.
              stored: min rho and its cell, max W and its cell, max J, the fraction of cells with
              |nu/(C2 Delta) - 1| <= SAT_TOL; for STOP, at each failure cell rho, W, J, nu/(C2 Delta) and the fraction
              of cells with smaller rho (FAIL_REC), and the min over the failure cells of the periodic Chebyshev
              distance to the cell of min rho and to the cell of max W.
  rules       the sentences of H1-H4 by the rules of the README.
Cells are stored 0-based as (ix, iy, iz); real arrays are (nlx, nlz, nly).
"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TEST = HERE.parent
sys.path.insert(0, str(HERE))
import check_stop_a6 as CS     # noqa: E402
import compare_a6_v2 as C      # noqa: E402
import diag_stop_a6 as D       # noqa: E402
import gen_ic as G             # noqa: E402
import srmhd_reg as R          # noqa: E402
import srmhd_rhs3d as S3       # noqa: E402

STOP = 'cold_A1_N128_f1'
COLD_F1 = ('cold_A1_N32_f1', 'cold_A1_N64_f1', STOP)
PAIR_F = ('cold_A1_N64_f1', 'cold_A1_N64_f2')
REFS = ('hot_A1_N128_f1', 'cold_A0.3_N128_f1')
COLD_A1 = ('cold_A1_N32_f1', 'cold_A1_N64_f1', 'cold_A1_N64_f2', STOP)
RUNS6 = COLD_A1 + REFS
COMPLETED = tuple(r for r in RUNS6 if r != STOP)
CAND = 'RJD'
SAT_TOL = 1e-12
NLAST_SAT, NLAST_BUD = 10, 5
X_REL = 1e-12
TOL_TPAIR = TOL_TREC = 1e-9
TOL_NU = 1e-10
TOL_FRAC_CELLS = 10
X_REC, TOL_XREC = 0.25, 0.01
STATE = (('rho_min', 'min'), ('D_min', 'min'), ('W_max', 'max'), ('v_max', 'max'), ('nit_max', 'max'))
BUD = (('eps_reg', 21, 'E_dB0'), ('res_N', 10, 'E_dB0'), ('qW', 9, 'E_dB0'), ('dMdt_diss', 5, 'M0'),
       ('dMdt_reg', 22, 'M0'))
FAIL_REC = ('rho', 'W', 'J', 'nu_over_C2Delta', 'frac_rho_below')
TABLES = (('cons', 'conservation.dat', None), ('reg', 'reg.dat', C.NREG), ('bud', 'budget.dat', C.NBUD))
SERIES = ('x_cons', 'step_cons', 'rho_min', 'D_min', 'W_max', 'nit_max', 'x_reg', 'nu_ratio', 'frac', 'x_bud',
          'eps_reg', 'qW')


# ---------------------------------------------------------------- pure helpers (test_stop_v2.py)

def jf(x):
    """A JSON-safe copy: numpy scalars and arrays to Python, non-finite floats to None."""
    if isinstance(x, dict):
        return {str(k): jf(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jf(v) for v in x]
    if isinstance(x, np.ndarray):
        return jf(x.tolist())
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, (int, np.integer)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        return float(x) if np.isfinite(x) else None
    return x


def first_index(mask):
    i = np.flatnonzero(mask)
    return int(i[0]) if len(i) else None


def saturated(r):
    return np.abs(np.asarray(r, float) - 1.0) <= SAT_TOL


def longest_run(mask):
    best = cur = 0
    for b in np.asarray(mask, bool):
        cur = cur + 1 if b else 0
        best = max(best, cur)
    return best


def window(x, xmax):
    return np.asarray(x) <= xmax*(1 + X_REL)


def growth_start(W):
    """The smallest i with W[j + 1] > W[j] for every j >= i (len(W) - 1 if the last step does not grow)."""
    up = np.asarray(W[1:]) > np.asarray(W[:-1])
    k = 0
    while k < len(up) and up[len(up) - 1 - k]:
        k += 1
    return len(W) - 1 - k


def growth(cons, T_A):
    W, rho = cons[:, CS.COLS['W_max']], cons[:, CS.COLS['rho_min']]
    ig = growth_start(W)
    rW, rr = W[1:]/W[:-1], rho[1:]/rho[:-1]
    out = dict(i_g=ig, n_g=len(W) - 1 - ig, x_g=cons[ig, 0]/T_A, W_ratio_max=rW.max(), rho_ratio_min=rr.min())
    if len(rW) > 1:
        out.update(W_ratio_max_excl_last=rW[:-1].max(), rho_ratio_min_excl_last=rr[:-1].min())
    return out


def match_rows(t1, t2, tol):
    """(i1, i2): the rows of t1 with a row of t2 (increasing) within tol, and those rows of t2."""
    t1, t2 = np.asarray(t1, float), np.asarray(t2, float)
    j = np.clip(np.searchsorted(t2, t1), 1, len(t2) - 1)
    j = np.where(np.abs(t2[j - 1] - t1) <= np.abs(t2[j] - t1), j - 1, j)
    ok = np.abs(t2[j] - t1) <= tol
    return np.flatnonzero(ok), j[ok]


def sensor_J(axes, rho):
    """J of the sensor RJ: max over the axes and both neighbours of |ln rho(neighbour) - ln rho|."""
    lr = np.log(rho)
    J = np.zeros(lr.shape)
    for ax in axes:
        for s in (1, -1):
            J = np.maximum(J, np.abs(np.roll(lr, s, axis=ax) - lr))
    return J


# ---------------------------------------------------------------- indicators

def reg_ind(reg, T_A, xs):
    x, r = reg[:, 0]/T_A, reg[:, 3]
    sat, w = saturated(r), window(x, xs)
    i_pos, i_sat = first_index(r > 0), first_index(sat)
    dtr = reg[:, 1]/reg[:, 2]
    return dict(n_rows=len(reg), x_first_nu_pos=None if i_pos is None else x[i_pos],
                x_first_sat=None if i_sat is None else x[i_sat],
                sat_frac_after=None if i_sat is None else sat[i_sat:].mean(),
                sat_longest=longest_run(sat), sat_longest_win=longest_run(sat[w]),
                frac_max_win=reg[w, 4].max(), RlnD_max_win=reg[w, 5].max(),
                dt_over_dtreg_min=dtr.min(), dt_over_dtreg_max=dtr.max(),
                sat_in_last=int(sat[-NLAST_SAT:].sum()), n_last=min(NLAST_SAT, len(reg)))


def state_ind(cons, T_A, xs, xg):
    x = cons[:, 0]/T_A
    out = {}
    for wn, xm in (('win', xs), ('g', xg)):
        w = window(x, xm)
        for k, op in STATE:
            col = cons[w, CS.COLS[k]]
            out['%s_%s_%s' % (k, op, wn)] = col.min() if op == 'min' else col.max()
    i = np.flatnonzero(window(x, xs))[-1]
    out['x_last_win'] = x[i]
    for k, _ in STATE:
        out[k + '_last_win'] = cons[i, CS.COLS[k]]
    out['x_last'] = x[-1]
    return out


def budget_ind(bud, T_A, cj, xs):
    x = bud[:, 0]/T_A
    w = window(x, xs)
    out = dict(n_rows=len(bud), x_last=x[-NLAST_BUD:])
    for k, col, norm in BUD:
        q = bud[:, col - 1]*T_A/cj[norm]
        out[k + '_absmax_win'] = np.abs(q[w]).max()
        out[k + '_last'] = q[-NLAST_BUD:]
    return out


def pair_ind(c1, c2, dt1, T_A, xs):
    i1, i2 = match_rows(c1[:, 0], c2[:, 0], TOL_TPAIR*dt1)
    w = window(c1[i1, 0]/T_A, xs)
    out = dict(n_matched=len(i1), n_rows_f1=len(c1), n_rows_f2=len(c2), n_matched_win=int(w.sum()))
    for k in ('rho_min', 'W_max'):
        a, b = c1[i1, CS.COLS[k]], c2[i2, CS.COLS[k]]
        d = np.abs(b - a)/np.abs(a)
        out[k + '_reldiff_max_win'] = d[w].max()
        out[k + '_reldiff_max_all'] = d.max()
    return out


def failure_ind(run, cj):
    fp = D.failure_points(run)
    shape = tuple(cj['grid'])
    c0 = fp['cells'] - 1
    v = fp['vals']
    out = dict(cause=fp['cause'], step=fp['step'], stage=fp['stage'], n_points=fp['n_points'],
               n_listed=fp['n_listed'], cols=D.FAIL_COLS[fp['cause']], cells_1based=fp['cells'], vals=v,
               cheb_max=int(D.chebyshev(c0, c0, shape).max()) if len(c0) else None)
    if fp['cause'] == 'recovery':
        out['S_over_hD'] = v[:, 1]/(cj['h']*v[:, 0])
    return out, c0


def record_ind(run, cj, reg, fail_cells=None):
    g = G.Grid(*cj['grid'])
    t, _, get = D.read_out3d(run, g)
    x = t/cj['T_A']
    i = int(np.argmin(np.abs(x - X_REC)))
    out = dict(n_records=len(t), x_records=x, found=bool(abs(x[i] - X_REC) <= TOL_XREC))
    if not out['found']:
        return out
    out.update(index=i, x=x[i], t=t[i], step=int(np.rint(t[i]/cj['dt'])))
    f = D.RecordDiag(g, cj['theta'], cj['k_c'], D.S_ABORT).fields(get(i))
    out.update(judged=f['judged'], state_ok=f['state_ok'], nfail=f['nfail'])
    if not f['judged']:
        out['interpret'] = False
        return out
    rho, W = f['rho'], f['W']
    del f
    m = R.RegMap(g, cj['theta'], S3.hyper(cj['c_h']), **R.parse_cand(CAND))
    nu = m.viscosity(dict(rho=rho))
    J = sensor_J(m.axes, rho)
    C2D = m.C2*m.Delta
    assert np.array_equal(nu, C2D*m.smooth(np.clip(2.0*J - 1.0, 0.0, 1.0))), run.name + ': J'
    nr = nu/C2D
    ratio, frac = nu.max()/C2D, float((nu > 0).mean())
    k = np.flatnonzero(np.abs(reg[:, 0] - t[i]) <= TOL_TREC*cj['dt'])
    out.update(nu_ratio=ratio, frac=frac, n_reg_rows=len(k))
    if len(k) == 1:
        d_nu, d_frac = abs(ratio - reg[k[0], 3]), abs(frac - reg[k[0], 4])
        out.update(reg_nu_ratio=reg[k[0], 3], reg_frac=reg[k[0], 4], d_nu=d_nu, d_frac=d_frac,
                   tol_frac=TOL_FRAC_CELLS/rho.size, interpret=bool(d_nu <= TOL_NU and d_frac <= TOL_FRAC_CELLS/rho.size))
    else:
        out['interpret'] = False
    c_rho, c_W = D.cell_of(np.argmin(rho), rho.shape), D.cell_of(np.argmax(W), W.shape)
    out.update(rho_min=rho.min(), rho_min_cell=c_rho, W_max=W.max(), W_max_cell=c_W, J_max=J.max(),
               sat_cells_frac=float(saturated(nr).mean()))
    if fail_cells is not None and len(fail_cells):
        shape = tuple(cj['grid'])
        rows = []
        for c in fail_cells:
            rc = D.at(rho, c)
            rows.append([rc, D.at(W, c), D.at(J, c), D.at(nr, c), float((rho < rc).mean())])
        out.update(fail_cols=FAIL_REC, fail=np.array(rows),
                   cheb_fail_to_rho_min=int(D.chebyshev(fail_cells, [c_rho], shape).min()),
                   cheb_fail_to_W_max=int(D.chebyshev(fail_cells, [c_W], shape).min()))
    return out


def series(tab, cj):
    cons, reg, bud = tab['cons'], tab['reg'], tab['bud']
    T_A = cj['T_A']
    return dict(x_cons=cons[:, 0]/T_A, step_cons=np.rint(cons[:, 0]/cj['dt']).astype(int),
                rho_min=cons[:, CS.COLS['rho_min']], D_min=cons[:, CS.COLS['D_min']],
                W_max=cons[:, CS.COLS['W_max']], nit_max=cons[:, CS.COLS['nit_max']],
                x_reg=reg[:, 0]/T_A, nu_ratio=reg[:, 3], frac=reg[:, 4],
                x_bud=bud[:, 0]/T_A, eps_reg=bud[:, 20]*T_A/cj['E_dB0'], qW=bud[:, 8]*T_A/cj['E_dB0'])


def rules(runs, pair):
    """The sentences of H1-H4 (README, 段階 1d) from the indicators of the runs."""
    st = runs[STOP]['reg']
    h1a = ('止まるときに飽和していた' if st['sat_in_last'] == st['n_last'] == NLAST_SAT else
           '最後の %d 行のうち、飽和していない行は %d 行' % (st['n_last'], st['n_last'] - st['sat_in_last']))
    short = [r for r in COMPLETED if runs[r]['reg']['sat_longest'] < NLAST_SAT]
    h1b = ('飽和だけでは、止まった実行と完走した実行を分けられない' if not short else
           '飽和した行が続く最長の行数が %d 未満の完走した実行: %s' % (NLAST_SAT, ', '.join(short)))
    rm = [runs[r]['state']['rho_min_min_g'] for r in COLD_F1]
    h2 = 'H2 と矛盾しない' if all(a > b for a, b in zip(rm, rm[1:])) else 'この指標は H2 を支えない'
    return dict(H1_stop=h1a, H1_completed=h1b, H1_completed_short=short, H2=h2, H2_rho_min_min_g=rm,
                H3='128³ には f = 2 がないので、出力からは分けられない（64³ の f = 1 と 2 の相対差は手がかりとしてだけ並べる）',
                H3_pair=pair,
                H4='点ごとの熱浴の項は出力にないので、分けられない（9 列の大域の率だけを並べる）')


# ---------------------------------------------------------------- main

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--runs', default=str(TEST / 'runs' / 'a6_v2'))
    ap.add_argument('--out', default=None)
    a = ap.parse_args(argv)
    root = Path(a.runs).resolve()
    prefix = Path(a.out) if a.out else root / 'stop_1d'
    t0 = time.time()
    cjs, tabs, dropped = {}, {}, {}
    for r in RUNS6:
        cjs[r] = json.loads((root / r / 'case.json').read_text())
        tabs[r], dropped[r] = {}, {}
        for key, name, ncol in TABLES:
            arr, nd = C.table(root / r, name)
            assert arr is not None, '%s: no %s' % (r, name)
            assert ncol is None or arr.shape[1] == ncol, '%s: %s has %d columns' % (r, name, arr.shape[1])
            tabs[r][key], dropped[r][name] = arr, nd
    T = cjs[STOP]['T_A']
    xs = tabs[STOP]['cons'][-1, 0]/T
    gs = growth(tabs[STOP]['cons'], T)
    xg = gs['x_g']
    print('x_s %.6f, x_g %.6f (i_g %d, n_g %d)' % (xs, xg, gs['i_g'], gs['n_g']), flush=True)

    fail, fail_cells = failure_ind(root / STOP, cjs[STOP])
    runs = {}
    for r in RUNS6:
        cj, tab = cjs[r], tabs[r]
        T_A = cj['T_A']
        runs[r] = dict(N=cj['N'], f=cj['f'], plasma=cj['state'], A=cj['A'], exit=C.AV.exit_of(root / r),
                       dropped=dropped[r], reg=reg_ind(tab['reg'], T_A, xs), state=state_ind(tab['cons'], T_A, xs, xg),
                       budget=budget_ind(tab['bud'], T_A, cj, xs), growth=growth(tab['cons'], T_A),
                       record=record_ind(root / r, cj, tab['reg'], fail_cells if r == STOP else None))
        rec = runs[r]['record']
        print('%-20s exit %-8s rows %d, record x %s interpret %s (%.0f s)'
              % (r, runs[r]['exit'], len(tab['cons']), '%.4f' % rec['x'] if rec['found'] else '-',
                 rec.get('interpret'), time.time() - t0), flush=True)
    ncmp = {r: dict((k, runs[r]['state'][k]) for k in ('rho_min_min_win', 'rho_min_min_g', 'W_max_max_win',
                                                         'W_max_max_g')) for r in COLD_A1}
    c1, c2 = PAIR_F
    pair = pair_ind(tabs[c1]['cons'], tabs[c2]['cons'], cjs[c1]['dt'], cjs[c1]['T_A'], xs)
    out = dict(script='stop_v2.py', runs_dir=str(root), stop=STOP, x_s=xs, x_g=xg, growth_stop=gs, failure=fail,
               N_compare=ncmp, f_pair=pair, runs=runs, rules=rules(runs, pair),
               constants=dict(CAND=CAND, SAT_TOL=SAT_TOL, NLAST_SAT=NLAST_SAT, NLAST_BUD=NLAST_BUD, X_REL=X_REL,
                              TOL_TPAIR=TOL_TPAIR, TOL_TREC=TOL_TREC, TOL_NU=TOL_NU, TOL_FRAC_CELLS=TOL_FRAC_CELLS,
                              X_REC=X_REC, TOL_XREC=TOL_XREC))
    Path(str(prefix) + '.json').write_text(json.dumps(jf(out), indent=1, ensure_ascii=False) + '\n')
    arrs = {}
    for r in RUNS6:
        for k, v in series(tabs[r], cjs[r]).items():
            arrs[r + '__' + k] = v
    np.savez(str(prefix) + '.npz', **arrs)
    for k, v in out['rules'].items():
        if isinstance(v, str):
            print('%s: %s' % (k, v))
    print('wrote %s.json and %s.npz (%.0f s)' % (prefix, prefix, time.time() - t0))
    return 0


if __name__ == '__main__':
    sys.exit(main())
