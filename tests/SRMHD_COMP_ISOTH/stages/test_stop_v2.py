#!/usr/bin/env python3
"""Check the helpers and indicators of stop_v2.py on fabricated tables (no Calliope run, no output of a run).

    python3 test_stop_v2.py

Checked: the first saturated row, the longest run and the count among the last rows (reg_ind); the start of the last
growth and the per-row ratios with and without the last row (growth_start, growth); the windows [0, x_s] and [0, x_g]
of state_ind; the rates of budget_ind; the matching of rows of f = 1 and f = 2 and the relative differences
(match_rows, pair_ind); the periodic Chebyshev distance of diag_stop_a6 used for the failure points; J of sensor_J
against srmhd_reg.RegMap.viscosity (bit for bit) on a 3-D and a 2-D grid; both branches of the sentences of H1 and H2;
jf. failure_ind and record_ind read a run directory and are not checked here; the read check of the README (the
record against reg.dat) checks record_ind on the real runs.
Exit code 0 only if every check passes.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check_stop_a6 as CS     # noqa: E402
import diag_stop_a6 as D       # noqa: E402
import gen_ic as G             # noqa: E402
import srmhd_reg as R          # noqa: E402
import srmhd_rhs3d as S3       # noqa: E402
import stop_v2 as SV           # noqa: E402

FAILS = []
TOL = 1e-14


def check(name, ok, detail=''):
    print('  %-62s %s  %s' % (name, 'PASS' if ok else 'FAIL', detail), flush=True)
    if not ok:
        FAILS.append(name)


def near(a, b, tol=TOL):
    return abs(a - b) <= tol*max(1.0, abs(b))


def cons_table(t, W, rho, D_=None, v=None, nit=None):
    c = np.zeros((len(t), 27))
    c[:, 0] = t
    c[:, CS.COLS['W_max']] = W
    c[:, CS.COLS['rho_min']] = rho
    c[:, CS.COLS['D_min']] = rho if D_ is None else D_
    c[:, CS.COLS['v_max']] = 0.5 if v is None else v
    c[:, CS.COLS['nit_max']] = 3 if nit is None else nit
    return c


def main():
    T_A, dt = 2.0, 0.1
    # saturation and reg_ind
    r = np.array([0, 0.5, 1, 1, 1 - 1e-13, 0.9, 1, 1, 1 - 1e-11])
    sat = SV.saturated(r)
    check('saturated: 1e-13 in, 1e-11 out', list(sat) == [0, 0, 1, 1, 1, 0, 1, 1, 0], str(sat.astype(int)))
    check('first_index of saturated', SV.first_index(sat) == 2)
    check('first_index of none', SV.first_index(np.zeros(3, bool)) is None)
    check('longest_run', SV.longest_run(sat) == 3 and SV.longest_run([]) == 0 and SV.longest_run([1, 1]) == 2)
    n = len(r)
    reg = np.zeros((n, 6))
    reg[:, 0] = np.arange(n)*dt
    reg[:, 1] = dt
    reg[:, 2] = 4*dt*(1 + np.arange(n))
    reg[:, 3] = r
    reg[:, 4] = np.linspace(0.1, 0.9, n)
    reg[:, 5] = np.arange(n)[::-1]
    xs = 5*dt/T_A                                   # rows 0..5 in the window
    ri = SV.reg_ind(reg, T_A, xs)
    check('reg: x of the first nu > 0', near(ri['x_first_nu_pos'], dt/T_A), str(ri['x_first_nu_pos']))
    check('reg: x of the first saturated row', near(ri['x_first_sat'], 2*dt/T_A))
    check('reg: saturated fraction after it', near(ri['sat_frac_after'], 5/7), str(ri['sat_frac_after']))
    check('reg: longest run 3, in the window 3', ri['sat_longest'] == 3 and ri['sat_longest_win'] == 3)
    check('reg: frac and RlnD max over the window', near(ri['frac_max_win'], reg[5, 4]) and ri['RlnD_max_win'] == 8)
    check('reg: dt/dt_reg min and max', near(ri['dt_over_dtreg_max'], 0.25) and near(ri['dt_over_dtreg_min'], 0.25/n))
    check('reg: 5 saturated among the last 9 (fewer than NLAST_SAT rows)',
          ri['sat_in_last'] == 5 and ri['n_last'] == n == SV.NLAST_SAT - 1)
    reg0 = reg.copy()
    reg0[:, 3] = 0
    r0 = SV.reg_ind(reg0, T_A, xs)
    check('reg: no nu > 0 gives None', r0['x_first_nu_pos'] is None and r0['x_first_sat'] is None
          and r0['sat_frac_after'] is None and r0['sat_longest'] == 0)

    # last growth
    W = np.array([1, 2, 1.5, 1.6, 1.7, 5])
    rho = np.array([1, 0.5, 0.6, 0.3, 0.3, 0.003])
    check('growth_start: three rising steps at the end', SV.growth_start(W) == 2)
    check('growth_start: falling at the end', SV.growth_start(np.array([3., 2, 1])) == 2)
    check('growth_start: rising throughout', SV.growth_start(np.array([1., 2, 3])) == 0)
    check('growth_start: equal is not rising', SV.growth_start(np.array([1., 2, 2, 3])) == 2)
    t = np.arange(len(W))*dt
    g = SV.growth(cons_table(t, W, rho), T_A)
    check('growth: i_g, n_g, x_g', g['i_g'] == 2 and g['n_g'] == 3 and near(g['x_g'], 2*dt/T_A), str(g))
    check('growth: max W ratio with and without the last', near(g['W_ratio_max'], 5/1.7)
          and near(g['W_ratio_max_excl_last'], 2.0))
    check('growth: min rho ratio with and without the last', near(g['rho_ratio_min'], 0.01)
          and near(g['rho_ratio_min_excl_last'], 0.5))

    # state_ind: window [0, x_s] = rows 0..4, [0, x_g] = rows 0..2
    c = cons_table(t, W, rho, v=np.arange(6)*0.1, nit=np.array([3, 4, 9, 5, 6, 30]))
    st = SV.state_ind(c, T_A, 4*dt/T_A, g['x_g'])
    check('state: rho_min over [0, x_s] and [0, x_g]', st['rho_min_min_win'] == 0.3 and st['rho_min_min_g'] == 0.5)
    check('state: W_max over [0, x_s] and [0, x_g]', st['W_max_max_win'] == 2 and st['W_max_max_g'] == 2)
    check('state: nit and v over [0, x_s]', st['nit_max_max_win'] == 9 and near(st['v_max_max_win'], 0.4))
    check('state: last row of the window', near(st['x_last_win'], 4*dt/T_A) and st['W_max_last_win'] == 1.7
          and near(st['x_last'], 5*dt/T_A))
    st2 = SV.state_ind(c, T_A, 4*dt/T_A*(1 - 1e-13), g['x_g'])
    check('state: relative slack X_REL of the window', st2['W_max_last_win'] == 1.7)

    # budget_ind
    nb = 7
    bud = np.zeros((nb, 22))
    bud[:, 0] = np.arange(nb)*dt
    for col, val in ((21, -3.0), (10, 2.0), (9, 0.5), (5, -1.0), (22, 1e-3)):
        bud[:, col - 1] = val*(1 + np.arange(nb))
    cj = dict(E_dB0=4.0, M0=8.0)
    bi = SV.budget_ind(bud, T_A, cj, 3*dt/T_A)
    check('budget: |eps_reg| max over the window', near(bi['eps_reg_absmax_win'], 3*4*T_A/4.0), str(bi['eps_reg_absmax_win']))
    check('budget: res_N, qW, dMdt_diss, dMdt_reg', near(bi['res_N_absmax_win'], 2*4*T_A/4.0)
          and near(bi['qW_absmax_win'], 0.5*4*T_A/4.0) and near(bi['dMdt_diss_absmax_win'], 4*T_A/8.0)
          and near(bi['dMdt_reg_absmax_win'], 1e-3*4*T_A/8.0))
    check('budget: last 5 rows', len(bi['eps_reg_last']) == SV.NLAST_BUD
          and near(bi['eps_reg_last'][-1], -3*nb*T_A/4.0) and near(bi['x_last'][0], 2*dt/T_A))

    # match_rows and pair_ind
    t1 = np.array([0, 1, 2, 3.])
    t2 = np.array([0, 0.5, 1, 1.5, 2 + 1e-12, 2.5])
    i1, i2 = SV.match_rows(t1, t2, 1e-9)
    check('match_rows: three matched, 3 beyond t2', list(i1) == [0, 1, 2] and list(i2) == [0, 2, 4], '%s %s' % (i1, i2))
    i1, i2 = SV.match_rows(np.array([-1., 0.25, 1]), t2, 1e-9)
    check('match_rows: before t2[0] and between rows', list(i1) == [2] and list(i2) == [2])
    n1 = 5
    ta = np.arange(n1)*dt
    tb = np.arange(2*n1 - 1)*dt/2
    ca = cons_table(ta, np.full(n1, 2.0), np.full(n1, 1.0))
    cb = cons_table(tb, np.full(len(tb), 2.0), np.full(len(tb), 1.0))
    cb[2::2, CS.COLS['rho_min']] = 1 + 1e-3*np.arange(1, n1)     # rows of f = 2 at t = dt, 2 dt, ...
    cb[8, CS.COLS['W_max']] = 2.5                                 # t = 4 dt
    cb[1, CS.COLS['W_max']] = 100.0                               # t = dt/2, not matched
    pi = SV.pair_ind(ca, cb, dt, T_A, 2*dt/T_A)
    check('pair: matched rows', pi['n_matched'] == n1 and pi['n_matched_win'] == 3 and pi['n_rows_f2'] == 2*n1 - 1,
          str(pi))
    check('pair: rho_min in the window and over all', near(pi['rho_min_reldiff_max_win'], 2e-3, 1e-12)
          and near(pi['rho_min_reldiff_max_all'], 4e-3, 1e-12))
    check('pair: W_max (unmatched row left out)', pi['W_max_reldiff_max_win'] == 0
          and near(pi['W_max_reldiff_max_all'], 0.25))

    # periodic Chebyshev distance (diag_stop_a6) on a grid (nx, ny, nz)
    shape = (32, 16, 8)
    a = np.array([[0, 0, 0], [31, 15, 7]])
    b = np.array([[2, 1, 0]])
    d = D.chebyshev(a, b, shape)
    check('chebyshev: periodic in each direction', d[0, 0] == 2 and d[1, 0] == 3, str(d.ravel()))
    check('chebyshev: max over a set of cells', int(D.chebyshev(a, a, shape).max()) == 1)

    # sensor_J against RegMap.viscosity, 3-D and 2-D
    rng = np.random.default_rng(7)
    for grid, nax in (((16, 16, 16), 3), ((16, 16, 2), 2)):
        gr = G.Grid(*grid)
        m = R.RegMap(gr, 0.1, S3.hyper(1.0), **R.parse_cand(SV.CAND))
        shp = (gr.nlx, gr.nlz, gr.nly)
        lr = rng.normal(0, 0.1, shp)
        lr[:3, :, :3] += 2.0                       # a jump of ln rho in a few cells of x and y
        rh = np.exp(lr)
        nu = m.viscosity(dict(rho=rh))
        J = SV.sensor_J(m.axes, rh)
        C2D = m.C2*m.Delta
        same = np.array_equal(nu, C2D*m.smooth(np.clip(2.0*J - 1.0, 0.0, 1.0)))
        frac = float((nu > 0).mean())
        check('sensor_J: %s, nu bit for bit' % (grid,), same)
        check('sensor_J: %s, %d active axes, 0 < frac(nu > 0) < 1' % (grid, nax), len(m.axes) == nax and 0 < frac < 1,
              'axes %s frac %.3f' % (m.axes, frac))
        if nax == 3:
            c = (3, 5, 7)
            ref = max(abs(np.log(D.at(rh, ((c[0] + s) % 16, c[1], c[2]))) - np.log(D.at(rh, c))) for s in (1, -1))
            ref = max(ref, *(abs(np.log(D.at(rh, (c[0], (c[1] + s) % 16, c[2]))) - np.log(D.at(rh, c))) for s in (1, -1)))
            ref = max(ref, *(abs(np.log(D.at(rh, (c[0], c[1], (c[2] + s) % 16))) - np.log(D.at(rh, c))) for s in (1, -1)))
            check('sensor_J: at one cell from the six neighbours', D.at(J, c) == ref, '%r %r' % (D.at(J, c), ref))

    # rules
    def runs_of(longest, last, rho_g):
        out = {}
        for k, name in enumerate(SV.RUNS6):
            out[name] = dict(reg=dict(sat_longest=longest.get(name, 50), sat_in_last=last if name == SV.STOP else 10,
                                      n_last=10), state=dict(rho_min_min_g=rho_g.get(name, 1.0)))
        return out
    dec = {'cold_A1_N32_f1': 1e-2, 'cold_A1_N64_f1': 1e-3, SV.STOP: 1e-4}
    ru = SV.rules(runs_of({}, 10, dec), {})
    check('rules: H1 saturated at the stop', ru['H1_stop'] == '止まるときに飽和していた', ru['H1_stop'])
    check('rules: H1 not separating', ru['H1_completed'] == '飽和だけでは、止まった実行と完走した実行を分けられない')
    check('rules: H2 consistent', ru['H2'] == 'H2 と矛盾しない')
    ru = SV.rules(runs_of({'hot_A1_N128_f1': 9}, 7, dict(dec, cold_A1_N64_f1=1e-2)), {})
    check('rules: H1 three unsaturated rows', ru['H1_stop'] == '最後の 10 行のうち、飽和していない行は 3 行', ru['H1_stop'])
    check('rules: H1 names the short run', ru['H1_completed_short'] == ['hot_A1_N128_f1'] and 'hot_A1_N128_f1'
          in ru['H1_completed'])
    check('rules: H2 equal values do not decrease', ru['H2'] == 'この指標は H2 を支えない')
    check('rules: H3 and H4 fixed sentences', '分けられない' in ru['H3'] and '分けられない' in ru['H4'])

    # jf
    j = SV.jf(dict(a=np.float64(np.nan), b=np.int64(3), c=np.array([1.5, np.inf]), d=(np.bool_(True), 'x')))
    check('jf: nan and inf to None, numpy to Python', j == dict(a=None, b=3, c=[1.5, None], d=[True, 'x'])
          and type(j['b']) is int, str(j))

    print('%d failures' % len(FAILS) + (': ' + '; '.join(FAILS) if FAILS else ''))
    sys.exit(1 if FAILS else 0)


if __name__ == '__main__':
    main()
