#!/usr/bin/env python3
"""Figures of stage 1d of SRMHD_COMP_ISOTH (tests/SRMHD_COMP_ISOTH/README.md, #### 段階 1d): the stop of
cold_A1_N128_f1 next to the five runs it is compared with, from the output of stop_v2.py.

    python3 plot_stop_v2.py [--json FILE] [--npz FILE]
        defaults: tests/SRMHD_COMP_ISOTH/runs/a6_v2/stop_1d.json and stop_1d.npz (copied from the machine of the
        analysis)

Writes tests/SRMHD_COMP_ISOTH/fig/a6v2_<NAME>.pdf for NAME in
  stop       the six runs against t/T_A in [0, 1]: min rho and max W of conservation.dat, max nu/(C2 Delta) and the
             fraction with nu > 0 of reg.dat, |eps_reg| T_A/E_dB0 (col 21) and |int qW| T_A/E_dB0 (col 9) of
             budget.dat per row; the dashed line is x_s, a cross marks the last row of cold_A1_N128_f1
  stop_last  the last NLAST rows of conservation.dat of cold_A1_N128_f1 against the step minus the step of the failure:
             max W, min rho, min D and the largest number of iterations of the recovery; the dashed line is i_g

The figures add no indicator. The plotted extremes over the windows, the last rows and the growth start are checked
against stop_1d.json as in plot_a6.py.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import plot_a6 as P           # noqa: E402
import stop_v2 as SV          # noqa: E402

fs, plt = P.fs, P.plt
TEST = P.TEST
RUNS = TEST / 'runs' / 'a6_v2'
NLAST = 50
STYLE = {'cold_A1_N32_f1': dict(color=P.NCOL[32], ls='-'), 'cold_A1_N64_f1': dict(color=P.NCOL[64], ls='-'),
         'cold_A1_N64_f2': dict(P.F2), SV.STOP: dict(color=P.NCOL[128], ls='-'),
         'hot_A1_N128_f1': dict(color=fs.SERIES[1], ls='-.'), 'cold_A0.3_N128_f1': dict(color=fs.SERIES[4], ls=':')}
LABEL = {'cold_A1_N32_f1': r'cold $A=1$, $N=32$', 'cold_A1_N64_f1': r'cold $A=1$, $N=64$',
         'cold_A1_N64_f2': r'cold $A=1$, $N=64$, $\Delta t/2$', SV.STOP: r'cold $A=1$, $N=128$',
         'hot_A1_N128_f1': r'hot $A=1$, $N=128$', 'cold_A0.3_N128_f1': r'cold $A=0.3$, $N=128$'}


def positive(y):
    y = np.abs(np.asarray(y, float))
    return np.where(y > 0, y, np.nan)


def win(x, xs):
    return SV.window(x, xs)


def fig_stop(js, z):
    xs = js['x_s']
    rows = ((('rho_min', 'x_cons', r'$\min\rho$', 'log'), ('W_max', 'x_cons', r'$\max W$', 'log')),
            (('nu_ratio', 'x_reg', r'$\max\nu/(C_2\Delta)$', 'lin'), ('frac', 'x_reg', r'fraction with $\nu>0$', 'lin')),
            (('eps_reg', 'x_bud', r'$|\varepsilon_\mathrm{reg}|\,T_A/E_{\delta B0}$', 'log'),
             ('qW', 'x_bud', r'$|\int qW|\,T_A/E_{\delta B0}$', 'log')))
    fig, ax = fs.panels(3, 2, w=8.0, h=5.2, sharex=True, hspace=0.12, wspace=0.32, top=1.6)
    for r in SV.RUNS6:
        e = js['runs'][r]
        x = z[r + '__x_cons']
        w = win(x, xs)
        P.close(z[r + '__rho_min'][w].min(), e['state']['rho_min_min_win'], r + ' rho_min_min_win')
        P.close(z[r + '__W_max'][w].max(), e['state']['W_max_max_win'], r + ' W_max_max_win')
        P.close(x[w][-1], e['state']['x_last_win'], r + ' x_last_win')
        wr = win(z[r + '__x_reg'], xs)
        P.close(z[r + '__frac'][wr].max(), e['reg']['frac_max_win'], r + ' frac_max_win')
        wb = win(z[r + '__x_bud'], xs)
        P.close(np.abs(z[r + '__eps_reg'][wb]).max(), e['budget']['eps_reg_absmax_win'], r + ' eps_reg_absmax_win')
        P.close(np.abs(z[r + '__qW'][wb]).max(), e['budget']['qW_absmax_win'], r + ' qW_absmax_win')
        kw = dict(STYLE[r], lw=fs.LW if r != 'cold_A1_N64_f2' else fs.LW - 1)
        for i in range(3):
            for j in range(2):
                k, xk, _, sc = rows[i][j]
                y = z[r + '__' + k]
                ax[i, j].plot(z[r + '__' + xk], positive(y) if sc == 'log' else y, **kw)
        if r == SV.STOP:
            P.close(x[-1], xs, 'x_s')
            for j, k in enumerate(('rho_min', 'W_max')):
                ax[0, j].plot(x[-1], z[r + '__' + k][-1], 'x', color=kw['color'], ms=fs.MS, mew=fs.MEW)
    for i in range(3):
        for j in range(2):
            _, _, lab, sc = rows[i][j]
            if sc == 'log':
                ax[i, j].set_yscale('log')
            ax[i, j].set_ylabel(lab)
            ax[i, j].axvline(xs, **fs.GUIDE)
        ax[i, 0].set_xlim(0, 1)
    for j in range(2):
        ax[-1, j].set_xlabel(r'$t/T_A$')
    h = [plt.Line2D([], [], lw=fs.LW, label=LABEL[r], **STYLE[r]) for r in SV.RUNS6]
    fig.legend(handles=h, loc='upper center', ncol=3, frameon=False, fontsize=fs.LEGEND_FONTSIZE)
    return fig


def fig_last(js, z):
    r = SV.STOP
    e, g, S = js['runs'][r], js['growth_stop'], js['failure']['step']
    st = z[r + '__step_cons']
    n = len(st)
    P.close(z[r + '__W_max'][-1], e['state']['W_max_last_win'], 'W_max last')
    P.close(z[r + '__rho_min'][-1], e['state']['rho_min_last_win'], 'rho_min last')
    P.close(z[r + '__D_min'][-1], e['state']['D_min_last_win'], 'D_min last')
    P.close(z[r + '__x_cons'][g['i_g']], g['x_g'], 'x_g')
    assert g['n_g'] == n - 1 - g['i_g'], 'n_g'
    assert SV.growth_start(z[r + '__W_max']) == g['i_g'], 'i_g'
    k0 = max(0, n - NLAST)
    x = st[k0:] - S
    rows = (('W_max', r'$\max W$', 'log'), ('rho_min', r'$\min\rho$', 'log'), ('D_min', r'$\min D$', 'log'),
            ('nit_max', 'largest number of iterations', 'lin'))
    fig, ax = fs.panels(2, 2, w=8.0, h=5.2, sharex=True, hspace=0.12, wspace=0.32)
    for i, (k, lab, sc) in enumerate(rows):
        a = ax.flat[i]
        a.plot(x, z[r + '__' + k][k0:], color=P.NCOL[128], lw=fs.LW, marker='o', ms=fs.MS/3)
        if sc == 'log':
            a.set_yscale('log')
        a.set_ylabel(lab)
        if g['i_g'] >= k0:
            a.axvline(st[g['i_g']] - S, **fs.GUIDE)
    for j in range(2):
        ax[-1, j].set_xlabel(r'step $-$ %d' % S)
    return fig


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--json', default=str(RUNS / 'stop_1d.json'))
    ap.add_argument('--npz', default=str(RUNS / 'stop_1d.npz'))
    o = ap.parse_args()
    js = json.load(open(o.json))
    z = np.load(o.npz)
    print('x_s %.6f, x_g %.6f, failure at step %d' % (js['x_s'], js['x_g'], js['failure']['step']))
    fs.save(fig_stop(js, z), str(TEST), 'a6v2_stop')
    fs.save(fig_last(js, z), str(TEST), 'a6v2_stop_last')


if __name__ == '__main__':
    main()
