#!/usr/bin/env python3
"""Figures of stage 1c of SRMHD_COMP_ISOTH (tests/SRMHD_COMP_ISOTH/README.md, #### 段階 1c の結果): the runs of A6
again with v2 next to v1, in the style of plot_a6.py.

    python3 plot_a6_v2.py [--v1 FILE] [--v2 FILE] [--cmp FILE] [--v2-runs DIR] [--only NAME,...]
        defaults: --v1 tests/SRMHD_COMP_ISOTH/runs/a6/summary.json (analyze_a6.py of v1), --v2 runs/a6_v2/summary.json
        (analyze_a6.py --runs runs/a6_v2), each with series_a6.npz next to it, --cmp runs/a6_v2/summary_v2.json
        (compare_a6_v2.py), --v2-runs runs/a6_v2 (reg.dat and case.json of each run in DIR/<case>, copied from the
        machine of the analysis; chunk_* directories are concatenated as in compare_a6_v2.py)

Writes tests/SRMHD_COMP_ISOTH/fig/a6v2_<NAME>.pdf for NAME in
  series  128^3 with dt of f = 1, the six (state, A) of v2 in columns: e = E_fluc/E_fluc(0), min rho and max W of
          conservation.dat against t/T_A, v1 and v2; a cross marks the last row of a stopped run
  conv    the three (state, A) that stopped in v1 (cold A = 0.3, hot A = 1, cold A = 1) in columns, v2 only, N = 32,
          64, 128 and N = 64 with dt/2: e (top); |int res_N dt|/E_dB0 (col 10 of budget.dat, solid) and the same
          without the regularization (col 10 - col 21, dotted) with RES (bottom)
  reg     hot A = 0.3 (the only (state, A) completed in v1 with nu > 0 in v2) and the three groups of conv: max
          nu/(C2 Delta) and the fraction of the points with nu > 0 of reg.dat (stage 1 of each step) against t/T_A

The figures add no criterion. The plotted maxima, minima and end values are checked against summary.json and
summary_v2.json as in plot_a6.py. A run absent from a summary is left out and listed.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import plot_a6 as P           # noqa: E402
import compare_a6_v2 as C     # noqa: E402

fs, plt = P.fs, P.plt
TEST = P.TEST
RUNS = TEST / 'runs'
NAMES = ('series', 'conv', 'reg')
VCOL = {1: fs.SERIES[0], 2: fs.SERIES[3]}
RUNS_N = ((32, 1), (64, 1), (128, 1), (64, 2))
STOPPED_V1 = (('cold', 0.3), ('hot', 1.0), ('cold', 1.0))


def T_A(e):
    return e['t_last']/e['t_last_TA']


def style(N, f):
    return dict(P.F2, lw=fs.LW - 1) if f == 2 else dict(color=P.NCOL[N], lw=fs.LW, ls='-')


def n_handles():
    h = [plt.Line2D([], [], color=P.NCOL[N], lw=fs.LW, label=r'$N=%d$' % N) for N in (32, 64, 128)]
    return h + [plt.Line2D([], [], lw=fs.LW - 1, label=r'$N=64$, $\Delta t/2$', **P.F2)]


class Missing:
    def __init__(self):
        self.names = set()

    def has(self, d, c):
        if c in d.cases and c in d.series:
            return True
        self.names.add('%s (%s)' % (c, d.path.name))
        return False


def fig_series(v1, v2, cmp, runs, miss):
    groups = (('hot', 0.1), ('hot', 0.3), ('hot', 1.0), ('cold', 0.1), ('cold', 0.3), ('cold', 1.0))
    rows = (('e', r'$e$', 'lin'), ('rho_min', r'$\min\rho$', 'log'), ('W_max', r'$\max W$', 'log'))
    fig, ax = fs.panels(len(rows), len(groups), w=5.2, h=4.4, sharex=True, sharey='row', hspace=0.1, wspace=0.1,
                        top=0.8)
    for j, (st, A) in enumerate(groups):
        c = P.name(st, A, 128)
        for v, d in ((1, v1), (2, v2)):
            if not miss.has(d, c):
                continue
            e, s = d.cases[c], d.series[c]
            x = s['t']/T_A(e)
            P.close(x[-1], e['t_last_TA'], '%s v%d t_last_TA' % (c, v))
            P.close(s['e'][-1], e['e_end'], '%s v%d e_end' % (c, v))
            P.close(s['rho_min'].min(), e['rho_min_min'], '%s v%d rho_min_min' % (c, v))
            P.close(s['W_max'].max(), e['W_max_max'], '%s v%d W_max_max' % (c, v))
            for i, (k, _, _) in enumerate(rows):
                ax[i, j].plot(x, s[k], color=VCOL[v], lw=fs.LW, ls='-' if v == 2 else '--')
                if P.stopped(e):
                    ax[i, j].plot(x[-1], s[k][-1], 'x', color=VCOL[v], ms=fs.MS, mew=3)
        ax[0, j].set_title(r'%s, $A=%g$' % (st, A), fontsize=fs.FONTSIZE)
        ax[-1, j].set_xlabel(r'$t/T_A$')
        ax[-1, j].set_xlim(0, 2.05)
    for i, (_, lab, sc) in enumerate(rows):
        if sc == 'log':
            ax[i, 0].set_yscale('log')
        ax[i, 0].set_ylabel(lab)
    h = [plt.Line2D([], [], color=VCOL[1], lw=fs.LW, ls='--', label='v1'),
         plt.Line2D([], [], color=VCOL[2], lw=fs.LW, label='v2'),
         plt.Line2D([], [], color='k', ls='none', marker='x', ms=fs.MS, mew=3, label='stop')]
    fs.legend(ax[1, 0], handles=h, loc='lower left')
    return fig


def fig_conv(v1, v2, cmp, runs, miss):
    fig, ax = fs.panels(2, len(STOPPED_V1), w=6.0, h=5.2, sharex=True, sharey='row', hspace=0.1, wspace=0.1,
                        top=0.8)
    for j, (st, A) in enumerate(STOPPED_V1):
        for N, f in RUNS_N:
            c = P.name(st, A, N, f)
            if not miss.has(v2, c):
                continue
            e, s = v2.cases[c], v2.series[c]
            P.close(s['e'][-1], e['e_end'], c + ' e_end')
            P.close(s['I_resN'][-1], e['I_resN_end'], c + ' I_resN_end')
            P.close(s['I_resN_noreg'][-1], e['I_resN_noreg_end'], c + ' I_resN_noreg_end')
            kw = style(N, f)
            ax[0, j].plot(s['t']/T_A(e), s['e'], **kw)
            tb = s['t_b']/T_A(e)
            for k, ls in (('I_resN', kw['ls']), ('I_resN_noreg', ':')):
                y = np.abs(s[k])
                ax[1, j].semilogy(tb, np.where(y > 0, y, np.nan), **dict(kw, ls=ls))
            if P.stopped(e):
                ax[0, j].plot(s['t'][-1]/T_A(e), s['e'][-1], 'x', color=kw['color'], ms=fs.MS, mew=3)
        ax[1, j].axhline(P.A6.RES, **fs.GUIDE)
        ax[0, j].set_title(r'%s, $A=%g$' % (st, A), fontsize=fs.FONTSIZE)
        ax[1, j].set_xlabel(r'$t/T_A$')
        ax[1, j].set_xlim(0, 2.05)
    ax[0, 0].set_ylabel(r'$e$')
    ax[1, 0].set_ylabel(r'$|\int_0^t\mathrm{res}_N\,dt|/E_{\delta B0}$')
    fs.legend(ax[0, 0], handles=n_handles(), loc='lower left')
    h = [plt.Line2D([], [], color='k', lw=fs.LW, label=r'col 10'),
         plt.Line2D([], [], color='k', lw=fs.LW, ls=':', label=r'col 10 $-$ col 21'),
         plt.Line2D([], [], label=r'$\mathrm{RES}$', **fs.GUIDE)]
    fs.legend(ax[1, 0], handles=h, loc='lower right')
    return fig


def fig_reg(v1, v2, cmp, runs, miss):
    groups = (('hot', 0.3),) + STOPPED_V1
    fig, ax = fs.panels(2, len(groups), w=6.0, h=5.2, sharex=True, sharey='row', hspace=0.1, wspace=0.1, top=0.8)
    for j, (st, A) in enumerate(groups):
        for N, f in RUNS_N:
            c = P.name(st, A, N, f)
            if c not in cmp:
                miss.names.add('%s (summary_v2.json)' % c)
                continue
            reg, _ = C.table(runs / c, 'reg.dat')
            assert reg is not None and reg.shape[1] == C.NREG, c + ': reg.dat'
            cj = json.load(open(runs / c / 'case.json'))
            r = cmp[c]['reg']
            assert int((reg[:, 3] > 0).sum()) == r['steps_nu_pos'], c + ' steps_nu_pos'
            P.close(reg[:, 3].max(), r['nu_max_over_C2Delta'], c + ' nu_max_over_C2Delta')
            P.close(reg[:, 4].max(), r['frac_max'], c + ' frac_max')
            if c in v2.cases:
                P.close(cj['T_A'], T_A(v2.cases[c]), c + ' T_A')
            kw = style(N, f)
            x = reg[:, 0]/cj['T_A']
            for i, k in enumerate((3, 4)):
                y = reg[:, k]
                ax[i, j].plot(x, np.where(y > 0, y, np.nan), **kw)
        ax[0, j].set_title(r'%s, $A=%g$' % (st, A), fontsize=fs.FONTSIZE)
        ax[1, j].set_xlabel(r'$t/T_A$')
        ax[1, j].set_xlim(0, 2.05)
    ax[0, 0].set_yscale('log')
    ax[1, 0].set_yscale('log')
    ax[0, 0].set_ylabel(r'$\max\nu/(C_2\Delta)$')
    ax[1, 0].set_ylabel(r'fraction with $\nu>0$')
    fs.legend(ax[1, 0], handles=n_handles(), loc='lower left')
    return fig


FIGS = dict(series=fig_series, conv=fig_conv, reg=fig_reg)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--v1', default=str(RUNS / 'a6/summary.json'))
    ap.add_argument('--v2', default=str(RUNS / 'a6_v2/summary.json'))
    ap.add_argument('--cmp', default=str(RUNS / 'a6_v2/summary_v2.json'))
    ap.add_argument('--v2-runs', default=str(RUNS / 'a6_v2'))
    ap.add_argument('--only', default=','.join(NAMES))
    o = ap.parse_args()
    v1, v2 = P.Data(o.v1), P.Data(o.v2)
    cmp = {c['case']: c for c in json.load(open(o.cmp))['cases']}
    print('v1: %s (%d runs), v2: %s (%d runs), summary_v2: %s (%d runs)'
          % (v1.path, len(v1.cases), v2.path, len(v2.cases), o.cmp, len(cmp)))
    miss = Missing()
    for nm in o.only.split(','):
        fs.save(FIGS[nm](v1, v2, cmp, Path(o.v2_runs), miss), str(TEST), 'a6v2_' + nm)
    print('left out: %d%s' % (len(miss.names), ''.join('\n  ' + x for x in sorted(miss.names))))


if __name__ == '__main__':
    main()
