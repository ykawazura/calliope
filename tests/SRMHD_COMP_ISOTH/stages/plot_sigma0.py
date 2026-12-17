#!/usr/bin/env python3
"""Figures of the sigma0 = 1, 10, 100 runs of A6 (v1) side by side (tests/SRMHD_COMP_ISOTH/README.md,
#### σ0 = 1、100（v1）), in the style of plot_a6.py.

    python3 plot_sigma0.py [--s1 FILE] [--s10 FILE] [--s100 FILE] [--only NAME,...]
        (defaults tests/SRMHD_COMP_ISOTH/runs/a6_s1/summary.json, runs/a6/summary.json, runs/a6_s100/summary.json,
        each with series_a6.npz next to it; a missing summary leaves its sigma0 out)

Writes tests/SRMHD_COMP_ISOTH/fig/a6sigma_<NAME>.pdf for NAME in
  series   128^3 with dt of f = 1, the four (state, A) with A = 0.1, 0.3 in columns: e = E_fluc/E_fluc(0), M_s, min rho
           and max W of conservation.dat against t/T_A, one colour per sigma0; a cross marks the last row of a
           stopped run
  stop     cold, A = 0.3 (the group that stopped at sigma0 = 1 and 10), one column per sigma0: min rho and max W
           against t/T_A for N = 32, 64, 128 and N = 64 with dt/2

T_A of a run is t_last/t_last_TA of summary.json. The figures add no criterion. The plotted maxima, minima and end
values are checked against summary.json as in plot_a6.py.
"""
import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import plot_a6 as P           # noqa: E402

fs, plt = P.fs, P.plt
TEST = P.TEST
RUNS = TEST / 'runs'
NAMES = ('series', 'stop')
SIGMAS = (1, 10, 100)
SCOL = {1: fs.SERIES[0], 10: fs.SERIES[2], 100: fs.SERIES[3]}


def T_A(e):
    return e['t_last']/e['t_last_TA']


def fig_series(data):
    groups = (('hot', 0.1), ('hot', 0.3), ('cold', 0.1), ('cold', 0.3))
    rows = (('e', r'$e$', 'lin'), ('M_s', r'$M_s$', 'log'), ('rho_min', r'$\min\rho$', 'log'),
            ('W_max', r'$\max W$', 'log'))
    fig, ax = fs.panels(len(rows), len(groups), w=6.0, h=4.4, sharex=True, sharey='row', hspace=0.1, wspace=0.1,
                        top=0.8)
    for j, (st, A) in enumerate(groups):
        c = P.name(st, A, 128)
        for sg in SIGMAS:
            d = data[sg]
            if d is None:
                continue
            e, s = d.cases[c], d.series[c]
            x = s['t']/T_A(e)
            P.close(x[-1], e['t_last_TA'], '%s s%d t_last_TA' % (c, sg))
            P.close(s['e'][-1], e['e_end'], '%s s%d e_end' % (c, sg))
            P.close(s['M_s'].max(), e['M_s_max'], '%s s%d M_s_max' % (c, sg))
            P.close(s['rho_min'].min(), e['rho_min_min'], '%s s%d rho_min_min' % (c, sg))
            P.close(s['W_max'].max(), e['W_max_max'], '%s s%d W_max_max' % (c, sg))
            for i, (k, _, _) in enumerate(rows):
                ax[i, j].plot(x, s[k], color=SCOL[sg], lw=fs.LW)
                if P.stopped(e):
                    ax[i, j].plot(x[-1], s[k][-1], 'x', color=SCOL[sg], ms=fs.MS, mew=3)
        ax[0, j].set_title(r'%s, $A=%g$' % (st, A), fontsize=fs.FONTSIZE)
        ax[-1, j].set_xlabel(r'$t/T_A$')
        ax[-1, j].set_xlim(0, 2.05)
    for i, (_, lab, sc) in enumerate(rows):
        if sc == 'log':
            ax[i, 0].set_yscale('log')
        ax[i, 0].set_ylabel(lab)
    h = [plt.Line2D([], [], color=SCOL[sg], lw=fs.LW, label=r'$\sigma_0=%d$' % sg) for sg in SIGMAS
         if data[sg] is not None]
    h += [plt.Line2D([], [], color='k', ls='none', marker='x', ms=fs.MS, mew=3, label='stop')]
    fs.legend(ax[-1, 0], handles=h, loc='upper left')
    return fig


def fig_stop(data):
    sgs = [sg for sg in SIGMAS if data[sg] is not None]
    fig, ax = fs.panels(2, len(sgs), w=6.6, h=6.0, hspace=0.12, wspace=0.12, sharey='row', top=0.8)
    xmax = 1.05*max(data[sg].cases[P.name('cold', 0.3, N, f)]['t_last_TA'] for sg in sgs
                    for N, f in ((32, 1), (64, 1), (128, 1), (64, 2)))
    for j, sg in enumerate(sgs):
        d = data[sg]
        for N, f in ((32, 1), (64, 1), (128, 1), (64, 2)):
            c = P.name('cold', 0.3, N, f)
            e, s = d.cases[c], d.series[c]
            x = s['t']/T_A(e)
            P.close(s['rho_min'].min(), e['rho_min_min'], '%s s%d rho_min_min' % (c, sg))
            P.close(s['W_max'].max(), e['W_max_max'], '%s s%d W_max_max' % (c, sg))
            kw = dict(P.F2, lw=fs.LW - 1) if f == 2 else dict(color=P.NCOL[N], lw=fs.LW, ls='-')
            for i, k in enumerate(('rho_min', 'W_max')):
                ax[i, j].semilogy(x, s[k], **kw)
                if P.stopped(e):
                    ax[i, j].plot(x[-1], s[k][-1], 'x', color=kw['color'], ms=fs.MS + 2, mew=3)
        ax[0, j].set_title(r'cold, $A=0.3$, $\sigma_0=%d$' % sg, fontsize=fs.FONTSIZE)
        ax[1, j].set_xlabel(r'$t/T_A$')
        for i in (0, 1):
            ax[i, j].set_xlim(0, xmax)
    ax[0, 0].set_ylabel(r'$\min\rho$')
    ax[1, 0].set_ylabel(r'$\max W$')
    h = [plt.Line2D([], [], color=P.NCOL[N], lw=fs.LW, label=r'$N=%d$' % N) for N in (32, 64, 128)]
    h += [plt.Line2D([], [], lw=fs.LW - 1, label=r'$N=64$, $\Delta t/2$', **P.F2)]
    fs.legend(ax[1, 0], handles=h, loc='upper left')
    return fig


FIGS = dict(series=fig_series, stop=fig_stop)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--s1', default=str(RUNS / 'a6_s1/summary.json'))
    ap.add_argument('--s10', default=str(RUNS / 'a6/summary.json'))
    ap.add_argument('--s100', default=str(RUNS / 'a6_s100/summary.json'))
    ap.add_argument('--only', default=','.join(NAMES))
    o = ap.parse_args()
    data = {sg: (P.Data(p) if Path(p).exists() else None) for sg, p in ((1, o.s1), (10, o.s10), (100, o.s100))}
    for sg in SIGMAS:
        print('sigma0 = %d: %s' % (sg, 'missing' if data[sg] is None else data[sg].path))
    for nm in o.only.split(','):
        fs.save(FIGS[nm](data), str(TEST), 'a6sigma_' + nm)


if __name__ == '__main__':
    main()
