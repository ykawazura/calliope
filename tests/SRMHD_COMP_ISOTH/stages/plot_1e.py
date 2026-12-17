#!/usr/bin/env python3
"""Figures of stage 1e of SRMHD_COMP_ISOTH, from analyze_1e.py only.

    python3 plot_1e.py [--json FILE] [--npz FILE]

Defaults to runs/a6_v2_1e/summary_1e.json and series_1e.npz. Writes
fig/a6v2_1e_{hole,parts,f2}.pdf in the style of plot_a6.py. The figures add no
indicator or criterion. Every NPZ array is checked against series_checks in
the JSON before plotting. Spatial records with interpret = False are omitted.
Stage decompositions are used only when R1 passes; otherwise the figure shows
the R0 decomposition of the saved records.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import plot_a6 as P           # noqa: E402

fs, plt = P.fs, P.plt
RUNS = P.TEST / 'runs' / 'a6_v2_1e'
PART_LABELS = ('flux', 'heat bath', 'v1 dissipation', 'regularization')
PART_STYLES = tuple(dict(color=fs.SERIES[i], ls=ls, lw=fs.LW)
                    for i, ls in zip((0, 1, 3, 4), ('-', '--', '-.', ':')))


def check_series(js, z):
    """Refuse an unsupported schema or arrays that differ from their JSON checks."""
    assert js['schema'] == 'stage1e-v1', 'unsupported summary schema'
    checks = js['series_checks']
    assert set(checks) == set(z.files), 'series_checks and NPZ keys differ'
    for key in z.files:
        a, c = np.asarray(z[key]), checks[key]
        assert list(a.shape) == c['shape'], key + ': shape differs from summary'
        finite = np.isfinite(a)
        assert int(np.count_nonzero(finite)) == c['finite'], key + ': finite count differs from summary'
        if np.any(finite):
            P.close(np.min(a[finite]), c['min'], key + ': min')
            P.close(np.max(a[finite]), c['max'], key + ': max')
        else:
            assert c['min'] is None and c['max'] is None, key + ': extrema of an empty series'


def masked(y, valid, positive=False):
    """Leave gaps at invalid records; never connect across a failed spatial gate."""
    y = np.array(y, dtype=float, copy=True)
    y[~valid] = np.nan
    if positive:
        y[y <= 0] = np.nan
    return y


def point_curves(ax, x, y, valid, positive=False):
    y = np.asarray(y)
    if y.ndim == 1:
        y = y[:, None]
    for j in range(y.shape[1]):
        ax.plot(x, masked(y[:, j], valid, positive), color=fs.SERIES[j % len(fs.SERIES)],
                lw=fs.LW - 1, label=r'point %d' % (j + 1))


def fig_hole(js, z):
    x = z['record_x']
    valid = np.asarray(z['interpret'], bool)
    assert valid.shape == x.shape, 'interpret shape'
    fig, ax = fs.panels(2, 2, w=8.0, h=5.2, sharex=True, hspace=0.12, wspace=0.30, top=1.6)
    for j, (glob, pts, lab) in enumerate((('rho_min', 'rho_fail', r'$\rho$'), ('W_max', 'W_fail', r'$W$'))):
        point_curves(ax[0, j], x, z[pts], valid, positive=True)
        ax[0, j].plot(x, masked(z[glob], valid, positive=True), color='k', lw=fs.LW,
                      label='spatial minimum' if j == 0 else 'spatial maximum')
        ax[0, j].set_yscale('log')
        ax[0, j].set_ylabel(lab)
    for j, key in enumerate(('dist_rho', 'dist_W')):
        ax[1, j].plot(x, masked(z[key], valid), color='k', lw=fs.LW)
        ax[1, j].set_ylabel(r'min. distance to $\rho_{\min}$ (cells)' if j == 0
                            else r'min. distance to $W_{\max}$ (cells)')
        ax[1, j].set_ylim(bottom=0)
        ax[1, j].set_xlabel(r'$t/T_A$')
    handles, _ = ax[0, 0].get_legend_handles_labels()
    handles = handles[:-1] + [plt.Line2D([], [], color='k', lw=fs.LW, label='spatial extremum')]
    fig.legend(handles=handles, loc='upper center', ncol=4, frameon=False, fontsize=fs.LEGEND_FONTSIZE)
    if not np.all(valid):
        fig.text(0.5, 0.005, '%d spatial records omitted: reading gate not satisfied'
                 % np.count_nonzero(~valid), ha='center', fontsize=fs.LEGEND_FONTSIZE)
    return fig


def fig_parts(js, z):
    replay = js['R1']['pass_']
    if replay:
        parts = np.asarray(z['rp_parts'])
        valid = np.asarray(z['rp_ok'], bool)
        x = np.arange(len(parts))
        xlabel = 'step / stage'
        tick_labels = ['%d/%d' % (n, s) for n, s in zip(z['rp_step'], z['rp_stage'])]
    else:
        parts = np.asarray(z['r0_parts'])
        x = np.asarray(z['r0_x'])
        valid = np.isin(z['r0_n'], z['record_n'][np.asarray(z['interpret'], bool)])
        xlabel, tick_labels = r'$t/T_A$', None
    assert parts.ndim == 3 and parts.shape[2] == 4, 'parts shape'
    nfoci = parts.shape[1]
    # Dynamic maximum first, then the fixed failure points. The last cell holds the legend.
    order = [nfoci - 1] + list(range(nfoci - 1))
    nrow = max(1, (nfoci + 2)//2)
    fig, ax = fs.panels(nrow, 2, w=8.0, h=4.2, sharex=True, hspace=0.32, wspace=0.30, top=0.8)
    for ia, j in enumerate(order):
        a = ax.flat[ia]
        for k, kw in enumerate(PART_STYLES):
            a.plot(x, masked(parts[:, j, k], valid), **kw)
        a.axhline(0, **fs.GUIDE)
        a.set_ylabel(r'$\Delta t\,\partial_t S_\parallel/S_\parallel$')
        a.set_title(r'$W_{\max}$ cell' if j == nfoci - 1 else 'point %d' % (j + 1), fontsize=fs.FONTSIZE)
        a.set_xlabel(xlabel)
        if tick_labels is not None and len(x):
            ticks = np.unique(np.linspace(0, len(x) - 1, min(5, len(x)), dtype=int))
            a.set_xticks(ticks)
            a.set_xticklabels([tick_labels[i] for i in ticks])
    for a in list(ax.flat)[nfoci:]:
        a.set_axis_off()
    handles = [plt.Line2D([], [], label=lab, **kw) for lab, kw in zip(PART_LABELS, PART_STYLES)]
    legend_ax = ax.flat[-1]
    if nfoci < ax.size:
        fs.legend(legend_ax, handles=handles, loc='center')
        legend_ax.text(0.5, 0.15, 'R1: reproduced stop' if replay else 'R0: saved records only; R1 not satisfied',
                       transform=legend_ax.transAxes, ha='center', fontsize=fs.LEGEND_FONTSIZE)
    else:
        fig.legend(handles=handles, loc='upper center', ncol=4, frameon=False, fontsize=fs.LEGEND_FONTSIZE)
    return fig


def fig_f2(js, z):
    fig, ax = fs.panels(2, 1, w=9.5, h=5.2, sharex=True, hspace=0.12, top=0.8)
    for f, kw in ((1, dict(color=P.NCOL[128], ls='-')), (2, dict(P.F2))):
        x = z['f%d_x' % f]
        for i, key in enumerate(('rho_min', 'W_max')):
            y = z['f%d_%s' % (f, key)]
            ax[i, 0].plot(x, np.where(y > 0, y, np.nan), lw=fs.LW, label=r'$f=%d$' % f, **kw)
    ax[0, 0].set_ylabel(r'$\min\rho$')
    ax[1, 0].set_ylabel(r'$\max W$')
    for a in ax.flat:
        a.set_yscale('log')
    ax[1, 0].set_xlabel(r'$t/T_A$')
    fs.legend(ax[0, 0], loc='lower left')
    return fig


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--json', default=str(RUNS / 'summary_1e.json'))
    ap.add_argument('--npz', default=str(RUNS / 'series_1e.npz'))
    args = ap.parse_args(argv)
    with open(args.json) as f:
        js = json.load(f)
    if js.get('status') != 'complete':
        raise SystemExit('Analysis incomplete (%s); inspect summary_1e.json before plotting.' % js.get('status'))
    with np.load(args.npz, allow_pickle=False) as z:
        check_series(js, z)
        for name, make in (('hole', fig_hole), ('parts', fig_parts), ('f2', fig_f2)):
            fs.save(make(js, z), str(P.TEST), 'a6v2_1e_' + name)


if __name__ == '__main__':
    main()
