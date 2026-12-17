#!/usr/bin/env python3
"""Figures of A6 of SRMHD_COMP_ISOTH (tests/SRMHD_COMP_ISOTH/README.md, ### A6 減衰乱流（TSUBAME）) in the style of
the MHD_COMP_ISOTH paper (tests/MHD_COMP_ISOTH/stages/figstyle.py).

    python3 plot_a6.py --orig SUMMARY [--rerun SUMMARY2] [--orig-runs DIR] [--rerun-runs DIR2] [--only NAME,...]

SUMMARY is the summary.json that analyze_a6.py wrote for the 28 original runs (series_a6.npz next to it), SUMMARY2
the one for the reruns of the stopped runs (analyze_a6.py --runs tests/SRMHD_COMP_ISOTH/runs/a6_rerun). The case.json
of each run is read from DIR/<case> (default: the runs of summary.json; give DIR when the figures are drawn on another
machine than the analysis). Writes
tests/SRMHD_COMP_ISOTH/fig/a6_<NAME>.pdf for NAME in
  mach     128^3: delta B_rms/B0, v_rms/c, M_s = v_rms/a and M_f = v_rms/c_f of conservation.dat against t/T_A (the
           quantities the request asks to measure directly); a cross marks the last row of a stopped run
  stop     the stopped runs, every N and f: min rho and max W of conservation.dat against t/T_A
  budget   the completed runs: e = E_fluc/E_fluc(0), and |int err_t dt| and |int res_N dt| over E_dB0 with RES
  records  128^3: the record quantities of the judgement at t > 0 against t/T_A (layer ratio with LAYER; r_lnrho of
           (ii) with STEEP; chi_hi/chi_all of (i) with 1; n_conv of (iii) with SHK_MIN; max |Re lambda| over the
           bound with 1). Completed runs from SUMMARY, stopped runs from SUMMARY2 if given (records every T_A/64 or
           T_A/256 up to the stop), else from SUMMARY (records every T_A/4)
  layer    128^3: layer energy of the last record against |k|_inf (layer_end of summary.json), the stopped runs
           from SUMMARY2 if given

The figures show quantities that analyze_a6.py judged or recorded and add no criterion. Every plotted value that
summary.json also holds (the maxima and end values of the series, the layer ratio of the last record) is checked
against it. Needs numpy, matplotlib, mpmath (analyze_a6.py imports srmhd_ref) and LaTeX with newtx.
"""
import argparse
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TEST = HERE.parent
sys.path.insert(0, str(HERE))
import analyze_a6 as A6       # noqa: E402


def _load(path, alias):
    """A module from its file, so that tests/MHD_COMP_ISOTH/stages (which has its own gen_ic.py) stays off sys.path."""
    spec = importlib.util.spec_from_file_location(alias, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


fs = _load(HERE.parents[1] / 'MHD_COMP_ISOTH' / 'stages' / 'figstyle.py', 'figstyle_isoth')
plt = fs.setup()

NAMES = ('mach', 'stop', 'budget', 'records', 'layer')
ACOL = {0.1: fs.SERIES[1], 0.3: fs.SERIES[2], 1.0: fs.SERIES[3], 2.0: fs.SERIES[4]}
NCOL = {32: fs.SERIES[0], 64: fs.SERIES[2], 128: fs.SERIES[3]}
F2 = dict(color=fs.SERIES[5], ls='--')     # N = 64 with dt/2
STLS = {'hot': '-', 'cold': '--'}
TOL_SUM = 1e-12          # recomputed values against summary.json (relative)


class Data:
    """summary.json and series_a6.npz of one analyze_a6.py output."""

    def __init__(self, path, runs=None):
        self.path = Path(path)
        self.summary = json.load(open(self.path))
        self.cases = {c['case']: c for c in self.summary['cases']}
        z = np.load(self.path.with_name('series_a6.npz'))
        self.series = {}
        for key in z.files:
            case, name = key.split('/')
            self.series.setdefault(case, {})[name] = z[key]
        self.root = Path(runs or self.summary['runs'])

    def case_json(self, case):
        return json.load(open(self.root / case / 'case.json'))


def close(x, ref, what):
    x, ref = np.asarray(x, float), np.asarray(ref, float)
    d = float(np.max(np.abs(x - ref)/np.maximum(np.abs(ref), 1e-300)))
    assert d <= TOL_SUM, '%s: relative difference %.3g from summary.json' % (what, d)


def name(state, A, N, f=1):
    return '%s_A%g_N%d_f%d' % (state, A, N, f)


def label_A(A):
    return r'$A=%g$' % A


def style_handles(states=True, amps=(0.1, 0.3, 1.0, 2.0)):
    h = [plt.Line2D([], [], color=ACOL[A], lw=fs.LW, label=label_A(A)) for A in amps]
    if states:
        h += [plt.Line2D([], [], color='k', lw=fs.LW, ls=STLS[s], label=s) for s in ('hot', 'cold')]
    return h


def stopped(c):
    return c['cls'] == 'stopped'


# ---------------------------------------------------------------- mach

def fig_mach(orig, rerun):
    fig, ax = fs.panels(2, 2, sharex=True, hspace=0.12, wspace=0.3)
    panels = ((ax[0, 0], 'dB', r'$\delta B_\mathrm{rms}/B_0$', 'log'),
              (ax[0, 1], 'v_rms', r'$v_\mathrm{rms}/c$', 'lin'),
              (ax[1, 0], 'M_s', r'$M_s=v_\mathrm{rms}/a$', 'log'),
              (ax[1, 1], 'M_f', r'$M_f=v_\mathrm{rms}/c_f$', 'lin'))
    for st in ('hot', 'cold'):
        for A in (0.1, 0.3, 1.0, 2.0):
            c = name(st, A, 128)
            e, s = orig.cases[c], orig.series[c]
            cj = orig.case_json(c)
            x = s['t'][1:]/cj['T_A']
            close(s['t'][-1]/cj['T_A'], e['t_last_TA'], c + ' t_last_TA')
            close(s['dB'][0], e['dB_0'], c + ' dB_0')
            for k in ('M_s', 'M_f', 'v_rms'):
                close(s[k].max(), e[k + '_max'], '%s %s_max' % (c, k))
            for a, k, _, _ in panels:
                y = s[k][1:]
                a.plot(x, y, STLS[st], color=ACOL[A], lw=fs.LW)
                if stopped(e):
                    a.plot(x[-1], y[-1], 'x', color=ACOL[A], ms=fs.MS + 4, mew=3)
    for a, _, lab, sc in panels:
        a.set_xscale('log')
        if sc == 'log':
            a.set_yscale('log')
        a.set_ylabel(lab)
        a.set_xlim(1e-3, 2.5)
    ax[0, 1].set_ylim(0, 1)
    ax[1, 1].set_ylim(0, 1)
    for a in ax[1]:
        a.set_xlabel(r'$t/T_A$')
    fs.tag(ax[0, 0], '(a)', x=0.96, ha='right')
    for a, t in ((ax[0, 1], '(b)'), (ax[1, 0], '(c)'), (ax[1, 1], '(d)')):
        fs.tag(a, t)
    h = style_handles() + [plt.Line2D([], [], color='k', ls='none', marker='x', ms=fs.MS + 4, mew=3,
                                      label='stop')]
    fs.legend(ax[0, 1], handles=h, loc='upper left', bbox_to_anchor=(0.0, 0.88), ncol=2)
    return fig


# ---------------------------------------------------------------- stop

def fig_stop(orig, rerun):
    groups = [(st, A) for st, A in (('cold', 0.3), ('hot', 1.0), ('cold', 1.0), ('hot', 2.0), ('cold', 2.0))]
    fig, ax = fs.panels(2, len(groups), w=6.6, h=6.0, hspace=0.12, wspace=0.12, sharey='row', top=0.8)
    n = 0
    for j, (st, A) in enumerate(groups):
        for N, f in ((32, 1), (64, 1), (128, 1), (64, 2)):
            c = name(st, A, N, f)
            if c not in orig.cases:
                continue
            e, s = orig.cases[c], orig.series[c]
            assert stopped(e), c + ' did not stop'
            n += 1
            cj = orig.case_json(c)
            x = s['t']/cj['T_A']
            close(s['rho_min'].min(), e['rho_min_min'], c + ' rho_min_min')
            close(s['W_max'].max(), e['W_max_max'], c + ' W_max_max')
            kw = dict(F2, lw=fs.LW - 1) if f == 2 else dict(color=NCOL[N], lw=fs.LW, ls='-')
            ax[0, j].semilogy(x, s['rho_min'], **kw)
            ax[1, j].semilogy(x, s['W_max'], **kw)
            for i, k in enumerate(('rho_min', 'W_max')):
                ax[i, j].plot(x[-1], s[k][-1], 'x', color=kw['color'], ms=fs.MS + 2, mew=3)
        ax[0, j].set_title(r'%s, $A=%g$' % (st, A), fontsize=fs.FONTSIZE)
        ax[1, j].set_xlabel(r'$t/T_A$')
        ax[0, j].set_xlim(0, None)
        ax[1, j].set_xlim(0, None)
    assert n == 18, '%d stopped runs' % n
    ax[0, 0].set_ylabel(r'$\min\rho$')
    ax[1, 0].set_ylabel(r'$\max W$')
    h = [plt.Line2D([], [], color=NCOL[N], lw=fs.LW, label=r'$N=%d$' % N) for N in (32, 64, 128)]
    h += [plt.Line2D([], [], lw=fs.LW - 1, label=r'$N=64$, $\Delta t/2$', **F2)]
    fs.legend(ax[1, 0], handles=h, loc='upper left')
    return fig


# ---------------------------------------------------------------- budget

def fig_budget(orig, rerun):
    fig, ax = fs.panels(1, 2, wspace=0.35)
    a, b = ax[0, 0], ax[0, 1]
    n = 0
    for c, e in orig.cases.items():
        if e['cls'] not in ('complete_resolved', 'complete_unresolved'):
            continue
        n += 1
        s = orig.series[c]
        cj = orig.case_json(c)
        close(s['e'][-1], e['e_end'], c + ' e_end')
        close(s['I_errt'][-1], e['I_errt_end'], c + ' I_errt_end')
        close(s['I_resN'][-1], e['I_resN_end'], c + ' I_resN_end')
        kw = dict(color=ACOL[cj['A']], ls=STLS[cj['state']], lw=fs.LW - (1 if cj['N'] < 128 or cj['f'] == 2 else 0),
                  alpha={32: 0.45, 64: 0.7, 128: 1.0}[cj['N']])
        a.plot(s['t']/cj['T_A'], s['e'], **kw)
        tb = s['t_b']/cj['T_A']
        b.semilogy(tb, np.abs(s['I_errt']), **kw)
        y = np.abs(s['I_resN'])
        b.semilogy(tb, np.where(y > 0, y, np.nan), color=kw['color'], lw=1.2, ls=':', alpha=kw['alpha'])
    assert n == 10, '%d completed runs' % n
    b.axhline(A6.RES, **fs.GUIDE)
    a.set_xlabel(r'$t/T_A$')
    a.set_ylabel(r'$E_\mathrm{fluc}/E_\mathrm{fluc}(0)$')
    a.set_xlim(0, 2)
    a.set_ylim(None, 1.04)
    b.set_xlabel(r'$t/T_A$')
    b.set_ylabel(r'$|\int_0^t\cdot\,dt|/E_{\delta B0}$')
    b.set_xlim(0, 2)
    fs.tag(a, '(a)')
    fs.tag(b, '(b)')
    h = style_handles(amps=(0.1, 0.3))
    h += [plt.Line2D([], [], color='k', lw=fs.LW - 1, alpha=al, label=r'$N=%d$' % N)
          for N, al in ((32, 0.45), (64, 0.7), (128, 1.0))]
    fs.legend(a, handles=h, loc='lower left', ncol=2)
    h = [plt.Line2D([], [], color='k', lw=fs.LW, label=r'$\mathrm{err}_t$ (col 12)'),
         plt.Line2D([], [], color='k', lw=1.2, ls=':', label=r'$\mathrm{res}_N$ (col 10)'),
         plt.Line2D([], [], label=r'$\mathrm{RES}$', **fs.GUIDE)]
    fs.legend(b, handles=h, loc='lower right')
    return fig


# ---------------------------------------------------------------- records and layer

def source(orig, rerun, c):
    """(Data, entry) of case c for the record figures: the rerun of a stopped run if given."""
    e = orig.cases[c]
    if stopped(e) and rerun is not None and c in rerun.cases:
        return rerun, rerun.cases[c]
    return orig, e


def fig_records(orig, rerun):
    fig, ax = fs.panels(1, 5, w=6.4, h=6.6, wspace=0.42, top=1.6)
    for st in ('hot', 'cold'):
        for A in (0.1, 0.3, 1.0, 2.0):
            c = name(st, A, 128)
            d, e = source(orig, rerun, c)
            recs = e['records']
            assert recs, c + ': no records'
            close(max(r['layer'] for r in recs), e['layer_max'], c + ' layer_max')
            kw = dict(color=ACOL[A], ls=STLS[st], lw=fs.LW - 1, marker='o', ms=fs.MS - 6, mew=fs.MEW)
            pos = [r for r in recs if r['t'] > 0]          # the record at t = 0 has no mode beyond |k|_inf = 4
            ax[0, 0].plot([r['t_TA'] for r in pos], [r['layer'] for r in pos], **kw)
            ok = [r for r in pos if not r['nfail']]
            t = np.array([r['t_TA'] for r in ok])
            ax[0, 1].plot(t, np.array([r['r_lnrho'] for r in ok]), **kw)
            ax[0, 2].plot(t, np.array([r['chi_hi']/r['chi_all'] for r in ok]), **kw)
            ax[0, 3].plot(t, np.array([r['n_conv'] for r in ok]), **kw)
            ax[0, 4].plot(t, np.array([r['lam_over_bound'] for r in ok]), **kw)
    for j, (lab, yl, th, sc) in enumerate(((r'layer $k_c$ / layer $k_c/2$', 'layer', A6.LAYER, 'log'),
                                           (r'$r_{\ln\rho}$', '(ii)', A6.STEEP, 'log'),
                                           (r'$\chi_\mathrm{hi}/\chi_\mathrm{all}$', '(i)', 1.0, 'log'),
                                           (r'$n_\mathrm{conv}$', '(iii)', A6.SHK_MIN, 'lin'),
                                           (r'$\max|\mathrm{Re}\,\lambda|/\mathrm{bound}$', 'speed', 1.0, 'lin'))):
        a = ax[0, j]
        a.set_xscale('log')
        if sc == 'log':
            a.set_yscale('log')
        a.axhline(th, **fs.GUIDE)
        a.set_ylabel(lab)
        a.set_xlabel(r'$t/T_A$')
        a.set_title(yl, fontsize=fs.FONTSIZE)
        a.set_xlim(2e-3, 2.5)
        fs.logticks(a.xaxis, [0.01, 0.1, 1])
    ax[0, 3].set_ylim(-0.5, 16.5)
    fig.legend(handles=style_handles(), loc='upper center', ncol=6, frameon=False, fontsize=fs.LEGEND_FONTSIZE,
               bbox_to_anchor=(0.5, 1.0))
    return fig


def fig_layer(orig, rerun):
    fig, ax = fs.panels(1, 2, sharey=True, wspace=0.08, top=0.9)
    for j, st in enumerate(('hot', 'cold')):
        a = ax[0, j]
        for A in (0.1, 0.3, 1.0, 2.0):
            c = name(st, A, 128)
            d, e = source(orig, rerun, c)
            cj = d.case_json(c)
            le = np.array(e['layer_end'])
            close(A6.layer_ratio(le, cj['k_c']), e['records'][-1]['layer'], c + ' layer of the last record')
            ell = np.arange(1, len(le))
            y = le[1:]/le.sum()
            a.semilogy(ell, np.where(y > 0, y, np.nan), color=ACOL[A], lw=fs.LW,
                       label=r'%s, $t/T_A=%.3g$' % (label_A(A), e['records'][-1]['t_TA']))
        kc = cj['k_c']
        a.axvline(kc, color='k', lw=1.5, ls='--')
        a.axvline(kc//2, color='k', lw=1.5, ls=':')
        a.set_xscale('log')
        a.set_xlabel(r'$|\mathbf{k}|_\infty$')
        a.set_title(st, fontsize=fs.FONTSIZE)
        a.set_xlim(0.9, 70)
        fs.logticks(a.xaxis, [1, 10, 64])
        fs.legend(a, loc='lower left')
    ax[0, 0].set_ylabel('layer energy / sum (last record)')
    return fig


FIGS = dict(mach=fig_mach, stop=fig_stop, budget=fig_budget, records=fig_records, layer=fig_layer)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--orig', required=True)
    ap.add_argument('--rerun')
    ap.add_argument('--orig-runs')
    ap.add_argument('--rerun-runs')
    ap.add_argument('--only', default=','.join(NAMES))
    o = ap.parse_args()
    orig = Data(o.orig, o.orig_runs)
    rerun = Data(o.rerun, o.rerun_runs) if o.rerun else None
    for nm in o.only.split(','):
        fs.save(FIGS[nm](orig, rerun), str(TEST), 'a6_' + nm)


if __name__ == '__main__':
    main()
