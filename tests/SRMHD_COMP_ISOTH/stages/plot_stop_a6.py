#!/usr/bin/env python3
"""Figures of the stop diagnosis of A6 (tests/SRMHD_COMP_ISOTH/README.md, #### 停止の原因の切り分け) in the style of
the MHD_COMP_ISOTH paper (tests/MHD_COMP_ISOTH/stages/figstyle.py).

    python3 plot_stop_a6.py [--json FILE] [--runs DIR] [--only NAME,...]

FILE is the stop_diag.json that analyze_stop_a6.py wrote (default tests/SRMHD_COMP_ISOTH/runs/a6_rerun/stop_diag.json),
DIR the folder with <case>/diag_stop_a6.npz and <case>/case.json (default: the folder of FILE). Writes
tests/SRMHD_COMP_ISOTH/fig/a6stop_<NAME>.pdf for NAME in
  replay   the 18 runs: grid max W, min D and min rho of the replay at every logged stage against
           x = (step - S) + (stage - 1)/3, S the stop step of the code (the code stopped at x = (stage - 1)/3); a
           cross marks the last stage logged before the stop of the map
  parts    128^3, f = 1: grid max W and W at rep0 per stage (top), and at the argmax W cell of each stage
           dt (dS/dt)_par/S_par of the three parts of dS/dt (flux, heat, diss) and dt d(ln D)/dt (exp term plus
           dissipation) (bottom)
  ind      every run: J_rho (max over the axes), HP_lnD, rho and W at the representative rep0 of the largest cluster
           against t/T_A of the judged records, with J_A, HP_C and RHO_B
  cuts     128^3, f = 1: ln rho, ln W and div v at rep0 along the axis of the largest J_rho of the last judged
           record, for the last 3 judged records (lighter is earlier)
  d        the 3 pairs f = 1, 2 of N = 64: max W of conservation.dat against n - S and (t - t_S)/T_A, t_S = (S - 1) dt
           the start of the stop step, and the ratio r of (d) against the lower threshold of each pair of thresholds,
           with the bands of per_step and per_time
  grid     J_rho(2N)/J_rho(N) of the foci W_max and rho_min at the common records against t/T_A, with R_RES, R_GRID

The figures show what analyze_stop_a6.py and diag_stop_a6.py computed and add no criterion. Values that
stop_diag.json also holds (the replay series, the crossings of (d), the indicators of the last judged record, the
ratios of the grid) are recomputed from the npz files and checked against it. Needs numpy, matplotlib and LaTeX with
newtx (draw on the local machine).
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
import analyze_stop_a6 as AS   # noqa: E402

D = AS.D


def _load(path, alias):
    """A module from its file, so that tests/MHD_COMP_ISOTH/stages (which has its own gen_ic.py) stays off sys.path."""
    spec = importlib.util.spec_from_file_location(alias, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


fs = _load(HERE.parents[1] / 'MHD_COMP_ISOTH' / 'stages' / 'figstyle.py', 'figstyle_isoth')
plt = fs.setup()

NAMES = ('replay', 'parts', 'ind', 'cuts', 'd', 'grid')
NCOL = {32: fs.SERIES[0], 64: fs.SERIES[2], 128: fs.SERIES[3]}
F2COL = fs.SERIES[5]
ALS = {0.3: ':', 1.0: '-', 2.0: '--'}
GROUPS = (('cold', 0.3), ('cold', 1.0), ('cold', 2.0), ('hot', 1.0), ('hot', 2.0))
GCOL = {g: fs.SERIES[i] for i, g in enumerate(GROUPS)}
TOL = 1e-12


def close(x, ref, what):
    x = np.asarray(x, float)
    ref = np.asarray([np.nan if r is None else r for r in np.ravel(ref)], float).reshape(np.shape(ref))
    same_nan = np.isnan(x) == np.isnan(ref)
    assert np.all(same_nan), '%s: nan pattern differs from stop_diag.json' % what
    m = ~np.isnan(ref)
    if m.any():
        d = float(np.max(np.abs(x[m] - ref[m])/np.maximum(np.abs(ref[m]), 1e-300)))
        assert d <= TOL, '%s: relative difference %.3g from stop_diag.json' % (what, d)


def name(state, A, N, f=1):
    return '%s_A%g_N%d_f%d' % (state, A, N, f)


class Data:
    def __init__(self, path, runs=None):
        self.path = Path(path)
        self.res = json.load(open(self.path))
        self.runs = {s['case']: s for s in self.res['runs']}
        self.root = Path(runs) if runs else self.path.parent
        self._o = {}

    def o(self, case):
        if case not in self._o:
            self._o[case] = AS.load(self.root / case)
        return self._o[case]


def xstage(o):
    return o['rp_step'] - o['meta']['S'] + (o['rp_stage'] - 1)/3.0


def run_kw(cj):
    col = F2COL if cj['f'] == 2 else NCOL[cj['N']]
    return dict(color=col, ls=ALS[cj['A']], lw=fs.LW - (1 if cj['f'] == 2 else 0))


def style_handles():
    h = [plt.Line2D([], [], color=NCOL[N], lw=fs.LW, label=r'$N=%d$' % N) for N in (32, 64, 128)]
    h += [plt.Line2D([], [], color=F2COL, lw=fs.LW - 1, label=r'$N=64$, $\Delta t/2$')]
    h += [plt.Line2D([], [], color='k', lw=fs.LW - 1, ls=ALS[A], label=r'$A=%g$' % A) for A in (0.3, 1.0, 2.0)]
    return h


def group_handles(f2=False):
    h = [plt.Line2D([], [], color=GCOL[g], lw=fs.LW, label=r'%s, $A=%g$' % g) for g in GROUPS]
    if f2:
        h += [plt.Line2D([], [], color='k', lw=fs.LW - 1, ls='--', label=r'$\Delta t/2$')]
    return h


# ---------------------------------------------------------------- replay

def fig_replay(d):
    fig, ax = fs.panels(2, 3, w=7.6, h=6.0, sharex=True, hspace=0.12, wspace=0.32, top=1.1)
    n = 0
    for c, s in d.runs.items():
        r = s['replay']
        assert r is not None, c + ': no replay'
        o, cj = d.o(c), d.o(c)['cj']
        g = o['rp_glob']
        st = r['stages']
        close(g[:, 0], st['W_max'], c + ' W_max per stage')
        close(g[:, 1], st['D_min'], c + ' D_min per stage')
        close(g[:, 2], st['rho_min'], c + ' rho_min per stage')
        x = xstage(o)
        row = 0 if cj['state'] == 'hot' else 1
        kw = run_kw(cj)
        ok = np.nonzero(o['rp_ok'])[0]
        for k in range(3):
            a = ax[row, k]
            a.semilogy(x[ok], g[ok, k], **kw)
            if r['stop'] is not None:
                a.plot(x[ok[-1]], g[ok[-1], k], 'x', color=kw['color'], ms=fs.MS, mew=fs.MEW)
        n += 1
    assert n == 18, '%d runs' % n
    for k, lab in enumerate((r'$\max W$', r'$\min D$', r'$\min\rho$')):
        for row in range(2):
            ax[row, k].axvline(0, color='k', lw=1.2, ls=':')
            ax[row, k].set_ylabel(lab)
        ax[1, k].set_xlabel(r'$\mathrm{step}-S+(\mathrm{stage}-1)/3$')
    for row, st in enumerate(('hot', 'cold')):
        fs.tag(ax[row, 0], st)
    fig.legend(handles=style_handles(), loc='upper center', ncol=7, frameon=False, fontsize=fs.LEGEND_FONTSIZE,
               bbox_to_anchor=(0.5, 1.0))
    return fig


# ---------------------------------------------------------------- parts

def runs128(d):
    out = [name(st, A, 128) for st, A in GROUPS]
    assert all(c in d.runs for c in out), 'missing 128^3 runs'
    return out


def fig_parts(d):
    cases = runs128(d)
    fig, ax = fs.panels(2, len(cases), w=6.4, h=6.0, sharex='col', hspace=0.1, wspace=0.42, top=1.7)
    iW = D.RV.index('W')
    parts = (('flux_par', r'flux$/S_\parallel$', fs.SERIES[0], '-'),
             ('heat_par', r'heat $qW\boldsymbol{v}$$/S_\parallel$', fs.SERIES[1], '-'),
             ('diss_par', r'diss$/S_\parallel$', fs.SERIES[2], '-'))
    for j, c in enumerate(cases):
        s, o = d.runs[c], d.o(c)
        r = s['replay']
        cj = o['cj']
        dt = cj['dt']
        x = xstage(o)
        ok = np.nonzero(o['rp_ok'])[0]
        V = o['rp_vals']
        nrep = len(o['meta']['reps'])
        last = ok[-1]
        for nm in r['rv']:
            k = nrep if nm == 'W_argmax' else int(nm[3:])
            close(V[last, k, :], [r['rv'][nm]['vals'][q] for q in D.RV], c + ' rv ' + nm)
        a = ax[0, j]
        a.semilogy(x[ok], o['rp_glob'][ok, 0], color='k', lw=fs.LW, label=r'$\max W$')
        a.semilogy(x[ok], V[ok, 0, iW], color=fs.SERIES[3], lw=fs.LW - 1, ls='--', label=r'$W$ at rep0')
        a.set_title(r'%s, $A=%g$' % (cj['state'], cj['A']), fontsize=fs.FONTSIZE)
        b = ax[1, j]
        sp = V[ok, nrep, D.RV.index('Spar')]
        for q, lab, col, ls in parts:
            b.plot(x[ok], dt*V[ok, nrep, D.RV.index(q)]/sp, color=col, ls=ls, lw=fs.LW - 1, label=lab)
        dl = V[ok, nrep, D.RV.index('dlnD')] + V[ok, nrep, D.RV.index('dlnD_diss')]
        b.plot(x[ok], dt*dl, color=fs.SERIES[4], ls='--', lw=fs.LW - 1, label=r'$\partial_t\ln D$')
        b.set_yscale('symlog', linthresh=1e-2)
        b.axhline(0, color='k', lw=1)
        symticks(b)
        b.set_xlabel(r'$\mathrm{step}-S$')
        for a_ in (a, b):
            a_.axvline(0, color='k', lw=1.2, ls=':')
    ax[0, 0].set_ylabel(r'$W$')
    ax[1, 0].set_ylabel(r'$\Delta t\times$ rate at $\arg\max W$')
    h = ax[0, 0].get_legend_handles_labels()[0] + ax[1, 0].get_legend_handles_labels()[0]
    fig.legend(handles=h, loc='upper center', ncol=3, frameon=False, fontsize=fs.LEGEND_FONTSIZE,
               bbox_to_anchor=(0.5, 1.0))
    return fig


def symticks(a, lo=-2):
    """Ticks of a symlog axis at 0 and +-10^k, k = lo, lo + step, ..., with a step of 2 or 4 decades."""
    y0, y1 = a.get_ylim()
    top = int(np.ceil(np.log10(max(abs(y0), abs(y1), 10.0**lo))))
    step = 2 if top - lo <= 8 else 4
    t = [0.0] + [sg*10.0**k for k in range(lo, top + 1, step) for sg in (1, -1)]
    a.set_yticks(sorted(v for v in t if y0 <= v <= y1))
    a.yaxis.set_minor_locator(plt.NullLocator())


# ---------------------------------------------------------------- ind

def fig_ind(d):
    fig, ax = fs.panels(3, 4, w=6.4, h=5.2, sharex='row', hspace=0.38, wspace=0.42, top=0.8)
    cols = ((r'$J_\rho$', D.J_A, 'log'), (r'$\mathrm{HP}_{\ln D}$', D.HP_C, 'log'), (r'$\rho$', D.RHO_B, 'log'),
            (r'$W$', None, 'log'))
    for c, s in d.runs.items():
        o, cj = d.o(c), d.o(c)['cj']
        i = {32: 0, 64: 1, 128: 2}[cj['N']]
        j0 = len(D.DYN)
        jud = np.nonzero(o['judged'])[0]
        t = o['t'][jud]/cj['T_A']
        Jr = o['J'][jud, j0, :, 0].max(axis=1)
        ys = (Jr, o['HP'][jud, j0, 0], o['pv'][jud, j0, D.PV.index('rho')], o['pv'][jud, j0, D.PV.index('W')])
        la = s['foci']['rep0']['last']
        close([ys[0][-1], ys[1][-1], ys[2][-1], ys[3][-1]],
              [la['J']['rho'], la['HP']['lnD'], la['pv']['rho'], la['pv']['W']], c + ' rep0 last')
        kw = dict(color=GCOL[(cj['state'], cj['A'])], ls='--' if cj['f'] == 2 else '-', lw=fs.LW - 1, marker='o',
                  ms=4)
        for k, y in enumerate(ys):
            ax[i, k].plot(t, y, **kw)
            ax[i, k].plot(s['t_stop_TA'], y[-1], 'x', color=kw['color'], ms=fs.MS - 3, mew=fs.MEW)
    for i, N in enumerate((32, 64, 128)):
        for k, (lab, th, sc) in enumerate(cols):
            a = ax[i, k]
            a.set_yscale(sc)
            if th is not None:
                a.axhline(th, color='0.45', lw=1.5, ls=':')
            a.set_ylabel(lab)
            a.set_xlim(0, None)
        fs.tag(ax[i, 0], r'$N=%d$' % N, x=0.96, ha='right', y=0.12)
    for a in ax[2]:
        a.set_xlabel(r'$t/T_A$')
    fig.legend(handles=group_handles(f2=True), loc='upper center', ncol=6, frameon=False,
               fontsize=fs.LEGEND_FONTSIZE, bbox_to_anchor=(0.5, 1.0))
    return fig


# ---------------------------------------------------------------- cuts

def fig_cuts(d):
    cases = runs128(d)
    fig, ax = fs.panels(3, len(cases), w=6.0, h=5.0, sharex=True, hspace=0.12, wspace=0.42, top=0.8)
    off = np.arange(-D.HALF_CUT, D.HALF_CUT + 1)
    rows = (('lnrho', r'$\ln\rho$'), ('lnW', r'$\ln W$'), ('divv', r'$\nabla\cdot\mathbf{v}$'))
    for j, c in enumerate(cases):
        s, o = d.runs[c], d.o(c)
        cj = o['cj']
        j0 = len(D.DYN)
        jud = np.nonzero(o['judged'])[0]
        il = jud[-1]
        assert il == s['i_last']
        axis = s['foci']['rep0']['last']['J_axis']
        sel = jud[-3:]
        for q, i in enumerate(sel):
            cut = o['cuts'][i, j0, axis]
            al = (0.3, 0.6, 1.0)[q + 3 - len(sel)]
            for k, (nm, _) in enumerate(rows):
                ax[k, j].plot(off, cut[D.CUTS.index(nm)], color=fs.SERIES[3], alpha=al, lw=fs.LW - 1, marker='o',
                              ms=4, label=r'$t/T_A=%.4f$' % (o['t'][i]/cj['T_A']))
            assert np.isclose(cut[D.CUTS.index('lnrho'), D.HALF_CUT], np.log(o['pv'][i, j0, D.PV.index('rho')]),
                              rtol=0, atol=1e-12), c + ' cut centre'
        ax[0, j].set_title(r'%s, $A=%g$, axis %s' % (cj['state'], cj['A'], 'xyz'[axis]), fontsize=fs.FONTSIZE - 4)
        ax[2, j].set_xlabel('cell offset')
        fs.legend(ax[0, j], loc='best', fontsize=fs.LEGEND_FONTSIZE - 6)
    for k, (_, lab) in enumerate(rows):
        ax[k, 0].set_ylabel(lab)
    return fig


# ---------------------------------------------------------------- d

def fig_d(d):
    fig, ax = fs.panels(1, 3, w=7.4, wspace=0.32, top=0.9)
    a, b, e = ax[0]
    lo, hi = 2**-AS.TOL_D, 2**AS.TOL_D
    e.axhspan(lo, hi, color=fs.GRAY, alpha=0.25, lw=0)
    e.axhspan(2*lo, 2*hi, color=fs.GRAY, alpha=0.25, lw=0)
    for p in d.res['pairs_d']:
        assert 'missing' not in p, 'pair %s %g missing' % (p['state'], p['A'])
        col = GCOL[(p['state'], p['A'])]
        for f, ls in ((1, '-'), (2, '--')):
            c = name(p['state'], p['A'], 64, f)
            o = d.o(c)
            cj = o['cj']
            S = o['meta']['S']
            cr = AS.crossings(o['cons'], cj['dt'])
            ref = p['cross%d' % f]
            assert cr == {float(k): v for k, v in ref.items()}, c + ' crossings'
            n = np.rint(o['cons'][:, 0]/cj['dt'])
            W = o['cons'][:, AS.W_COL]
            a.semilogy(n - S, W, color=col, ls=ls, lw=fs.LW - 1)
            b.semilogy((o['cons'][:, 0] - (S - 1)*cj['dt'])/cj['T_A'], W, color=col, ls=ls, lw=fs.LW - 1)
        rows = [x for x in p['rows'] if x['ratio'] is not None]
        for x in rows:
            assert x['ratio'] == x['dn2']/x['dn1']
        rows = [x for x in rows if x['ratio'] > 0]     # r = 0 (dn2 = 0) is listed in stop_diag.json, not plotted
        e.plot([x['lo'] for x in rows], [x['ratio'] for x in rows], 'o-', color=col, lw=fs.LW - 1, ms=fs.MS - 5)
    a.set_xlabel(r'$n-S$')
    b.set_xlabel(r'$(t-t_S)/T_A$')
    for q in (a, b):
        q.set_ylabel(r'$\max W$')
    a.set_xlim(-200, 5)
    b.set_xlim(-0.2, 0.01)
    e.set_xscale('log')
    e.set_yscale('log')
    e.set_xlabel(r'lower threshold of $\max W$')
    e.set_ylabel(r'$r=\Delta n(\Delta t/2)/\Delta n(\Delta t)$')
    fs.logticks(e.yaxis, [0.5, 1, 2, 4])
    for q, t in ((a, '(a)'), (b, '(b)'), (e, '(c)')):
        fs.tag(q, t)
    h = [plt.Line2D([], [], color=GCOL[g], lw=fs.LW, label=r'%s, $A=%g$' % g) for g in AS.PAIRS]
    h += [plt.Line2D([], [], color='k', lw=fs.LW - 1, ls=ls, label=lab) for ls, lab in (('-', r'$\Delta t$'),
                                                                                       ('--', r'$\Delta t/2$'))]
    fig.legend(handles=h, loc='upper center', ncol=5, frameon=False, fontsize=fs.LEGEND_FONTSIZE,
               bbox_to_anchor=(0.5, 1.0))
    return fig


# ---------------------------------------------------------------- grid

def fig_grid(d):
    fig, ax = fs.panels(1, 2, sharey=True, wspace=0.08, top=0.9)
    mk = {32: 'o', 64: 's'}
    for g in d.res['grid']:
        col = GCOL[(g['state'], g['A'])]
        o1, o2 = d.o(name(g['state'], g['A'], g['N'])), d.o(name(g['state'], g['A'], g['N2']))
        for k, fn in enumerate(AS.GRID_FOCI):
            j = D.DYN.index(fn)
            i = np.array([r['i'] for r in g['rows']], int)
            if not len(i):
                continue
            with np.errstate(invalid='ignore'):        # t = 0: J = 0 in both runs (None in stop_diag.json)
                rr = o2['J'][i, j, :, 0].max(axis=1)/o1['J'][i, j, :, 0].max(axis=1)
            close(rr, [r[fn]['ratio'] for r in g['rows']], '%s %g %d grid ratio %s' % (g['state'], g['A'], g['N'], fn))
            ax[0, k].plot([r['t_TA'] for r in g['rows']], rr, marker=mk[g['N']], color=col, lw=fs.LW - 1,
                          ls='-' if g['N'] == 32 else '--', ms=fs.MS - 6)
    for k, fn in enumerate(AS.GRID_FOCI):
        a = ax[0, k]
        a.axhline(D.R_RES, color='0.45', lw=1.5, ls='-.')
        a.axhline(D.R_GRID, color='0.45', lw=1.5, ls=':')
        a.set_xlabel(r'$t/T_A$')
        a.set_title(r'focus at %s' % {'W_max': r'$\max W$', 'rho_min': r'$\min\rho$'}[fn], fontsize=fs.FONTSIZE)
        a.set_yscale('log')
    ax[0, 0].set_ylabel(r'$J_\rho(2N)/J_\rho(N)$')
    h = group_handles() + [plt.Line2D([], [], color='k', lw=fs.LW - 1, ls=ls, marker=m, label=lab)
                           for ls, m, lab in (('-', 'o', '32/64'), ('--', 's', '64/128'))]
    fig.legend(handles=h, loc='upper center', ncol=7, frameon=False, fontsize=fs.LEGEND_FONTSIZE - 2,
               bbox_to_anchor=(0.5, 1.0))
    return fig


FIGS = dict(replay=fig_replay, parts=fig_parts, ind=fig_ind, cuts=fig_cuts, d=fig_d, grid=fig_grid)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--json', default=str(AS.RUNS / 'stop_diag.json'))
    ap.add_argument('--runs')
    ap.add_argument('--only', default=','.join(NAMES))
    a = ap.parse_args()
    d = Data(a.json, a.runs)
    for nm in a.only.split(','):
        fs.save(FIGS[nm](d), str(TEST), 'a6stop_' + nm)


if __name__ == '__main__':
    main()
