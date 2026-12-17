#!/usr/bin/env python3
"""Figures of A4 and A5 of SRMHD_COMP_ISOTH (tests/SRMHD_COMP_ISOTH/README.md, ### A4、A5（TSUBAME）) in the style of
the MHD_COMP_ISOTH paper (tests/MHD_COMP_ISOTH/stages/figstyle.py).

    python3 plot_a4a5.py [--runs DIR] [--only NAME,...]      (default tests/SRMHD_COMP_ISOTH/runs/a4a5, all figures)

writes tests/SRMHD_COMP_ISOTH/fig/a4a5_<NAME>.pdf for NAME in
  a4a_dt      A4a: max|col 6| and max|col 12| of budget.dat against dt (hot, cold; N = 16, open, is a record only)
  a4b_limit   A4b: Delta(eps) of the two Fortran models and of the numpy copy against eps
  a5a_amp     A5a: |c(1, 1, 0)| and |c|/a^2 at t = T_A against a
  a5b_spec    A5b: layer energy at T_A/2 against |k|_inf; energy-weighted mean k_perp and k_par against t
  a5b_kmap    A5b, 128^3: spec2d of reduced.npz over the scales squared, summed over the 7 fields (k = 0 left
              out), at t = 0 and T_A/2; bins without energy are drawn at the bottom of the colour scale
  a5b_slices  A5b, 128^3: rho and B_y on y = 0 at t = 0 and T_A/2 (ic/ and restart/, recovered with srmhd_rhs3d)
  a5b_budget  A5b: cumulative energy terms of budget.dat (heat bath, dissipation, res_N, err_t) over E_0 - M_0
  round       every run: the quantities judged at the rounding level (momentum, mass col 4, div B, state and
              budget.dat against the numpy copy), with the thresholds of the README; the div B of the parent runs
              of A4b is a record only

The figures show quantities that analyze_a4a5.py judged or recorded and add no criterion. Where summary.json
(written by analyze_a4a5.py) holds a plotted value, the value recomputed here is checked against it. The four
energy terms of a5b_budget add up to col 7 of budget.dat by the definition of err_t (col 12 = 7 - 8 - 11, col 8 = 9 +
10); their time integral is checked against the change of E in conservation.dat, which checks that the columns are
read as intended. Needs numpy, matplotlib and LaTeX with newtx (draw on a local machine; ps1 has no newtx).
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
import analyze_a4a5 as A      # noqa: E402
import gen_ic as G            # noqa: E402
import srmhd_rhs3d as S3      # noqa: E402


def _load(path, alias):
    """A module from its file, so that tests/MHD_COMP_ISOTH/stages (which has its own gen_ic.py) stays off sys.path."""
    spec = importlib.util.spec_from_file_location(alias, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


fs = _load(HERE.parents[1] / 'MHD_COMP_ISOTH' / 'stages' / 'figstyle.py', 'figstyle_isoth')
plt = fs.setup()

NAMES = ('a4a_dt', 'a4b_limit', 'a5a_amp', 'a5b_spec', 'a5b_kmap', 'a5b_slices', 'a5b_budget', 'round')
NCOL = {16: fs.SERIES[0], 32: fs.SERIES[1], 64: fs.SERIES[2], 128: fs.SERIES[3]}
STATE = {'hot': fs.SERIES[5], 'cold': fs.SERIES[3]}
TOL_SUM = 1e-12          # recomputed values against summary.json (relative)
TOL_CLOSE = 1e-10        # a5b_budget: sum of the terms against Delta E, over E_0 - M_0


def entries(summary, test):
    return {e['case']: e for e in summary[test]}


def case_json(runs, test, case):
    return json.load(open(runs / test / case / 'case.json'))


def close(x, ref, what):
    x, ref = np.asarray(x, float), np.asarray(ref, float)
    d = float(np.max(np.abs(x - ref)/np.maximum(np.abs(ref), 1e-300)))
    assert d <= TOL_SUM, '%s: relative difference %.3g from summary.json' % (what, d)


# ---------------------------------------------------------------- A4a

def fig_a4a_dt(runs, summary):
    e = entries(summary, 'a4a')
    fig, ax = fs.panels(1, 2, sharey=True, wspace=0.08)
    for j, st in enumerate(('hot', 'cold')):
        a = ax[0, j]
        for N in (16, 32, 64):
            cs = sorted((c for c in e if c.startswith('%s_N%d_f' % (st, N))), key=lambda c: int(c.split('_f')[1]))
            dt = np.array([case_json(runs, 'a4a', c)['dt'] for c in cs])
            for key, mk in (('max6', 'o'), ('max12', 's')):
                y = np.array([e[c][key] for c in cs])
                a.loglog(dt, y, mk + '-', color=NCOL[N], lw=fs.LW, ms=fs.MS, mew=fs.MEW,
                         mfc='none' if N == 16 else NCOL[N])
        dts = sorted({case_json(runs, 'a4a', c)['dt'] for c in e if c.startswith(st + '_N32_f')})
        y0 = e['%s_N32_f4' % st]['max12']
        fs.slope(a, dts[0], dts[-1], y0/3, 3, r'$\propto\Delta t^3$')
        a.set_xlabel(r'$\Delta t$')
        fs.tag(a, '(%s) %s' % ('ab'[j], st))
        a.set_xlim(dts[0]/1.6, dts[-1]*2.4)
    ax[0, 0].set_ylabel(r'$\max_n|\cdot|$')
    h = [plt.Line2D([], [], color=NCOL[N], lw=fs.LW, marker='o', ms=fs.MS, mew=fs.MEW,
                    mfc='none' if N == 16 else NCOL[N], label=r'$N=%d$%s' % (N, ' (record)' if N == 16 else ''))
         for N in (16, 32, 64)]
    h += [plt.Line2D([], [], color='k', ls='none', marker=m, ms=fs.MS, mew=fs.MEW, mfc='none', label=l)
          for m, l in (('o', r'$\mathrm{err}_M$ (col 6)'), ('s', r'$\mathrm{err}_t$ (col 12)'))]
    fs.legend(ax[0, 1], handles=h, loc='lower right')
    return fig


# ---------------------------------------------------------------- A4b

def fig_a4b_limit(runs, summary):
    lim = entries(summary, 'a4b')['limit']
    keys = sorted(lim['delta'], key=float)                      # eps = 0.025, 0.05, 0.1, 0.2
    eps = np.array([float(k) for k in keys])
    d = np.array([lim['delta'][k] for k in keys])
    dn = np.array([lim['delta_numpy'][k] for k in keys])
    close(d[2]/d[1], lim['r1'], 'A4b r1')                       # Delta(0.1)/Delta(0.05)
    close(d[1]/d[0], lim['r2'], 'A4b r2')                       # Delta(0.05)/Delta(0.025)
    fig, ax = fs.panels(1, 1)
    a = ax[0, 0]
    a.loglog(eps, d, 'o-', color=fs.SERIES[4], lw=fs.LW, ms=fs.MS, mew=fs.MEW, label='Fortran')
    a.loglog(eps, dn, 'x', color='k', ms=fs.MS + 4, mew=fs.MEW, label='numpy copy')
    fs.slope(a, eps[0], eps[-1], d[0]/2.5, 2, r'$\propto\varepsilon^2$')
    a.set_xlabel(r'$\varepsilon$')
    a.set_ylabel(r'$\Delta(\varepsilon)$')
    a.set_xlim(eps[0]/1.5, eps[-1]*2.2)
    fs.logticks(a.xaxis, list(eps))
    fs.legend(a, loc='upper left')
    return fig


# ---------------------------------------------------------------- A5a

def fig_a5a_amp(runs, summary):
    e = entries(summary, 'a5a')
    fig, ax = fs.panels(1, 2, wspace=0.35)
    for st in ('hot', 'cold'):
        cs = sorted((c for c in e if c.startswith(st + '_a')), key=lambda c: float(c.split('_a')[1]))
        amp = np.array([case_json(runs, 'a5a', c)['a'] for c in cs])
        c110 = np.array([e[c]['c110'] for c in cs])
        kw = dict(color=STATE[st], lw=fs.LW, ms=fs.MS, mew=fs.MEW, label=st)
        ax[0, 0].loglog(amp, c110, 'o-', **kw)
        ax[0, 1].semilogx(amp, c110/amp**2, 'o-', **kw)
    fs.slope(ax[0, 0], 0.025, 0.1, 1.2e-3/2.2, 2, r'$\propto a^2$')
    ax[0, 0].set_xlabel(r'$a$')
    ax[0, 0].set_ylabel(r'$|c_{(1,1,0)}|$')
    ax[0, 1].set_xlabel(r'$a$')
    ax[0, 1].set_ylabel(r'$|c_{(1,1,0)}|/a^2$')
    fs.logticks(ax[0, 1].xaxis, [0.025, 0.05, 0.1])
    fs.logticks(ax[0, 0].xaxis, [0.025, 0.05, 0.1])
    ax[0, 0].set_xlim(0.02, 0.17)
    ax[0, 1].set_xlim(0.02, 0.125)
    fs.tag(ax[0, 0], '(a)')
    fs.tag(ax[0, 1], '(b)')
    fs.legend(ax[0, 0], loc='lower right')
    return fig


# ---------------------------------------------------------------- A5b

def a5b_runs(runs):
    out = {}
    for N in (32, 64, 128):
        cj = case_json(runs, 'a5b', 'N%d_f1' % N)
        out[N] = (runs / 'a5b' / ('N%d_f1' % N), cj, np.load(runs / 'a5b' / ('N%d_f1' % N) / 'reduced.npz'))
    return out


def fig_a5b_spec(runs, summary):
    e = entries(summary, 'a5b')
    rr = a5b_runs(runs)
    fig, ax = fs.panels(1, 2, wspace=0.35)
    a, b = ax[0, 0], ax[0, 1]
    for N, (run, cj, r) in rr.items():
        s2 = A.svec(cj['scales'])[:, 0, 0, 0]**2
        le = (r['layer']/s2[None, :, None]).sum(1)
        kc = cj['k_c']
        lay = le[:, kc]/le[:, kc//2]
        close(lay.max(), e['N%d_f1' % N]['layer_max'], 'A5b N%d layer_max' % N)
        kpe, kpa = A.spectral_means(r['spec2d'], cj['scales'])
        close(kpe, e['N%d_f1' % N]['kperp_mean'], 'A5b N%d kperp_mean' % N)
        close(kpa, e['N%d_f1' % N]['kpar_mean'], 'A5b N%d kpar_mean' % N)
        ell = np.arange(1, le.shape[1])
        a.semilogy(ell, le[-1, 1:], '-', color=NCOL[N], lw=fs.LW, label=r'$N=%d$' % N)
        a.axvline(kc, color=NCOL[N], lw=1.5, ls='--')
        a.axvline(kc//2, color=NCOL[N], lw=1.5, ls=':')
        x = r['t']/cj['T_A']
        b.plot(x, kpe, 'o-', color=NCOL[N], lw=fs.LW, ms=fs.MS - 4, mew=fs.MEW)
        b.plot(x, kpa, 's--', color=NCOL[N], lw=fs.LW, ms=fs.MS - 4, mew=fs.MEW, mfc='none')
    a.set_xscale('log')
    a.set_xlabel(r'$|\mathbf{k}|_\infty$')
    a.set_ylabel(r'layer energy at $t=T_A/2$')
    a.set_xlim(0.9, 70)
    fs.logticks(a.xaxis, [1, 10, 64])
    h = a.get_legend_handles_labels()[0]
    h += [plt.Line2D([], [], color='k', lw=1.5, ls='--', label=r'$k_c$'),
          plt.Line2D([], [], color='k', lw=1.5, ls=':', label=r'$k_c/2$')]
    fs.legend(a, handles=h, loc='lower left')
    b.set_xlabel(r'$t/T_A$')
    b.set_ylabel(r'mean wavenumber')
    h = [plt.Line2D([], [], color='k', lw=fs.LW, marker='o', ms=fs.MS - 4, label=r'$\langle k_\perp\rangle$'),
         plt.Line2D([], [], color='k', lw=fs.LW, ls='--', marker='s', ms=fs.MS - 4, mfc='none',
                    label=r'$\langle k_\parallel\rangle$')]
    fs.legend(b, handles=h, loc='center right')
    fs.tag(a, '(a)', x=0.96, ha='right')
    fs.tag(b, '(b)')
    return fig


def fig_a5b_kmap(runs, summary):
    run, cj, r = a5b_runs(runs)[128]
    s2 = A.svec(cj['scales'])[:, 0, 0, 0]**2
    sp = (r['spec2d']/s2[None, :, None, None]).sum(1)          # (record, k_perp, |k_z|)
    sp[:, 0, 0] = 0.0
    vmax = np.log10(sp.max())
    vmin = vmax - 32
    lg = np.log10(np.maximum(sp, 10.0**vmin))
    fig, ax = fs.panels(1, 2, w=8.6, h=7.4, sharey=True, wspace=0.08, right=2.4, top=0.9)
    for j, (i, lab) in enumerate(((0, r'$t=0$'), (-1, r'$t=T_A/2$'))):
        a = ax[0, j]
        im = a.pcolormesh(np.arange(lg.shape[1] + 1) - 0.5, np.arange(lg.shape[2] + 1) - 0.5, lg[i].T,
                          cmap=fs.parula(), vmin=vmin, vmax=vmax, shading='flat', rasterized=True)
        a.axvline(cj['k_c'], color='w', lw=1.5, ls='--')
        a.axhline(cj['k_c'], color='w', lw=1.5, ls='--')
        a.set_xlabel(r'$k_\perp$')
        a.set_title(lab, fontsize=fs.FONTSIZE)
        a.set_xlim(-0.5, 91.5)
        a.set_ylim(-0.5, 64.5)
    ax[0, 0].set_ylabel(r'$|k_z|$')
    fs.colorbar(fig, ax[0, 1], im, r'$\log_{10}\mathcal{E}$')
    return fig


def fig_a5b_slices(runs, summary):
    run, cj, r = a5b_runs(runs)[128]
    g = G.Grid(*cj['grid'])
    m = S3.Map(g, cj['theta'], None)
    out = []
    for path in (run / 'ic', run / 'restart'):
        u, tt = A.read_state(path, g)
        p = m.prim(u)
        out.append((p['rho'][:, :, 0], p['B'][1][:, :, 0], tt))
    assert abs(out[0][2]) == 0.0 and abs(out[1][2]/cj['t_end'] - 1) <= 1e-11, 'times of ic/ and restart/'
    fig, ax = fs.maps(2, 2, labels=('x', 'z'), side=5.6, margin=(1.5, 3.4, 1.1, 1.0))
    for j, (rho, by, tt) in enumerate(out):
        ax[0, j].set_title(r'$t=0$' if j == 0 else r'$t=T_A/2$', fontsize=fs.FONTSIZE)
    lim_r = (min(o[0].min() for o in out), max(o[0].max() for o in out))
    lim_b = max(np.abs(o[1]).max() for o in out)
    for j, (rho, by, tt) in enumerate(out):
        im_r = fs.image(ax[0, j], rho, cmap=fs.parula(), vmin=lim_r[0], vmax=lim_r[1])
        im_b = fs.image(ax[1, j], by, cmap='RdBu_r', vmin=-lim_b, vmax=lim_b)
    fs.colorbar(fig, ax[0, 1], im_r, r'$\rho$')
    fs.colorbar(fig, ax[1, 1], im_b, r'$B_y$')
    return fig


def fig_a5b_budget(runs, summary):
    rr = a5b_runs(runs)
    fig, ax = fs.panels(1, 3, sharey=True, wspace=0.08, top=0.9)
    terms = ((8, 'heat bath', fs.SERIES[5], '-'), (10, 'dissipation', fs.SERIES[1], '-'),
             (11, r'$\mathrm{err}_t$ (time)', fs.SERIES[2], '--'), (9, r'$\mathrm{res}_N$ (space)', 'k', ':'))
    for j, (N, (run, cj, r)) in enumerate(rr.items()):
        bud = A.cat_table(run, 'budget.dat')
        cons = A.dedup_t(A.cat_table(run, 'conservation.dat'))[0]
        dt = bud[:, 1]
        Ed0 = cons[0, 7] - cons[0, 2]
        t = (bud[:, 0] + dt)/cj['T_A']
        tot = np.cumsum((bud[:, 8] + bud[:, 9] + bud[:, 10] + bud[:, 11])*dt)
        gap = float(np.abs(tot - (cons[1:, 7] - cons[0, 7])).max()/Ed0)
        assert gap <= TOL_CLOSE, 'A5b N%d: terms against Delta E %.3g' % (N, gap)
        a = ax[0, j]
        for col, lab, c, ls in terms:
            y = np.abs(np.cumsum(bud[:, col]*dt))/Ed0
            a.semilogy(t, np.where(y > 0, y, np.nan), ls, color=c, lw=fs.LW, label=lab)
        a.set_xlabel(r'$t/T_A$')
        a.set_title(r'$N=%d$' % N, fontsize=fs.FONTSIZE)
        a.set_xlim(0, 0.5)
        print('a5b_budget N%d: |sum of terms - Delta E|/(E_0 - M_0) <= %.2e' % (N, gap))
    ax[0, 0].set_ylabel(r'$|\int_0^t\cdot\,dt|/(E_0-M_0)$')
    ax[0, 0].set_ylim(1e-18, 1e-1)
    fs.legend(ax[0, 0], loc='lower right')
    return fig


# ---------------------------------------------------------------- rounding level

def fig_round(runs, summary):
    cats = (('momentum', 'err_P', 1e-12), ('mass (col 4)', 'err_MN', 1e-12), (r'$\nabla\cdot\mathbf{B}$', 'divb', 1e-12),
            ('state vs copy', 'pred_dU', 1e-10), ('budget vs copy', 'pred_budget', 1e-10))
    tests = (('a4a', 'A4a', fs.SERIES[0]), ('a4b', 'A4b', fs.SERIES[4]), ('a5a', 'A5a', fs.SERIES[5]),
             ('a5b', 'A5b', fs.SERIES[2]))
    fig, ax = fs.panels(1, 1, w=15, h=7.2)
    a = ax[0, 0]
    rng = np.random.default_rng(0)
    n_runs = set()
    for k, (test, lab, c) in enumerate(tests):
        for e in summary[test]:
            if 'err_P' not in e and 'parent_divb' not in e:
                continue
            n_runs.add((test, e['case']))
            parent = e['case'].startswith('parent')
            for i, (_, key, _) in enumerate(cats):
                key2 = {'divb': 'parent_divb'}.get(key, key) if parent else key
                if key2 not in e or e[key2] is None:
                    continue
                x = i + (k - 1.5)*0.17 + rng.uniform(-0.05, 0.05)
                a.semilogy(x, max(e[key2], 1e-300), 'D' if parent else 'o', color=c, ms=fs.MS - 5, mew=2,
                           mfc='none' if parent else c)
    assert len(n_runs) == 32, '%d runs in summary.json' % len(n_runs)
    for i, (_, _, th) in enumerate(cats):
        a.plot([i - 0.45, i + 0.45], [th, th], 'k--', lw=2)
    a.set_xticks(range(len(cats)))
    a.set_xticklabels([c[0] for c in cats])
    a.tick_params(axis='x', which='both', top=False, bottom=False)
    a.set_xlim(-0.6, len(cats) - 0.4)
    a.set_ylim(1e-28, 1e-8)
    a.set_ylabel('error')
    h = [plt.Line2D([], [], color=c, ls='none', marker='o', ms=fs.MS - 5, label=lab) for _, lab, c in tests]
    h += [plt.Line2D([], [], color=fs.SERIES[4], ls='none', marker='D', ms=fs.MS - 5, mfc='none', mew=2,
                     label=r'A4b parent ($\nabla\cdot\mathbf{B}$ recorded)'),
          plt.Line2D([], [], color='k', ls='--', lw=2, label='threshold')]
    fs.legend(a, handles=h, loc='lower center', ncol=3)
    return fig


FIGS = dict(a4a_dt=fig_a4a_dt, a4b_limit=fig_a4b_limit, a5a_amp=fig_a5a_amp, a5b_spec=fig_a5b_spec,
            a5b_kmap=fig_a5b_kmap, a5b_slices=fig_a5b_slices, a5b_budget=fig_a5b_budget, round=fig_round)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--runs', default=str(TEST / 'runs' / 'a4a5'))
    ap.add_argument('--only', default=','.join(NAMES))
    o = ap.parse_args()
    runs = Path(o.runs)
    summary = json.load(open(runs / 'summary.json'))
    for name in o.only.split(','):
        fs.save(FIGS[name](runs, summary), str(TEST), 'a4a5_' + name)


if __name__ == '__main__':
    main()
