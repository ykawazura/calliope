#!/usr/bin/env python3
"""Extract and plot the fixed-B low-beta Mach scan without changing its criteria.

    python plot_lowbeta_mach.py extract ROOT --out timeseries.json
    python plot_lowbeta_mach.py plot timeseries.json --outdir FIGDIR

Extraction uses numpy only. The inherited schema-2 energy normalization is
unchanged, though this figure displays density and CFL limits. Stored samples,
checkpoint classifications and chunk boundaries do not establish convergence.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

import plot_lowbeta as base
from analyze_stage1 import load, run_dirs


BETAS = (0.1, 0.01)
COLORS = {1.5: '#0072B2', 2.0: '#D55E00'}
STYLES = {64: '--', 128: '-'}
LIMIT_RATIO = 0.1


def require(condition, message):
    if not condition:
        raise ValueError(message)


def calibration_limit(case, info):
    path = case / 'calibration.json'
    if not path.exists():
        return None
    measured = json.loads(path.read_text())
    value = measured.get('initial_limit')
    require(isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value) and value > 0,
            'invalid initial calibration limit: ' + case.name)
    for key in ('beta0', 'Ms', 'N'):
        require(measured.get(key) == info[key], 'calibration metadata mismatch: ' + case.name)
    digest = hashlib.sha256((case / 'generated.md5').read_bytes()).hexdigest()
    require(measured.get('ic_manifest_sha256') == digest, 'calibration IC hash mismatch: ' + case.name)
    return float(value)


def extract(root):
    root = Path(root)
    data = base.extract(root)
    require(data.get('schema_version') == 2, 'the inherited energy schema must be 2')
    data.update(study='lowbeta_mach', mach_plot_version=1, min_limit_ratio=LIMIT_RATIO,
                sampling_note=('Density lines connect stored conservation samples; CFL lines connect '
                               'stage-1 samples. Intermediate extrema are not sampled. '
                               'This figure has no spatial-convergence verdict.'))
    criteria = root / 'mach_criteria.json'
    if criteria.exists():
        frozen = json.loads(criteria.read_text())
        require(math.isclose(float(frozen['min_limit_ratio']), LIMIT_RATIO, rel_tol=1e-13),
                'the frozen CFL-limit threshold differs from the plotted threshold')
    for item in data['series']:
        case = root / item['case']
        info = json.loads((case / 'case.json').read_text())
        require(info.get('study') == 'lowbeta_mach', 'unexpected study: ' + case.name)
        require(item['beta0'] in BETAS and info['Ms'] in COLORS and item['N'] in STYLES,
                'unexpected beta, Mach number or resolution: ' + case.name)
        item.update(Ms=float(info['Ms']), initial_limit=None, cfl_t_over_tau0=[], cfl_limit=[],
                    cfl_limit_ratio=[], chunk_boundaries_over_tau0=[],
                    outcome='complete_unjudged' if item['complete'] else 'incomplete', stop_reason=None)
        checkpoint = case / 'checkpoint_summary.json'
        if checkpoint.exists():
            summary = json.loads(checkpoint.read_text())
            recorded = summary.get('info', {})
            require(all(recorded.get(key) == info[key] for key in ('beta0', 'Ms', 'N')),
                    'checkpoint metadata mismatch: ' + case.name)
            item['outcome'] = summary.get('outcome', 'incomplete')
            item['stop_reason'] = summary.get('stop_reason')
        limit0 = calibration_limit(case, info)
        item['initial_limit'] = limit0
        arrays, boundaries = [], []
        for directory in run_dirs(str(case)):
            table = load(str(Path(directory) / 'cfl.dat'))
            if table is None:
                continue
            require(table.shape[1] >= 17 and np.all(np.isfinite(table)),
                    'invalid CFL diagnostics: ' + case.name)
            require(np.all(table[:, 2:4] > 0), 'nonpositive CFL limit: ' + case.name)
            if arrays and table[0, 0] > 0:
                boundaries.append(float(table[0, 0]/item['tau0']))
            arrays.append(table)
        if not arrays:
            item['cfl_note'] = 'no stored CFL samples'
            continue
        table = np.concatenate(arrays)
        require(np.all(np.diff(table[:, 0]) >= 0), 'nonmonotone CFL timestamps: ' + case.name)
        # A continued/repeated endpoint keeps the later row and its updated dt.
        keep = np.r_[np.diff(table[:, 0]) > 0, True]
        table = table[keep]
        limits = np.minimum(table[:, 2], table[:, 3])
        item['cfl_t_over_tau0'] = (table[:, 0]/item['tau0']).tolist()
        item['cfl_limit'] = limits.tolist()
        item['chunk_boundaries_over_tau0'] = sorted(set(boundaries))
        if limit0 is None:
            item['cfl_note'] = 'CFL samples exist but calibration.json is missing; ratios were not inferred'
        else:
            ratios = limits/limit0
            require(np.all(np.isfinite(ratios)), 'non-finite normalized CFL limit: ' + case.name)
            item['cfl_limit_ratio'] = ratios.tolist()
    return data


def endpoint_marker(item):
    if item.get('outcome') == 'fail':
        return 'D'
    if item.get('outcome') == 'cost_limit' or item.get('stop_reason') in ('wall_budget', 'dt_limit'):
        return 's'
    if not item.get('complete') or item.get('outcome') in ('checkpoint', 'incomplete'):
        return 'x'
    return None


def plot(data, outdir):
    require(data.get('schema_version') == 2 and data.get('study') == 'lowbeta_mach',
            'extract Mach-scan schema-2 series before plotting')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    style = {'font.size': 10, 'axes.labelsize': 10, 'axes.titlesize': 10,
             'xtick.direction': 'in', 'ytick.direction': 'in',
             'xtick.top': True, 'ytick.right': True, 'text.usetex': False,
             'savefig.dpi': 180, 'pdf.fonttype': 42}
    with plt.rc_context(style):
        fig, axes = plt.subplots(2, 2, figsize=(9.3, 6.8), sharex=True, sharey='col')
        missing = []
        for row, beta in enumerate(BETAS):
            for axis in axes[row]:
                axis.set_yscale('log')
                axis.tick_params(which='both', direction='in', top=True, right=True)
                axis.grid(True, which='major', color='0.88', linewidth=0.5)
            axes[row, 0].set_ylabel(r'$\beta_0=%g$' % beta + '\n' + r'$\min\rho$')
            axes[row, 1].set_ylabel(r'$\Delta t_{\rm limit}/\Delta t_{{\rm limit},0}$')
            axes[row, 1].axhline(LIMIT_RATIO, color='0.35', linestyle=':', linewidth=1.0)
            items = sorted((r for r in data['series'] if r['beta0'] == beta), key=lambda r: (r['Ms'], r['N']))
            for item in items:
                require(item['Ms'] in COLORS and item['N'] in STYLES, 'unsupported plotted case')
                color = COLORS[item['Ms']]
                kwargs = dict(color=color, linestyle=STYLES[item['N']], linewidth=1.4)
                marker = endpoint_marker(item)
                any_samples = False
                for axis, xkey, ykey in ((axes[row, 0], 't_over_tau0', 'rho_min'),
                                          (axes[row, 1], 'cfl_t_over_tau0', 'cfl_limit_ratio')):
                    x = np.asarray(item.get(xkey, []), dtype=float)
                    y = np.asarray(item.get(ykey, []), dtype=float)
                    if not len(y):
                        continue
                    require(len(x) == len(y) and np.all(np.isfinite(x)) and
                            np.all(np.isfinite(y)) and np.all(y > 0),
                            'nonpositive or invalid samples cannot be displayed on logarithmic axes')
                    any_samples = True
                    axis.plot(x, y, **kwargs)
                    if marker:
                        axis.plot(x[-1], y[-1], color=color, marker=marker, markersize=5,
                                  markerfacecolor='none' if marker in ('s', 'D') else color,
                                  markeredgewidth=1.1, linestyle='none')
                    for boundary in item.get('chunk_boundaries_over_tau0', []):
                        if x[0] <= boundary <= x[-1]:
                            axis.plot([boundary], [0.025], color=color, marker='|', markersize=5,
                                      transform=axis.get_xaxis_transform(), linestyle='none', alpha=0.65)
                if not any_samples:
                    missing.append(r'$\beta_0=%g$, $M_s=%g$, $N=%d$' % (beta, item['Ms'], item['N']))
            if not any(len(item.get('rho_min', [])) for item in items):
                axes[row, 0].text(0.5, 0.5, 'No stored density samples', ha='center', va='center',
                                  transform=axes[row, 0].transAxes, color='0.4')
            if not any(len(item.get('cfl_limit_ratio', [])) for item in items):
                axes[row, 1].text(0.5, 0.5, 'No calibrated CFL samples', ha='center', va='center',
                                  transform=axes[row, 1].transAxes, color='0.4')
        axes[0, 0].set_title('Stored density minima')
        axes[0, 1].set_title('CFL-limit ratio')
        # Keep the planned two-turnover interval visible even if every run
        # stops early, and leave room for endpoint markers at the right edge.
        xmax = max([2.0] + [float(max(item.get(key, [0.0]) or [0.0]))
                             for item in data['series']
                             for key in ('t_over_tau0', 'cfl_t_over_tau0')])
        for axis in axes.flat:
            axis.set_xlim(0, 1.025*xmax)
        for axis in axes[-1]:
            axis.set_xlabel(r'$t/\tau_0$')
        handles = [Line2D([], [], color=COLORS[ms], label=r'$M_s=%g$' % ms) for ms in COLORS]
        handles += [Line2D([], [], color='0.2', linestyle=STYLES[N], label=r'$N=%d$' % N) for N in STYLES]
        handles += [Line2D([], [], color='0.35', marker='x', linestyle='none', label='Incomplete'),
                    Line2D([], [], color='0.35', marker='s', markerfacecolor='none', linestyle='none', label='Cost criterion failed'),
                    Line2D([], [], color='0.35', marker='D', markerfacecolor='none', linestyle='none', label='Diagnostic failure'),
                    Line2D([], [], color='0.35', marker='|', linestyle='none', label='Chunk start')]
        fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.5, 0.075), ncol=4,
                   frameon=False, fontsize=9, handlelength=2.0, columnspacing=1.6)
        note = ('Lines connect stored samples; intermediate extrema are not sampled. '
                'Dotted line: frozen limit ratio 0.1.\n'
                'Endpoint markers use stored checkpoint classifications. No spatial-convergence verdict.')
        if missing:
            note += '\nNo stored samples: %d planned case%s (identified in the extracted JSON).' % (
                len(missing), '' if len(missing) == 1 else 's')
        fig.text(0.5, 0.012, note, ha='center', va='bottom', fontsize=8, color='0.3')
        fig.subplots_adjust(left=0.10, right=0.985, top=0.95, bottom=0.27, hspace=0.13, wspace=0.30)
        paths = []
        for extension in ('pdf', 'png'):
            path = outdir / ('lowbeta_mach.' + extension)
            fig.savefig(path, bbox_inches='tight')
            paths.append(path)
        plt.close(fig)
    return paths


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    extraction = commands.add_parser('extract')
    extraction.add_argument('root', type=Path)
    extraction.add_argument('--out', type=Path, required=True)
    drawing = commands.add_parser('plot')
    drawing.add_argument('series', type=Path)
    drawing.add_argument('--outdir', type=Path, required=True)
    args = parser.parse_args()
    if args.command == 'extract':
        data = extract(args.root)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')
        print('Stored %d Mach-scan series.' % len(data['series']))
    else:
        for path in plot(json.loads(args.series.read_text()), args.outdir):
            print(path)


if __name__ == '__main__':
    main()
