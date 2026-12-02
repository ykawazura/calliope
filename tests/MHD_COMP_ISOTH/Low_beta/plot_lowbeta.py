#!/usr/bin/env python3
"""Extract lightweight low-beta time series, then plot them on a local machine.

    python plot_lowbeta.py extract ROOT --out lowbeta_series.json
    python plot_lowbeta.py plot lowbeta_series.json --outdir FIGDIR
    python plot_lowbeta.py plot lowbeta_series.json --outdir FIGDIR --paper

Extraction needs numpy only and reads every continued chunk of conservation.dat.
Energy is measured above the fixed uniform equilibrium:
E_eq = V B0^2/2 + E_internal,0, with E_internal,0 = -cs^2 M0 for rho0=1.
The plotted energy is (E_total - E_eq) / ((E_K0 + E_deltaB0) V).
The completion flag checks exit status and stored end times; it is not a physics
validation verdict. Plotting imports matplotlib only in the plot command.
"""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'stages'))
from analyze_lowbeta import read_tables  # noqa: E402
from analyze_stage1 import num, read_nml  # noqa: E402


def stored_restart_time(case):
    """Read the current restart timestamp without loading any field or FFT."""
    path = case / 'restart' / 'time.dat'
    if not path.exists():
        return None
    try:
        with path.open() as stream:
            next(stream)
            value = float(next(stream).split()[0])
    except (OSError, ValueError, IndexError, StopIteration):
        return None
    return value if math.isfinite(value) else None


def extract(root):
    root = Path(root)
    series = []
    for metadata in sorted((root / 'turb').glob('*/case.json')):
        case = metadata.parent
        info = json.loads(metadata.read_text())
        beta, N = float(info['beta0']), int(info['N'])
        if beta not in (2.0, 0.1, 0.01) or N not in (64, 128):
            raise ValueError('unexpected beta or resolution: %s' % case)
        nml = read_nml(case / 'calliope.in')
        volume = math.prod(2 * math.pi * num(nml.get('l' + q, '1.0')) for q in 'xyz')
        initial = info['initial']
        fluctuation_energy = (float(initial['E_K']) + float(initial['E_dB'])) * volume
        background_energy = float(info['B0'])**2 * volume / 2
        cs = float(info['cs'])
        if not math.isclose(cs*cs, num(nml['beta0'])/2, rel_tol=1e-12):
            raise ValueError('sound-speed metadata disagree with beta0: %s' % case)
        tau0, target = float(info['tau0']), float(info['t_end'])
        if fluctuation_energy <= 0 or tau0 <= 0:
            raise ValueError('nonpositive normalization: %s' % case)
        status_file = case / 'exit_status'
        status = status_file.read_text().strip() if status_file.exists() else 'not run'
        result = dict(case=str(case.relative_to(root)), beta0=beta, N=N,
                      tau0=tau0, target_time=target, status=status, complete=False,
                      E_fluc0=fluctuation_energy, E_background=background_energy,
                      initial_internal_energy=None, E_equilibrium=None,
                      t_over_tau0=[], rho_min=[], rho_max=[], energy_normalized=[])
        table = read_tables(case, 'conservation.dat', 20)
        if table is None:
            result['completion_note'] = 'no stored conservation samples'
            series.append(result)
            continue
        if not np.all(np.isfinite(table)):
            raise ValueError('non-finite conservation data: %s' % case)
        if np.any(np.diff(table[:, 0]) < -1e-12 * max(1.0, target)):
            raise ValueError('nonmonotone conservation timestamps: %s' % case)
        # A restart repeats its initial sample. Keep the later copy so that
        # the line has strictly increasing sample times and the current dt.
        keep = np.r_[np.diff(table[:, 0]) > 0, True]
        table = table[keep]
        tolerance = 1e-9 * max(1.0, target)
        if abs(float(table[0, 0])) > tolerance:
            raise ValueError('initial conservation sample is missing: %s' % case)
        mass0 = float(table[0, 2])
        internal0 = float(table[0, 9])
        expected_internal0 = -cs*cs*mass0
        if not math.isclose(internal0, expected_internal0, rel_tol=1e-11,
                            abs_tol=1e-13*max(1.0, abs(expected_internal0))):
            raise ValueError('initial internal energy is inconsistent with rho0=1: %s' % case)
        equilibrium_energy = background_energy + internal0
        normalized_energy = (table[:, 10] - equilibrium_energy) / fluctuation_energy
        if not math.isclose(float(normalized_energy[0]), 1.0, rel_tol=1e-10, abs_tol=1e-12):
            raise ValueError('initial equilibrium-subtracted energy does not normalize to one: %s' % case)
        last_time, last_dt = float(table[-1, 0]), float(table[-1, 1])
        restart_time = stored_restart_time(case)
        end_tolerance = max(tolerance, 0.5 * abs(last_dt)) if info.get('to_t_end') else tolerance
        complete = (status == 'exit 0' and restart_time is not None and
                    math.isfinite(restart_time) and
                    abs(last_time - restart_time) <= tolerance and
                    abs(restart_time - target) <= end_tolerance)
        result.update(complete=bool(complete), restart_time=restart_time,
                      initial_internal_energy=internal0, E_equilibrium=equilibrium_energy,
                      initial_normalized_energy=float(normalized_energy[0]),
                      last_sample_time=last_time, sample_count=len(table),
                      completion_note='exit status and stored end times only; not a validation verdict',
                      t_over_tau0=(table[:, 0] / tau0).tolist(),
                      rho_min=table[:, 11].tolist(), rho_max=table[:, 12].tolist(),
                      energy_normalized=normalized_energy.tolist())
        series.append(result)
    if not series:
        raise ValueError('no turbulence case metadata under %s' % root)
    return dict(schema_version=2,
                energy_definition='(E_total - E_equilibrium) / ((E_K0 + E_deltaB0) V)',
                equilibrium_definition='E_equilibrium = B0^2 V/2 + E_internal,0; E_internal,0 = -cs^2 M0 for rho0=1',
                sampling_note='Lines connect stored conservation samples; intermediate extrema are not sampled.',
                completion_note='Completion is distinct from the analyzer physics checks and spatial convergence.',
                series=series)


def plot(data, outdir, paper=False):
    if data.get('schema_version') != 2:
        raise ValueError('re-extract the series with the equilibrium-subtracted energy definition (schema 2)')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    colors = {2.0: '#0072B2', 0.1: '#D55E00', 0.01: '#009E73'}
    styles = {64: '--', 128: '-'}
    style = {} if paper else {'font.size': 11, 'axes.labelsize': 12,
                              'xtick.direction': 'in', 'ytick.direction': 'in',
                              'axes.spines.top': False, 'axes.spines.right': False,
                              'savefig.dpi': 180, 'pdf.fonttype': 42}
    with plt.rc_context(style):
        if paper:
            import figstyle as fs
            fs.setup()
            fig, grid = fs.panels(1, 2, w=9.5, h=8.1, sharex=True,
                                  left=1.5, right=0.45, bottom=2.2, top=0.35, wspace=0.30)
            axes = grid[0]
        else:
            fig, axes = plt.subplots(1, 2, figsize=(10.2, 5.0), sharex=True)
        handles, labels = [], []
        missing = []
        ordered = sorted(data['series'], key=lambda r: (-r['beta0'], r['N']))
        for item in ordered:
            beta, N = float(item['beta0']), int(item['N'])
            x = np.asarray(item['t_over_tau0'], dtype=float)
            label = r'$\beta_0=%g$, $N=%d$' % (beta, N)
            if not len(x):
                missing.append('beta=%g, N=%d' % (beta, N))
                continue
            complete = bool(item['complete'])
            if not complete:
                label += ' (incomplete)'
            kwargs = dict(color=colors[beta], linestyle=styles[N], linewidth=fs.LW if paper else 1.8)
            line, = axes[0].plot(x, item['rho_min'], **kwargs)
            axes[1].plot(x, item['energy_normalized'], **kwargs)
            if not complete:
                for axis, values in zip(axes, (item['rho_min'], item['energy_normalized'])):
                    axis.plot(x[-1], values[-1], marker='x', color=colors[beta],
                              markersize=7, markeredgewidth=1.5, linestyle='none')
            handles.append(line)
            labels.append(label)
        if not handles:
            plt.close(fig)
            raise ValueError('no stored samples to plot')
        axes[0].set_ylabel(r'$\min\rho$')
        axes[1].set_ylabel(r'$(E_N-E_{\mathrm{eq}})/E_{\mathrm{fluc},0}$' if paper else
                           r'$(E-E_{\mathrm{eq}})/E_{\mathrm{fluc},0}$')
        for axis in axes:
            axis.set_xlabel(r'$t/\tau_0$')
            if paper:
                for spine in axis.spines.values():
                    spine.set_visible(True)
            else:
                axis.grid(True, color='0.88', linewidth=0.6)
            axis.set_xlim(left=0)
        fig.legend(handles, labels, loc='lower center', bbox_to_anchor=(0.5, 0.015 if paper else 0.07),
                   ncol=3, frameon=False, fontsize=fs.LEGEND_FONTSIZE if paper else 9)
        if paper:
            fs.tag(axes[0], '(a)', x=0.96, y=0.96, ha='right')
            fs.tag(axes[1], '(b)', x=0.96, y=0.96, ha='right')
        else:
            note = 'Lines connect stored samples; crosses mark incomplete runs. No spatial-convergence verdict.'
            if missing:
                note += '\nNo samples: ' + '; '.join(missing)
            fig.text(0.5, 0.018, note, ha='center', va='bottom', fontsize=8, color='0.3')
            fig.subplots_adjust(left=0.075, right=0.985, top=0.965, bottom=0.30, wspace=0.28)
        paths = []
        for suffix in ('pdf', 'png'):
            path = outdir / ('lowbeta_turbulence.' + suffix)
            fig.savefig(path, bbox_inches=None if paper else 'tight')
            paths.append(path)
        plt.close(fig)
    return paths


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest='command', required=True)
    extraction = subparsers.add_parser('extract')
    extraction.add_argument('root', type=Path)
    extraction.add_argument('--out', type=Path, required=True)
    drawing = subparsers.add_parser('plot')
    drawing.add_argument('series', type=Path)
    drawing.add_argument('--outdir', type=Path, required=True)
    drawing.add_argument('--paper', action='store_true', help='use the paper Times/30pt figure style')
    args = parser.parse_args()
    if args.command == 'extract':
        result = extract(args.root)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
        print('stored %d series: %s' % (len(result['series']), args.out))
    else:
        for path in plot(json.loads(args.series.read_text()), args.outdir, paper=args.paper):
            print(path)


if __name__ == '__main__':
    main()
