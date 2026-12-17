#!/usr/bin/env python3
"""Render already computed window scalars; no field/table/trajectory analysis.

Only the two pinned successful sixteen-TA summaries are consumed. The driver uses the
standard library and an explicit gnuplot argv. Existing outputs are preserved.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import struct
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
FIG = HERE.parent/'fig'
PACKET = ROOT/'tasks/SRMHD_COMP_ISOTH/driven_matched16_fig_20261213'
N64_ARCHIVE = HERE.parent/'runs/driven_extend16_20261211_r2_archive'
N128_ARCHIVE = HERE.parent/'runs/driven_extend16_n128_20261212_archive'
DEFAULT_N64 = N64_ARCHIVE/'tests/SRMHD_COMP_ISOTH/runs/driven_extend16_20261211/summary_driven_extend16.json'
DEFAULT_N128 = N128_ARCHIVE/'tests/SRMHD_COMP_ISOTH/runs/driven_extend16_n128_20261212/summary_driven_extend16_n128.json'
DEFAULT_N64_CONTEXT = N64_ARCHIVE/'audit/extend16_context.json'
DEFAULT_N128_CONTEXT = N128_ARCHIVE/'audit/extend16_n128_context.json'
N64_SHA256 = '5740236cd3165182d478adc98cf997cdf4e147a0e196c2aa1cc988104c46efb0'
N128_SHA256 = '91a28ab52b0be26452adcfb958b880acc727a75f1ddd6c6ea361b720086046ae'
EXTENSION_PINS = ('83131d4ea07dd9f4a053ce54aa057eb759b6e03b22754b6c73caf629f2b3a608',
                  '244b539417769b8b7c3a7dcb6e7a938a4e3fda643dd3c33b471944d84f52befe')
OLD_PLOTS = {'tests/SRMHD_COMP_ISOTH/stages/plot_driven_common_dt_native.py':
                 'b6b78517d741223e21b40477297a9f7d4f3b56f5ca06009be02a51066f7f524e',
             'tests/SRMHD_COMP_ISOTH/stages/plot_driven_extend16.py':
                 '608fb61e4f62864b5e6728f81c0564598c021d28a8f48919c9fd2ff12ce33fd5'}
PROTECTED = PACKET/'protected_figures.json'
PROTECTED_SHA256 = '812b475acca6f5b77559c6558b15313ab5cfbc614834e84656a89fc093af5771'
GNUPLOT = Path('/opt/homebrew/bin/gnuplot')
NAMES = ('cold_N64_chi0p01_16TA', 'cold_N128_chi0p01_16TA')
BASE_PIN = '7a55fb938cf4cb1905e6ed916b048fdceea5865b8f779082efd443bd566a4f1d'
OLD_EXT_PIN = 'ad3ebf0a1388cff657cec7a84d012934dd57d9ad3b973490886da10e137093fd'
OLD_TRANSFER_PIN = '2d8dffc7612451c343cd579b0eeaec8f2f3a6c5f5fddf48bdc072764e9b62a88'
OLD_CONTEXT_PIN = 'f5a550860fcaa620dbfc93894259468f931e47e5b1e4d4fb4a8478800727be37'
OLD_SUMMARY_PIN = '8d13873217fff81540b3fe0e68e874dbb4d60ef733296704266be7ad7d19cc89'
BINARY_PIN = 'a5673f2d3306611662d007411c636c6895e026e5ef5577495f1188bad64b994c'
STEMS = ('driven_matched16_mass_20261213', 'driven_matched16_budget_20261213',
         'driven_matched16_windows_20261213')
INTERVALS = tuple('%d_%dTA' % (i, i+1) for i in range(2, 16))
ENDPOINTS = ((0, '0_4TA', 'drift_start', 'start'), (2, '2_3TA', 'drift_start', 'start')) + tuple(
    (i, '%d_%dTA' % (i-1, i), 'drift_end', 'end') for i in range(3, 17))
BUDGET_PERIODS = ('0_8TA', '8_16TA')
BUDGET = (('Mass change', 'change'), ('Hyper', 'hyper'), ('Time residual', 'time_residual'),
          ('N incl. RJD', 'N_inclusive'), ('Direct RJD', 'direct_RJD'))
MEASURES = (('Aeff', 'Closed-window RMS Aeff', 'state', 'Aeff'),
            ('Ms', 'Closed-window rms Mach number v_rms/a', 'state', 'Ms'),
            ('sigma_b_mean', 'Mean integral ratio sigma_b', 'state', 'sigma_b_mean'),
            ('rho_min', 'Min rho (sampled closed window)', 'state', 'rho_min'),
            ('W_max', 'Max W (sampled closed window)', 'state', 'W_max'),
            ('stage1_max_nu_ratio', 'Stage1 peak nu/nu_max (half-open window)', 'stage1', 'max_nu_ratio'))
STYLE = (('#0072B2', 7, 1.05, 'N64'), ('#D55E00', 5, .85, 'N128'))


def need(ok, message):
    if not ok:
        raise ValueError(message)


def plain(path):
    p = Path(os.path.abspath(path))
    need(not any(q.is_symlink() for q in (p, *p.parents)), 'aliased input/output path')
    return p


def describe(path):
    p = plain(path); need(p.is_file(), 'regular artifact required')
    sha, md5 = hashlib.sha256(), hashlib.md5()
    with p.open('rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            sha.update(block); md5.update(block)
    return dict(size_bytes=p.stat().st_size, sha256=sha.hexdigest(), md5=md5.hexdigest())


def number(value):
    need(type(value) in (int, float) and math.isfinite(value), 'finite precomputed scalar required')
    return float(value)


def write_new(path, text):
    with plain(path).open('x', encoding='utf-8') as f:
        f.write(text)


def write_json(path, data):
    write_new(path, json.dumps(data, indent=2, sort_keys=True, allow_nan=False)+'\n')


def load_summaries(paths, pins, context_paths):
    need(isinstance(N128_SHA256, str) and len(N128_SHA256) == 64,
         'N128 summary pin pending independent completed-data verification; do not render')
    need(tuple(pins) == (N64_SHA256, N128_SHA256), 'fixed audited summary pins required')
    summaries, authorities = [], {}
    schemas = ('srmhd-driven-extend16-result-v1', 'srmhd-driven-extend16-n128-result-v1')
    context_schemas = ('srmhd-driven-extend16-context-v1', 'srmhd-driven-extend16-n128-context-v1')
    for i, (path, pin, context_path) in enumerate(zip(paths, pins, context_paths)):
        label = ('n64', 'n128')[i]; before = describe(path)
        need(before['sha256'] == pin, 'summary external SHA differs')
        data = json.loads(path.read_text()); context_before = describe(context_path)
        need(context_before['sha256'] == data['context_sha256'], 'summary-bound context bytes differ')
        context = json.loads(context_path.read_text())
        need(data['schema'] == schemas[i] and data['pass_'] is True
             and data['classification'] == 'operational_only' and data['scientific_verdict'] == 'not_assessed',
             'complete operational summary required')
        need([r['case'] for r in data['cases']] == [NAMES[i]], 'canonical one-case summary required')
        need(data['extension_sha256'] == EXTENSION_PINS[i] and data['old_summary_sha256'] == OLD_SUMMARY_PIN
             and data['old_transfer_sha256'] == OLD_TRANSFER_PIN, 'summary source authorities differ')
        case = data['cases'][0]
        need(case['schema'] == schemas[i] and case['pass_'] is True
             and case['classification'] == 'operational_only' and case['scientific_verdict'] == 'not_assessed'
             and case['extension_source_sha256'] == EXTENSION_PINS[i] and case['old_base_source_sha256'] == BASE_PIN
             and case['old_transfer_sha256'] == OLD_TRANSFER_PIN and case['context_sha256'] == data['context_sha256'],
             'operational case source metadata differs')
        need(context['schema'] == context_schemas[i] and context['extension_sha256'] == EXTENSION_PINS[i]
             and context['old_source_files'] == 337 and context['compiled_source_files'] == 327
             and context['old_base_sha256'] == BASE_PIN and context['old_extension_sha256'] == OLD_EXT_PIN
             and context['old_transfer_sha256'] == OLD_TRANSFER_PIN and context['old_context_sha256'] == OLD_CONTEXT_PIN
             and context['old_summary_sha256'] == OLD_SUMMARY_PIN and context['binary']['sha256'] == BINARY_PIN
             and context['scientific_verdict'] == 'not_assessed', 'old337/compiled327/binary context binding differs')
        clock = case['clock_plan']
        need(context['clock_plan'] == clock and clock['dt'] == 0.003960252611094006
             and clock['dt_hex'] == '0x1.038a0372d4000p-8' and clock['steps'] == 26624
             and clock['mantissa_integer'] == 278678002869 and clock['exponent'] == -46
             and clock['requantized'] is False, 'preserved common sixteen-TA clock differs')
        prefix = case['prefix']
        need(prefix['pass_'] is True and prefix['old_terminal_row_included'] is True
             and prefix['intermediate_field_equality_claim'] is False
             and prefix['rows'] == dict(zip(('conservation.dat', 'budget.dat', 'cfl.dat', 'reg.dat'),
                                            (13313, 13312, 13312, 13312))), 'old eight-TA prefix receipt differs')
        expected_names = ('2_3TA', '3_4TA', '2_4TA', '0_4TA', '4_5TA', '5_6TA', '6_7TA', '7_8TA',
                          '4_8TA', '0_8TA') + tuple('%d_%dTA' % (k, k+1) for k in range(8, 16)) + (
                          '8_12TA', '12_16TA', '8_16TA', '0_16TA')
        need(tuple(w['name'] for w in case['windows']) == expected_names and data['windows'] == case['windows'],
             'canonical complete twenty-two stored windows required')
        need(all(w['state_scope'] == 'closed trapezoid/RMS/extrema' and w['rate_scope'] == 'half-open start:end'
                 for w in case['windows']), 'closed-state/half-open-rate window definitions differ')
        summaries.append(data)
        authorities[label] = dict(path=str(path), **before)
        authorities[label+'_context'] = dict(path=str(context_path), **context_before)
    need(summaries[0]['cases'][0]['clock_plan'] == summaries[1]['cases'][0]['clock_plan'],
         'both grids must retain identical clock metadata')
    return summaries, authorities


def protection_snapshot():
    need(describe(PROTECTED)['sha256'] == PROTECTED_SHA256, 'fixed previous-figure protection manifest differs')
    data = json.loads(PROTECTED.read_text())
    need(data['plot_sources'] == OLD_PLOTS and len(data['figures']) == 65, 'previous-two-source/65-figure scope differs')
    for name, pin in data['plot_sources'].items():
        need(describe(ROOT/name)['sha256'] == pin, 'protected old plot source differs')
    for name, pin in data['figures'].items():
        need(Path(name).name == name and name not in ('', '.', '..'), 'unsafe protected figure name')
        need(describe(FIG/name)['sha256'] == pin, 'protected prior figure differs: '+name)
    return data


def export_values(summaries):
    """Copy stored scalar leaves; no sum, integration, inferred endpoint or field calculation."""
    cases = []
    for summary, source_input in zip(summaries, ('n64', 'n128')):
        case = summary['cases'][0]
        byname = {w['name']: (i, w) for i, w in enumerate(case['windows'])}
        need(len(byname) == len(case['windows']), 'unique precomputed window names required')
        def locate(name):
            i, w = byname[name]
            return w, '/cases/0/windows/%d' % i
        cumulative, intervals, measures = [], [], []
        for nominal, name, key, edge in ENDPOINTS:
            w, pointer = locate(name); value = number(w['signed']['mass_over_M0'][key])
            cumulative.append(dict(nominal_TA=nominal, actual_TA=number(w['actual_'+edge+'_TA']),
                actual_time=number(w['actual_'+edge+'_time']), signed_ratio=value, percent=number(100*value),
                source_input=source_input, source_window=name, source_key=pointer+'/signed/mass_over_M0/'+key))
        for name in INTERVALS:
            w, pointer = locate(name)
            timing = {k: number(w[k]) for k in ('actual_start_TA', 'actual_end_TA', 'actual_start_time', 'actual_end_time', 'nominal_start_TA', 'nominal_end_TA')}
            position = (timing['actual_start_TA']+timing['actual_end_TA'])/2
            value = number(w['signed']['mass_over_M0']['change'])
            intervals.append(dict(name=name, **timing, display_center_TA=position, signed_ratio=value,
                percent=number(100*value), source_input=source_input, source_key=pointer+'/signed/mass_over_M0/change'))
            row = dict(name=name, **timing, display_center_TA=position, values={}, source_keys={}, source_input=source_input)
            for key, _, group, leaf in MEASURES:
                row['values'][key] = number(w[group][leaf]); row['source_keys'][key] = pointer+'/'+group+'/'+leaf
            measures.append(row)
        cases.append(dict(case=case['case'], source_input=source_input, cumulative=cumulative, intervals=intervals, measures=measures))
    periods = []
    for name in BUDGET_PERIODS:
        grids = []
        for summary, source_input in zip(summaries, ('n64', 'n128')):
            case = summary['cases'][0]; windows = case['windows']
            index = next(i for i, w in enumerate(windows) if w['name'] == name)
            w = windows[index]; rows = []
            for category, (label, key) in enumerate(BUDGET, 1):
                value = number(w['signed']['mass_over_M0'][key]); percent = number(100*value)
                rows.append(dict(category=category, label=label, key=key, signed_ratio=value,
                    signed_percent=percent, absolute_percent=abs(percent), sign='+' if value > 0 else '-' if value < 0 else '0',
                    source_input=source_input, source_window=name, actual_start_TA=w['actual_start_TA'], actual_end_TA=w['actual_end_TA'],
                    source_key='/cases/0/windows/%d/signed/mass_over_M0/%s' % (index, key)))
            grids.append(dict(case=case['case'], source_input=source_input, rows=rows))
        periods.append(dict(name=name, cases=grids))
    return dict(schema='srmhd-driven-matched16-window-plot-values-v1', n64_sha256=N64_SHA256,
        n128_sha256=N128_SHA256, classification='reported_only', scientific_verdict='not_assessed', cases=cases,
        budget_periods=periods,
        definitions=dict(cumulative='Stored drift_start/drift_end only at nominal0,2,3,...,16 on both grids; no 1 TA point, no interpolation, no window re-summation',
            mass='M=int(D)dV=int(rho W)dV; ratios use each case fixed initial M0',
            intervals='Precomputed signed mass changes; horizontal spans are actual window endpoints, not uncertainty',
            measures='Precomputed closed-window RMS/means/sampled extrema; stage1 peak uses half-open start:end; points are window statistics, not instantaneous samples',
            sigma_b_mean='Trapezoidal time mean of instantaneous integral ratio int(b2)/(h*int(rho)); not local sigma spatial average or ratio of time means',
            Aeff='Precomputed closed-window RMS amplitude sqrt(time_mean(2EdB/(V*B0^2)))',
            Ms='Usual rms Mach number v_rms/a, not proper Mach',
            budget='Both grids in each equal-length nominal0-8 and8-16 panel; magnitudes with literal signs; exact zeros omitted without floor; direct RJD included in N, not additive',
            time='Nominal labels; actual common quantized fixed-dt endpoints exported; both grids stop at nominal16TA',
            scope='One OU path; grid plus N-dependent hyper/RJD sensitivity over matched0-16TA; no convergence/stationarity/accuracy/mass-acceptability verdict',
            forcing='Source/control plus same-build full raw OU/RNG and selected cache evidence; no native MPI all-stage force dump comparison',
            display_arithmetic='Only multiplication by100, absolute value/sign, and midpoint positions; no tables/fields/integration/clock replay'))


def quote(value):
    return '"'+str(value).replace('\\', '\\\\').replace('"', '\\"').replace('\n', '\\n')+'"'


def write_tables(work, values):
    tables = {}
    for i, case in enumerate(values['cases']):
        for kind in ('cumulative', 'intervals', 'measures'):
            p = work/('N%d_' % (64 if i == 0 else 128)+kind+'.tsv'); rows = []
            for row in case[kind]:
                if kind == 'cumulative':
                    fields = (row['actual_TA'], row['percent'])
                elif kind == 'intervals':
                    fields = (row['display_center_TA'], row['percent'], row['actual_start_TA'], row['actual_end_TA'])
                else:
                    fields = (row['display_center_TA'], row['actual_start_TA'], row['actual_end_TA'], *[row['values'][m[0]] for m in MEASURES])
                rows.append('\t'.join(repr(v) if type(v) in (float, int) else str(v) for v in fields))
            write_new(p, '# Display scalars only; original source pointers in values.json\n'+'\n'.join(rows)+'\n')
            tables[i, kind] = p
    for period in values['budget_periods']:
        for i, case in enumerate(period['cases']):
            p = work/('N%d_%s_budget.tsv' % (64 if i == 0 else 128, period['name']))
            rows = ['\t'.join(map(str, (r['category']+(-.10 if i == 0 else .10), r['absolute_percent'], r['sign'], r['signed_percent']))) for r in case['rows']]
            write_new(p, '# Signed source values retained in values.json; zeros not floored\n'+'\n'.join(rows)+'\n')
            tables[i, 'budget_'+period['name']] = p
    return tables


def paired(tables, kind, using, style='points', *, labels=False, titles=True, styles=STYLE):
    commands = []
    for i, (color, point, size, label) in enumerate(styles):
        commands.append(quote(tables[i, kind])+' using '+using+' with '+style+
            (' offset 0,0.9' if labels else ' pt %d ps %s lw 1.5' % (point, size))+
            (' tc rgb ' if labels else ' lc rgb ')+quote(color)+(' title '+quote(label) if titles else ' notitle'))
    return ', \\\n    '.join(commands)


def common_style():
    return 'set border lw 1.1\nset tics out\nset grid ytics lc rgb "#dddddd"\nset key top right\nset format y "%g"\n'


def window_axis(interval_labels=False):
    if interval_labels:
        ticks = ', '.join('"%d-%d" %s' % (i, i+1, i+.5) for i in range(2, 16))
        label = 'Nominal window in T_A (actual endpoints exported)'
    else:
        ticks = ', '.join(str(i) for i in range(2, 17, 2))
        label = 'Window time / T_A (actual; bars span windows)'
    return 'set xrange [1.8:16.2]\nset xtics ('+ticks+')\nset xlabel '+quote(label)+'\n'


def bodies(tables, values):
    # Display limits only; refuse silent clipping and request layout review.
    need(all(-5 < r['percent'] < .25 for c in values['cases'] for r in c['cumulative']), 'cumulative plot bounds need layout review')
    need(all(-.65 < r['percent'] < .05 for c in values['cases'] for r in c['intervals']), 'window mass plot bounds need layout review')
    need(all(r['absolute_percent'] < 100 for p in values['budget_periods'] for c in p['cases'] for r in c['rows']), 'budget plot upper bound needs layout review')
    need(all(r['absolute_percent'] == 0 or r['absolute_percent'] > 1e-18 for p in values['budget_periods'] for c in p['cases'] for r in c['rows']), 'budget plot lower bound needs layout review')
    mass = common_style()+'set multiplot layout 2,1 title "N64 and N128 through matched nominal16 TA; one OU path (reported only)"\n'
    mass += 'set title "Stored cumulative drift endpoints only; no 1 TA point or continuous trajectory"\nset ylabel "(M-M0)/M0 [%]"\nset xlabel "Endpoint time / T_A (actual)"\nset xrange [-0.2:16.2]\nset yrange [-5:0.25]\nset xtics (0,2,4,6,8,10,12,14,16)\n'
    mass += 'plot '+paired(tables, 'cumulative', '1:2')+'\n'
    mass += window_axis(interval_labels=True)+'set key off\nset title "Signed mass changes; horizontal bars span one-TA windows (not uncertainty)"\nset ylabel "Window Delta M/M0 [%]"\nset yrange [-0.65:0.05]\n'
    mass += 'plot '+paired(tables, 'intervals', '1:2:3:4', 'xerrorbars', titles=False)+'\nunset multiplot\n'
    budget = 'set multiplot layout 2,1 title "Matched N64/N128 mass budgets in equal-length windows; one OU path (reported only)"\n'
    for period in values['budget_periods']:
        budget += common_style()+'unset label\nset title '+quote('Nominal '+period['name'].replace('_', '-').replace('TA', ' TA')+'; magnitudes with literal source signs')+'\n'
        budget += 'set logscale y\nset yrange [1e-18:100]\nset ylabel "Absolute change or integral / M0 [%]"\nset xrange [0.5:5.5]\nset xlabel "Direct RJD is inside N; do not stack or add it again. Exact zeros are omitted, never floored."\n'
        budget += 'set xtics ('+', '.join(quote(label)+' '+str(i) for i, (label, _) in enumerate(BUDGET, 1))+')\n'
        for i, case in enumerate(period['cases']):
            for row in case['rows']:
                if row['absolute_percent'] == 0:
                    budget += 'set label '+quote('0 ('+STYLE[i][3]+')')+' at first '+str(row['category']+(-.10 if i == 0 else .10))+', graph '+str(.04+.05*i)+' center textcolor rgb '+quote(STYLE[i][0])+'\n'
        kind = 'budget_'+period['name']
        budget += 'plot '+paired(tables, kind, '1:($2>0?$2:1/0)')+', \\\n    '+paired(tables, kind, '1:($2>0?$2:1/0):3', 'labels', labels=True, titles=False)+'\n'
    budget += 'unset multiplot\n'
    windows = common_style()+'set multiplot layout 3,2 title "Window statistics, not instantaneous samples or trajectories; horizontal bars span windows (not uncertainty)\\nMatched N64/N128 through nominal16 TA (reported only)"\n'
    for i, (_, title, _, _) in enumerate(MEASURES):
        windows += window_axis()+'set title '+quote(title)+'\nset ylabel "Dimensionless"\n'
        if i == 5:
            windows += 'set yrange [-0.025:1.05]\n'
        windows += 'set key top left\n' if i == 0 else 'set key off\n'
        windows += 'plot '+paired(tables, 'measures', '1:%d:2:3' % (i+4), 'xerrorbars', titles=i == 0)+'\n'
    windows += 'unset multiplot\n'
    return (mass, budget, windows)


def write_scripts(work, tables, values):
    rendered = work/'rendered'; rendered.mkdir()
    scripts = []
    for i, (stem, body) in enumerate(zip(STEMS, bodies(tables, values))):
        size = (1600, 1200) if i == 0 else (1700, 1500) if i == 1 else (1800, 1600)
        text = ''
        for fmt in ('pdf', 'png'):
            terminal = 'pdfcairo color noenhanced font "Arial,11" size '+('12in,9in' if i == 0 else '12in,10.5in' if i == 1 else '13in,11.5in') if fmt == 'pdf' else 'pngcairo noenhanced font "Arial,15" size %d,%d' % size
            text += 'reset\nset terminal '+terminal+'\nset output '+quote(rendered/(stem+'.'+fmt))+'\n'+body+'unset output\n'
        p = work/(stem+'.gp'); write_new(p, text); scripts.append(p)
    return scripts


def run_logged(argv, log, timeout):
    with log.open('xb') as f:
        try:
            result = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=timeout, shell=False)
        except subprocess.TimeoutExpired as err:
            f.write(err.stdout or b''); raise RuntimeError('renderer timeout; partial work preserved') from err
        f.write(result.stdout)
    need(result.returncode == 0, 'gnuplot failed; preserve new work/logs, no automatic retry')
    return result.stdout.decode(errors='replace').strip()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--n64', type=Path, default=DEFAULT_N64); parser.add_argument('--n64-sha256', default=N64_SHA256)
    parser.add_argument('--n128', type=Path, default=DEFAULT_N128); parser.add_argument('--n128-sha256', default=N128_SHA256)
    parser.add_argument('--n64-context', type=Path, default=DEFAULT_N64_CONTEXT)
    parser.add_argument('--n128-context', type=Path, default=DEFAULT_N128_CONTEXT)
    parser.add_argument('--outdir', type=Path, default=PACKET/'staging'); parser.add_argument('--work', type=Path, default=PACKET/'render')
    args = parser.parse_args(argv)
    paths = (plain(args.n64), plain(args.n128)); contexts = (plain(args.n64_context), plain(args.n128_context))
    outdir, work = plain(args.outdir), plain(args.work)
    need(PACKET in outdir.parents and not outdir.exists() and outdir.parent.is_dir(), 'new private staging output directory required')
    need(PACKET in work.parents and not work.exists() and work.parent.is_dir() and work != outdir
         and work not in outdir.parents and outdir not in work.parents, 'new disjoint private render work directory required')
    outputs = [outdir/(stem+'.'+fmt) for stem in STEMS for fmt in ('pdf', 'png')]
    need(all(not p.exists() and not p.is_symlink() for p in outputs), 'preserve existing figure outputs')
    summaries, authorities = load_summaries(paths, (args.n64_sha256, args.n128_sha256), contexts)
    protected = protection_snapshot(); source = describe(Path(__file__))
    need(GNUPLOT.is_file() and os.access(GNUPLOT, os.X_OK), 'fixed gnuplot executable missing')
    program = GNUPLOT.resolve(strict=True); program_before = describe(program)
    work.mkdir(); values = export_values(summaries); write_json(work/'values.json', values)
    tables = write_tables(work, values); scripts = write_scripts(work, tables, values)
    version = run_logged([str(GNUPLOT), '--version'], work/'gnuplot_version.log', 20)
    for script in scripts:
        run_logged([str(GNUPLOT), '-d', str(script)], work/(script.stem+'.log'), 90)
    staged = [work/'rendered'/p.name for p in outputs]
    for p in staged:
        need(p.is_file() and p.stat().st_size > 0, 'renderer output missing')
        with p.open('rb') as f: header = f.read(24)
        if p.suffix == '.pdf': need(header.startswith(b'%PDF-'), 'invalid PDF header')
        else:
            need(header.startswith(b'\x89PNG\r\n\x1a\n') and struct.unpack('>I', header[16:20])[0] >= 1000, 'invalid/small PNG')
    need(all(describe(Path(entry['path'])) == {key: entry[key] for key in ('size_bytes', 'sha256', 'md5')}
             for entry in authorities.values()) and protection_snapshot() == protected
         and describe(Path(__file__)) == source and describe(program) == program_before,
         'input/driver/renderer bytes changed during rendering')
    outdir.mkdir()
    for p, target in zip(staged, outputs):
        with p.open('rb') as f, target.open('xb') as g: shutil.copyfileobj(f, g)
        need(describe(p) == describe(target), 'staging figure bytes differ')
    artifacts = {p.name: describe(p) for p in work.iterdir() if p.is_file()}
    receipt = dict(schema='srmhd-driven-matched16-window-plot-receipt-v1', classification='reported_only', scientific_verdict='not_assessed',
        inputs=authorities, driver=dict(path=str(Path(__file__).resolve()), **source),
        gnuplot=dict(requested=str(GNUPLOT), executable=str(program), version=version, **program_before),
        figures={p.relative_to(ROOT).as_posix(): describe(p) for p in outputs}, work_artifacts=artifacts,
        inputs_unchanged=True, old_two_plots_and_65_figures_unchanged=protection_snapshot() == protected,
        protection_manifest_sha256=PROTECTED_SHA256, existing_outputs_overwritten=False,
        output_scope='Private staging only; add to fig after separate scalar/byte and visual QA',
        computation_scope='Precomputed scalar formatting/display only; no solver/fields/NumPy/table integration/clock loops/SSH',
        definitions=values['definitions'])
    write_json(work/'provenance.json', receipt)
    print(json.dumps(dict(figures=list(receipt['figures']), provenance=str(work/'provenance.json')), sort_keys=True))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
