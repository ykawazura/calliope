#!/usr/bin/env python3
"""Render already computed window scalars; no field/table/trajectory analysis.

Only the pinned successful sixteen-TA and prior eight-TA summaries are consumed. The driver uses the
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
PACKET = ROOT/'tasks/SRMHD_COMP_ISOTH/driven_extend16_fig_20261212'
DEFAULT_SUMMARY = HERE.parent/'runs/driven_extend16_20261211_r2_archive/tests/SRMHD_COMP_ISOTH/runs/driven_extend16_20261211/summary_driven_extend16.json'
DEFAULT_PRIOR = HERE.parent/'runs/driven_dyadic_dt_native_20261210_archive/tests/SRMHD_COMP_ISOTH/runs/driven_dyadic_dt_20261210/summary_driven_common_dt_native.json'
SUMMARY_SHA256 = '5740236cd3165182d478adc98cf997cdf4e147a0e196c2aa1cc988104c46efb0'
PRIOR_SHA256 = '8d13873217fff81540b3fe0e68e874dbb4d60ef733296704266be7ad7d19cc89'
EXTENSION_SHA256 = '83131d4ea07dd9f4a053ce54aa057eb759b6e03b22754b6c73caf629f2b3a608'
OLD_PLOT = HERE/'plot_driven_common_dt_native.py'
OLD_PLOT_SHA256 = 'b6b78517d741223e21b40477297a9f7d4f3b56f5ca06009be02a51066f7f524e'
PROTECTED = PACKET/'protected_figures.json'
PROTECTED_SHA256 = 'b0be47b789c9fa49eb82264cca9b5534fe9870ce9208d2da2525fe9b372eb133'
GNUPLOT = Path('/opt/homebrew/bin/gnuplot')
NAMES = ('cold_N64_chi0p01_16TA', 'cold_N128_chi0p01_8TA')
PRIOR_NAMES = ('cold_N64_chi0p01_8TA', 'cold_N128_chi0p01_8TA')
PINS = dict(base_source_sha256='7a55fb938cf4cb1905e6ed916b048fdceea5865b8f779082efd443bd566a4f1d',
            extension_source_sha256='ad3ebf0a1388cff657cec7a84d012934dd57d9ad3b973490886da10e137093fd',
            preflight_transfer_sha256='18e6b64810ca6eb2dcccf04d40d9163322a9735112e945823e0c068c0b818239')
STEMS = ('driven_extend16_mass_20261212', 'driven_extend16_budget_20261212',
         'driven_extend16_windows_20261212')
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
STYLE = (('#0072B2', 7, 1.05, 'N64, through 16 TA'), ('#D55E00', 5, .85, 'N128, through 8 TA'))
BUDGET_STYLE = (('#666666', 7, 1.05, 'N64, nominal 0-8 TA'), ('#0072B2', 5, .95, 'N64, nominal 8-16 TA'))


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


def load_summaries(path, pin, prior_path, prior_pin):
    need(pin == SUMMARY_SHA256 and prior_pin == PRIOR_SHA256, 'fixed audited summary pins required')
    before, prior_before = describe(path), describe(prior_path)
    need(before['sha256'] == pin and prior_before['sha256'] == prior_pin, 'summary external SHA differs')
    data, prior = json.loads(path.read_text()), json.loads(prior_path.read_text())
    for d, schema in ((data, 'srmhd-driven-extend16-result-v1'), (prior, 'srmhd-driven-common-dt-native-v1')):
        need(d['schema'] == schema and d['pass_'] is True and d['classification'] == 'operational_only'
             and d['scientific_verdict'] == 'not_assessed', 'complete operational summary required')
    need([r['case'] for r in data['cases']] == [NAMES[0]]
         and [r['case'] for r in prior['cases']] == list(PRIOR_NAMES), 'canonical complete case sets required')
    need(data['extension_sha256'] == EXTENSION_SHA256 and data['old_summary_sha256'] == PRIOR_SHA256
         and data['old_transfer_sha256'] == '2d8dffc7612451c343cd579b0eeaec8f2f3a6c5f5fddf48bdc072764e9b62a88'
         and all(prior[k] == v for k, v in PINS.items()), 'summary source authorities differ')
    for i, case in enumerate([data['cases'][0], *prior['cases']]):
        need(case['pass_'] is True and case['scientific_verdict'] == 'not_assessed'
             and case['classification'] == 'operational_only', 'operational case metadata differs')
        clock = case['clock_plan']
        need(clock['dt'] == 0.003960252611094006 and clock['dt_hex'] == '0x1.038a0372d4000p-8'
             and clock['steps'] == (26624 if i == 0 else 13312), 'preserved common fixed clock differs')
        if i == 0:
            need(case['extension_source_sha256'] == EXTENSION_SHA256
                 and case['old_base_source_sha256'] == PINS['base_source_sha256']
                 and case['context_sha256'] == data['context_sha256'] and case['prefix']['pass_'] is True
                 and case['prefix']['old_terminal_row_included'] is True
                 and case['prefix']['intermediate_field_equality_claim'] is False, 'new case source/prefix binding differs')
        else:
            need(all(case[k] == v for k, v in PINS.items()), 'prior case source authorities differ')
    old = {w['name']: w for w in prior['cases'][0]['windows']}
    new = {w['name']: w for w in data['cases'][0]['windows']}
    need(len(old) == 10 and len(new) == 22, 'complete unique window sets required')
    need(all(new.get(name) == w for name, w in old.items()), 'old N64 overlapping scalar/window metadata differ')
    return data, prior, before, prior_before


def protection_snapshot():
    need(describe(PROTECTED)['sha256'] == PROTECTED_SHA256, 'fixed previous-figure protection manifest differs')
    data = json.loads(PROTECTED.read_text())
    need(data['old_plot_sha256'] == OLD_PLOT_SHA256 and len(data['figures']) == 59, 'previous-source/59-figure scope differs')
    need(describe(OLD_PLOT)['sha256'] == OLD_PLOT_SHA256, 'protected old plot source differs')
    for name, pin in data['figures'].items():
        need(Path(name).name == name and name not in ('', '.', '..'), 'unsafe protected figure name')
        need(describe(FIG/name)['sha256'] == pin, 'protected prior figure differs: '+name)
    return data


def export_values(summary, prior):
    """Copy stored scalar leaves; no sum, integration, inferred endpoint or field calculation."""
    cases = []
    selected = ((summary['cases'][0], 'summary', 16), (prior['cases'][1], 'prior', 8))
    for case, source_input, stop in selected:
        index = 0 if source_input == 'summary' else 1
        byname = {w['name']: (i, w) for i, w in enumerate(case['windows'])}
        need(len(byname) == len(case['windows']), 'unique precomputed window names required')
        def locate(name):
            i, w = byname[name]
            return w, '/cases/%d/windows/%d' % (index, i)
        cumulative, intervals, measures = [], [], []
        for nominal, name, key, edge in ENDPOINTS:
            if nominal > stop:
                continue
            w, pointer = locate(name); value = number(w['signed']['mass_over_M0'][key])
            cumulative.append(dict(nominal_TA=nominal, actual_TA=number(w['actual_'+edge+'_TA']),
                actual_time=number(w['actual_'+edge+'_time']), signed_ratio=value, percent=number(100*value),
                source_input=source_input, source_window=name, source_key=pointer+'/signed/mass_over_M0/'+key))
        for name in INTERVALS[:stop-2]:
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
    windows = summary['cases'][0]['windows']
    for name in BUDGET_PERIODS:
        index = next(i for i, w in enumerate(windows) if w['name'] == name)
        w = windows[index]; rows = []
        for category, (label, key) in enumerate(BUDGET, 1):
            value = number(w['signed']['mass_over_M0'][key]); percent = number(100*value)
            rows.append(dict(category=category, label=label, key=key, signed_ratio=value,
                signed_percent=percent, absolute_percent=abs(percent), sign='+' if value > 0 else '-' if value < 0 else '0',
                source_input='summary', source_window=name, actual_start_TA=w['actual_start_TA'], actual_end_TA=w['actual_end_TA'],
                source_key='/cases/0/windows/%d/signed/mass_over_M0/%s' % (index, key)))
        periods.append(dict(name=name, rows=rows))
    return dict(schema='srmhd-driven-extend16-window-plot-values-v1', summary_sha256=SUMMARY_SHA256,
        prior_sha256=PRIOR_SHA256, classification='reported_only', scientific_verdict='not_assessed', cases=cases,
        budget_periods=periods, overlap_old_N64_windows_exact=True,
        definitions=dict(cumulative='Stored drift_start/drift_end only at nominal0,2,3,...,16 (N64) or0,2,3,...,8 (N128); no1TA point, no interpolation, no window re-summation',
            mass='M=int(D)dV=int(rho W)dV; ratios use each case fixed initial M0',
            intervals='Precomputed signed mass changes; horizontal spans are actual window endpoints, not uncertainty',
            measures='Precomputed closed-window RMS/means/sampled extrema; stage1 peak uses half-open start:end; points are window statistics, not instantaneous samples',
            sigma_b_mean='Trapezoidal time mean of instantaneous integral ratio int(b2)/(h*int(rho)); not local sigma spatial average or ratio of time means',
            Aeff='Precomputed closed-window RMS amplitude sqrt(time_mean(2EdB/(V*B0^2)))',
            Ms='Usual rms Mach number v_rms/a, not proper Mach',
            budget='N64 only, equal-length nominal0-8 and8-16 windows; magnitudes with literal signs; exact zeros omitted without floor; direct RJD included in N, not additive',
            time='Nominal labels; actual quantized fixed-dt endpoints exported; N128 stops at8, no16TA grid comparison',
            scope='Same-condition N64 time extension of one OU path; grid plus N-dependent hyper/RJD sensitivity only over common0-8; no convergence/stationarity/accuracy/mass-acceptability verdict',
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
    for i, period in enumerate(values['budget_periods']):
        p = work/('N64_'+period['name']+'_budget.tsv')
        rows = ['\t'.join(map(str, (r['category']+(-.10 if i == 0 else .10), r['absolute_percent'], r['sign'], r['signed_percent']))) for r in period['rows']]
        write_new(p, '# Signed source values retained in values.json; zeros not floored\n'+'\n'.join(rows)+'\n')
        tables[i, 'budget'] = p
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
    mass = common_style()+'set multiplot layout 2,1 title "N64 same-condition time extension to16 TA; N128 reference only through8 TA (reported only)"\n'
    mass += 'set title "Stored cumulative drift endpoints only; no 1 TA point or continuous trajectory"\nset ylabel "(M-M0)/M0 [%]"\nset xlabel "Endpoint time / T_A (actual)"\nset xrange [-0.2:16.2]\nset yrange [-4.7:0.15]\nset xtics (0,2,4,6,8,10,12,14,16)\n'
    mass += 'plot '+paired(tables, 'cumulative', '1:2')+'\n'
    mass += window_axis(interval_labels=True)+'set key off\nset title "Signed mass changes; horizontal bars span one-TA windows (not uncertainty)"\nset ylabel "Window Delta M/M0 [%]"\nset yrange [-0.57:0.025]\n'
    mass += 'plot '+paired(tables, 'intervals', '1:2:3:4', 'xerrorbars', titles=False)+'\nunset multiplot\n'
    budget = common_style()+'set title "N64 equal-length 0-8 vs8-16 TA mass budget: magnitudes with literal source signs\\nSame-condition time extension of one OU path (reported only)"\nset logscale y\nset yrange [*:100]\nset ylabel "Absolute change or integral / M0 [%]"\nset xrange [0.5:5.5]\nset xlabel "Direct RJD is inside N; do not stack or add it again. Exact zeros are omitted, never floored."\n'
    budget += 'set xtics ('+', '.join(quote(label)+' '+str(i) for i, (label, _) in enumerate(BUDGET, 1))+')\n'
    for i, period in enumerate(values['budget_periods']):
        for row in period['rows']:
            if row['absolute_percent'] == 0:
                budget += 'set label '+quote('0 ('+BUDGET_STYLE[i][3]+')')+' at first '+str(row['category']+(-.10 if i == 0 else .10))+', graph '+str(.04+.05*i)+' center textcolor rgb '+quote(BUDGET_STYLE[i][0])+'\n'
    budget += 'plot '+paired(tables, 'budget', '1:($2>0?$2:1/0)', styles=BUDGET_STYLE)+', \\\n    '+paired(tables, 'budget', '1:($2>0?$2:1/0):3', 'labels', labels=True, titles=False, styles=BUDGET_STYLE)+'\n'
    windows = common_style()+'set multiplot layout 3,2 title "Window statistics, not instantaneous samples or trajectories; horizontal bars span windows (not uncertainty)\\nN64 time extension; N128 reference stops at8 TA (reported only)"\n'
    for i, (_, title, _, _) in enumerate(MEASURES):
        windows += window_axis()+'set title '+quote(title)+'\nset ylabel "Dimensionless"\n'
        if i == 5:
            windows += 'set yrange [-0.01:0.31]\n'
        windows += 'set key top left\n' if i == 0 else 'set key off\n'
        windows += 'plot '+paired(tables, 'measures', '1:%d:2:3' % (i+4), 'xerrorbars', titles=i == 0)+'\n'
    windows += 'unset multiplot\n'
    return (mass, budget, windows)


def write_scripts(work, tables, values):
    rendered = work/'rendered'; rendered.mkdir()
    scripts = []
    for i, (stem, body) in enumerate(zip(STEMS, bodies(tables, values))):
        size = (1600, 1200) if i == 0 else (1700, 950) if i == 1 else (1800, 1600)
        text = ''
        for fmt in ('pdf', 'png'):
            terminal = 'pdfcairo color noenhanced font "Arial,11" size '+('12in,9in' if i == 0 else '12in,6.8in' if i == 1 else '13in,11.5in') if fmt == 'pdf' else 'pngcairo noenhanced font "Arial,15" size %d,%d' % size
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
    parser.add_argument('--summary', type=Path, default=DEFAULT_SUMMARY); parser.add_argument('--sha256', default=SUMMARY_SHA256)
    parser.add_argument('--prior', type=Path, default=DEFAULT_PRIOR); parser.add_argument('--prior-sha256', default=PRIOR_SHA256)
    parser.add_argument('--outdir', type=Path, default=FIG); parser.add_argument('--work', type=Path, default=PACKET/'render')
    args = parser.parse_args(argv); summary = plain(args.summary); prior = plain(args.prior); outdir = plain(args.outdir); work = plain(args.work)
    need(outdir == FIG or FIG in outdir.parents, 'figure outputs must remain under model fig')
    need(not outdir.exists() or outdir.is_dir(), 'figure output directory required')
    need(PACKET in work.parents and not work.exists() and work.parent.is_dir(), 'new private render work directory required')
    outputs = [outdir/(stem+'.'+fmt) for stem in STEMS for fmt in ('pdf', 'png')]
    need(all(not p.exists() and not p.is_symlink() for p in outputs), 'preserve existing figure outputs')
    data, prior_data, before, prior_before = load_summaries(summary, args.sha256, prior, args.prior_sha256)
    protected = protection_snapshot(); source = describe(Path(__file__))
    need(GNUPLOT.is_file() and os.access(GNUPLOT, os.X_OK), 'fixed gnuplot executable missing')
    program = GNUPLOT.resolve(strict=True); program_before = describe(program)
    work.mkdir(); values = export_values(data, prior_data); write_json(work/'values.json', values)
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
    need(describe(summary) == before and describe(prior) == prior_before
         and protection_snapshot() == protected and describe(Path(__file__)) == source and describe(program) == program_before,
         'input/driver/renderer bytes changed during rendering')
    outdir.mkdir(parents=True, exist_ok=True)
    for p, target in zip(staged, outputs):
        with p.open('rb') as f, target.open('xb') as g: shutil.copyfileobj(f, g)
        need(describe(p) == describe(target), 'published figure bytes differ')
    artifacts = {p.name: describe(p) for p in work.iterdir() if p.is_file()}
    receipt = dict(schema='srmhd-driven-extend16-window-plot-receipt-v1', classification='reported_only', scientific_verdict='not_assessed',
        inputs=dict(summary=dict(path=str(summary), **before), prior=dict(path=str(prior), **prior_before)), driver=dict(path=str(Path(__file__).resolve()), **source),
        gnuplot=dict(requested=str(GNUPLOT), executable=str(program), version=version, **program_before),
        figures={p.relative_to(ROOT).as_posix(): describe(p) for p in outputs}, work_artifacts=artifacts,
        summary_unchanged=describe(summary) == before, prior_unchanged=describe(prior) == prior_before,
        old_plot_and_59_figures_unchanged=protection_snapshot() == protected, protection_manifest_sha256=PROTECTED_SHA256,
        existing_outputs_overwritten=False,
        computation_scope='Precomputed scalar formatting/display only; no solver/fields/NumPy/table integration/clock loops/SSH',
        definitions=values['definitions'])
    write_json(work/'provenance.json', receipt)
    print(json.dumps(dict(figures=list(receipt['figures']), provenance=str(work/'provenance.json')), sort_keys=True))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
