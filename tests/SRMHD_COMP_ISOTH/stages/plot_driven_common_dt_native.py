#!/usr/bin/env python3
"""Render already computed window scalars; no field/table/trajectory analysis.

Only the pinned successful native summary is consumed. The driver uses the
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
PACKET = ROOT/'tasks/SRMHD_COMP_ISOTH/driven_native_fig_20261211'
DEFAULT_SUMMARY = HERE.parent/'runs/driven_dyadic_dt_native_20261210_archive/tests/SRMHD_COMP_ISOTH/runs/driven_dyadic_dt_20261210/summary_driven_common_dt_native.json'
SUMMARY_SHA256 = '8d13873217fff81540b3fe0e68e874dbb4d60ef733296704266be7ad7d19cc89'
GNUPLOT = Path('/opt/homebrew/bin/gnuplot')
NAMES = ('cold_N64_chi0p01_8TA', 'cold_N128_chi0p01_8TA')
PINS = dict(base_source_sha256='7a55fb938cf4cb1905e6ed916b048fdceea5865b8f779082efd443bd566a4f1d',
            extension_source_sha256='ad3ebf0a1388cff657cec7a84d012934dd57d9ad3b973490886da10e137093fd',
            preflight_transfer_sha256='18e6b64810ca6eb2dcccf04d40d9163322a9735112e945823e0c068c0b818239')
STEMS = ('driven_common_dt_native_mass_20261211', 'driven_common_dt_native_budget_20261211',
         'driven_common_dt_native_windows_20261211')
INTERVALS = ('2_3TA', '3_4TA', '4_5TA', '5_6TA', '6_7TA', '7_8TA')
ENDPOINTS = ((0, '0_4TA', 'drift_start', 'start'), (2, '2_3TA', 'drift_start', 'start'),
             (3, '2_3TA', 'drift_end', 'end'), (4, '3_4TA', 'drift_end', 'end'),
             (5, '4_5TA', 'drift_end', 'end'), (6, '5_6TA', 'drift_end', 'end'),
             (7, '6_7TA', 'drift_end', 'end'), (8, '7_8TA', 'drift_end', 'end'))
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


def load_summary(path, pin):
    need(pin == SUMMARY_SHA256, 'this figure protocol requires the fixed audited summary SHA')
    before = describe(path); need(before['sha256'] == pin, 'summary external SHA differs')
    data = json.loads(path.read_text())
    need(data['schema'] == 'srmhd-driven-common-dt-native-v1' and data['pass_'] is True
         and data['classification'] == 'operational_only' and data['scientific_verdict'] == 'not_assessed', 'summary consumption metadata differs')
    need(all(data[k] == v for k, v in PINS.items()), 'summary source authorities differ')
    need([r['case'] for r in data['cases']] == list(NAMES), 'canonical case order required')
    clocks = []
    for case in data['cases']:
        need(case['schema'] == data['schema'] and case['pass_'] is True
             and case['scientific_verdict'] == 'not_assessed' and case['classification'] == 'operational_only'
             and all(case[k] == v for k, v in PINS.items()), 'case consumption metadata differs')
        clocks.append(case['clock_plan'])
    need(clocks[0] == clocks[1] and clocks[0]['dt'] == 0.003960252611094006
         and clocks[0]['steps'] == 13312 and clocks[0]['dt_hex'] == '0x1.038a0372d4000p-8',
         'fixed common clock metadata differs')
    return data, before


def export_values(summary):
    """Copy signed scalar leaves and their source keys; only unit scaling/positions are added."""
    cases = []
    for index, case in enumerate(summary['cases']):
        byname = {w['name']: (i, w) for i, w in enumerate(case['windows'])}
        need(len(byname) == len(case['windows']), 'unique precomputed window names required')
        def locate(name):
            i, w = byname[name]
            return w, '/cases/%d/windows/%d' % (index, i)
        cumulative, intervals, budget, measures = [], [], [], []
        for nominal, name, key, edge in ENDPOINTS:
            w, pointer = locate(name); value = number(w['signed']['mass_over_M0'][key])
            cumulative.append(dict(nominal_TA=nominal, actual_TA=number(w['actual_'+edge+'_TA']),
                actual_time=number(w['actual_'+edge+'_time']), signed_ratio=value, percent=number(100*value),
                source_window=name, source_key=pointer+'/signed/mass_over_M0/'+key))
        for name in INTERVALS:
            w, pointer = locate(name)
            timing = {k: number(w[k]) for k in ('actual_start_TA', 'actual_end_TA', 'actual_start_time', 'actual_end_time', 'nominal_start_TA', 'nominal_end_TA')}
            position = (timing['actual_start_TA']+timing['actual_end_TA'])/2
            value = number(w['signed']['mass_over_M0']['change'])
            intervals.append(dict(name=name, **timing, display_center_TA=position, signed_ratio=value,
                percent=number(100*value), source_key=pointer+'/signed/mass_over_M0/change'))
            row = dict(name=name, **timing, display_center_TA=position, values={}, source_keys={})
            for key, _, group, leaf in MEASURES:
                row['values'][key] = number(w[group][leaf]); row['source_keys'][key] = pointer+'/'+group+'/'+leaf
            measures.append(row)
        w, pointer = locate('0_8TA')
        for category, (label, key) in enumerate(BUDGET, 1):
            value = number(w['signed']['mass_over_M0'][key]); percent = number(100*value)
            budget.append(dict(category=category, label=label, key=key, signed_ratio=value,
                signed_percent=percent, absolute_percent=abs(percent), sign='+' if value > 0 else '-' if value < 0 else '0',
                source_window='0_8TA', actual_start_TA=w['actual_start_TA'], actual_end_TA=w['actual_end_TA'],
                source_key=pointer+'/signed/mass_over_M0/'+key))
        cases.append(dict(case=case['case'], cumulative=cumulative, intervals=intervals, budget=budget, measures=measures))
    return dict(schema='srmhd-driven-native-window-plot-values-v1', summary_sha256=SUMMARY_SHA256,
        classification='reported_only', scientific_verdict='not_assessed', cases=cases,
        definitions=dict(cumulative='Stored drift_start/drift_end only at nominal0,2,3,4,5,6,7,8; no point at1TA and no window re-summation',
            intervals='Precomputed signed mass change in six nominal one-TA windows; horizontal spans show actual window endpoints',
            measures='Precomputed closed-window RMS/means/sampled extrema; stage1 peak uses half-open start:end; points are window statistics, not instantaneous samples',
            sigma_b_mean='Trapezoidal time mean of the instantaneous integral ratio int(b2)/(h*int(rho)); not a local sigma spatial average or a ratio of time means',
            Aeff='Precomputed closed-window RMS amplitude sqrt(time_mean(2EdB/(V*B0^2)))',
            Ms='Usual rms Mach number v_rms/a, not proper Mach',
            budget='Absolute display only; signed values retained; exact zeros omitted from log axis without floor substitution; direct RJD is included in N and not additive',
            scope='One common OU path; grid plus N-dependent hyper/RJD sensitivity; no convergence/stationarity/accuracy verdict',
            display_arithmetic='Only multiplication by100, absolute value/sign, and midpoint positions; no tables/fields/integration/clock replay'))


def quote(value):
    return '"'+str(value).replace('\\', '\\\\').replace('"', '\\"').replace('\n', '\\n')+'"'


def write_tables(work, values):
    tables = {}
    for i, case in enumerate(values['cases']):
        for kind in ('cumulative', 'intervals', 'budget', 'measures'):
            p = work/(STYLE[i][3]+'_'+kind+'.tsv'); rows = []
            for row in case[kind]:
                if kind == 'cumulative':
                    fields = (row['actual_TA'], row['percent'])
                elif kind == 'intervals':
                    fields = (row['display_center_TA'], row['percent'], row['actual_start_TA'], row['actual_end_TA'])
                elif kind == 'budget':
                    fields = (row['category']+(-.10 if i == 0 else .10), row['absolute_percent'], row['sign'], row['signed_percent'])
                else:
                    fields = (row['display_center_TA'], row['actual_start_TA'], row['actual_end_TA'], *[row['values'][m[0]] for m in MEASURES])
                rows.append('\t'.join(repr(v) if type(v) in (float, int) else str(v) for v in fields))
            write_new(p, '# Display scalars only; source pointers and signed values in values.json\n'+'\n'.join(rows)+'\n')
            tables[i, kind] = p
    return tables


def paired(tables, kind, using, style='points', *, labels=False, titles=True):
    commands = []
    for i, (color, point, size, label) in enumerate(STYLE):
        commands.append(quote(tables[i, kind])+' using '+using+' with '+style+
            (' offset 0,0.9' if labels else ' pt %d ps %s lw 1.5' % (point, size))+
            (' tc rgb ' if labels else ' lc rgb ')+quote(color)+(' title '+quote(label) if titles else ' notitle'))
    return ', \\\n    '.join(commands)


def common_style():
    return 'set border lw 1.1\nset tics out\nset grid ytics lc rgb "#dddddd"\nset key top right\nset format y "%g"\n'


def window_axis():
    ticks = ', '.join('"%d-%d" %s' % (i, i+1, i+.5) for i in range(2, 8))
    return 'set xrange [1.8:8.2]\nset xtics ('+ticks+')\nset xlabel "Nominal window in T_A (actual endpoints exported)"\n'


def bodies(tables, values):
    mass = common_style()+'set multiplot layout 2,1 title "Mass changes: one common OU path; grid + regularization sensitivity (reported only)"\n'
    mass += 'set title "Stored cumulative drift endpoints only; no 1 TA point or continuous trajectory"\nset ylabel "(M-M0)/M0 [%]"\nset xlabel "Endpoint time / T_A (actual)"\nset xrange [-0.2:8.2]\nset xtics (0,2,3,4,5,6,7,8)\n'
    mass += 'plot '+paired(tables, 'cumulative', '1:2')+'\n'
    mass += window_axis()+'set key off\nset title "Signed mass changes; horizontal bars span one-TA windows (not uncertainty)"\nset ylabel "Window Delta M/M0 [%]"\n'
    mass += 'plot '+paired(tables, 'intervals', '1:2:3:4', 'xerrorbars', titles=False)+'\nunset multiplot\n'
    budget = common_style()+'set title "Nominal0-8TA mass budget: magnitudes with literal source signs\\nOne common OU path; grid + regularization sensitivity (reported only)"\nset logscale y\nset yrange [1e-18:10]\nset ylabel "Absolute change or integral / M0 [%]"\nset xrange [0.5:5.5]\nset xlabel "Direct RJD is inside N; do not stack or add it again. Exact zeros are omitted, never floored."\n'
    budget += 'set xtics ('+', '.join(quote(label)+' '+str(i) for i, (label, _) in enumerate(BUDGET, 1))+')\n'
    for i, case in enumerate(values['cases']):
        for row in case['budget']:
            if row['absolute_percent'] == 0:
                budget += 'set label '+quote('0 ('+STYLE[i][3]+')')+' at first '+str(row['category']+(-.10 if i == 0 else .10))+', graph '+str(.04+.05*i)+' center textcolor rgb '+quote(STYLE[i][0])+'\n'
    budget += 'plot '+paired(tables, 'budget', '1:($2>0?$2:1/0)')+', \\\n    '+paired(tables, 'budget', '1:($2>0?$2:1/0):3', 'labels', labels=True, titles=False)+'\n'
    windows = common_style()+'set multiplot layout 3,2 title "Window statistics, not instantaneous samples or trajectories; horizontal bars span windows (not uncertainty)\\nOne common OU path; grid + regularization sensitivity (reported only)"\n'
    for i, (_, title, _, _) in enumerate(MEASURES):
        windows += window_axis()+'set title '+quote(title)+'\nset ylabel "Dimensionless"\n'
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
    parser.add_argument('--outdir', type=Path, default=FIG); parser.add_argument('--work', type=Path, default=PACKET/'render')
    args = parser.parse_args(argv); summary = plain(args.summary); outdir = plain(args.outdir); work = plain(args.work)
    need(outdir == FIG or FIG in outdir.parents, 'figure outputs must remain under model fig')
    need(not outdir.exists() or outdir.is_dir(), 'figure output directory required')
    need(PACKET in work.parents and not work.exists() and work.parent.is_dir(), 'new private render work directory required')
    outputs = [outdir/(stem+'.'+fmt) for stem in STEMS for fmt in ('pdf', 'png')]
    need(all(not p.exists() and not p.is_symlink() for p in outputs), 'preserve existing figure outputs')
    data, before = load_summary(summary, args.sha256); source = describe(Path(__file__))
    need(GNUPLOT.is_file() and os.access(GNUPLOT, os.X_OK), 'fixed gnuplot executable missing')
    program = GNUPLOT.resolve(strict=True); program_before = describe(program)
    work.mkdir(); values = export_values(data); write_json(work/'values.json', values)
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
    need(describe(summary) == before and describe(Path(__file__)) == source and describe(program) == program_before,
         'input/driver/renderer bytes changed during rendering')
    outdir.mkdir(parents=True, exist_ok=True)
    for p, target in zip(staged, outputs):
        with p.open('rb') as f, target.open('xb') as g: shutil.copyfileobj(f, g)
        need(describe(p) == describe(target), 'published figure bytes differ')
    artifacts = {p.name: describe(p) for p in work.iterdir() if p.is_file()}
    receipt = dict(schema='srmhd-driven-native-window-plot-receipt-v1', classification='reported_only', scientific_verdict='not_assessed',
        input=dict(path=str(summary), **before), driver=dict(path=str(Path(__file__).resolve()), **source),
        gnuplot=dict(requested=str(GNUPLOT), executable=str(program), version=version, **program_before),
        figures={p.relative_to(ROOT).as_posix(): describe(p) for p in outputs}, work_artifacts=artifacts,
        summary_unchanged=describe(summary) == before, existing_outputs_overwritten=False,
        computation_scope='Precomputed scalar formatting/display only; no solver/fields/NumPy/table integration/clock loops/SSH',
        definitions=values['definitions'])
    write_json(work/'provenance.json', receipt)
    print(json.dumps(dict(figures=list(receipt['figures']), provenance=str(work/'provenance.json')), sort_keys=True))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
