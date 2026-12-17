#!/usr/bin/env python3
"""Pinned two-cell source-method diagnostic; scientific math is compute-only.

prepare(source_manifest, source_sha256, out_dir) creates immutable inputs/context.
verify(context, sha256) authenticates that context and all six source files.
analyze(context, sha256) authenticates receipts and parses the 112 native rows.
Only case_rows/extract_methods and byte/metadata utilities are local-test APIs.
No integrator is implemented in Python and no production globals are patched.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path, PurePosixPath
import platform
import re
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SPEC = HERE / 'ifrk_density_pair_spec.json'
SPEC_SHA256 = '95895d5b19926bbdb20c51278d5b67ddbe8886d48d25f12c2458fef652593c33'
SCHEMA = 'srmhd-ifrk-density-pair-context-v1'
ANALYSIS_SCHEMA = 'srmhd-ifrk-density-pair-analysis-v1'
METHODS = ('eSSPIFRK1', 'eSSPIFRK2', 'eSSPIFRK3')
CONTEXT, ANALYSIS = 'pair_context.json', 'analysis.json'


def need(condition, message):
    if not condition:
        raise ValueError(message)


def plain(path):
    p = Path(path)
    need(p.is_absolute() and '..' not in p.parts and not any(q.is_symlink() for q in (p, *p.parents)), 'plain absolute path required')
    return p


def relative(name):
    p = PurePosixPath(name)
    need(bool(p.parts) and p.as_posix() == name and not p.is_absolute() and '..' not in p.parts and '\\' not in name, 'unsafe relative path')
    return name


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read_json(path):
    def pairs(items):
        d = {}
        for k, v in items:
            need(k not in d, 'duplicate JSON key')
            d[k] = v
        return d
    return json.loads(plain(path).read_text(), object_pairs_hook=pairs,
                      parse_constant=lambda x: (_ for _ in ()).throw(ValueError('nonfinite JSON')))


def pinned(path, pin):
    need(type(pin) is str and re.fullmatch('[0-9a-f]{64}', pin), 'SHA256 pin required')
    need(sha(plain(path).read_bytes()) == pin, 'artifact SHA256 differs')
    return read_json(path)


def write_json(path, value):
    text = json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + '\n'
    with plain(path).open('x') as f:
        f.write(text)


def write_bytes(path, data):
    with plain(path).open('xb') as f:
        f.write(data)


def read_spec():
    return pinned(SPEC, SPEC_SHA256)


def compute_guard(environ=None, system=None, isolated=None, no_bytecode=None, root=None, cwd=None):
    s = read_spec()
    r = plain(ROOT if root is None else root)
    e = os.environ if environ is None else environ
    need((sys.flags.isolated if isolated is None else isolated) == 1 and bool(sys.dont_write_bytecode if no_bytecode is None else no_bytecode), 'compute requires -I -B')
    need((platform.system() if system is None else system) == 'Linux' and str(r) == s['remote_root'] and plain(Path.cwd() if cwd is None else cwd) == r, 'dedicated Linux compute root/cwd required')
    need(e.get('NSLOTS') == '4' and e.get('NHOSTS') == '1' and re.fullmatch('[1-9][0-9]*', e.get('JOB_ID', '')), 'allocated4slots/1host required')


def locations(out_dir=None, context=None):
    out = plain(ROOT / read_spec()['output'])
    if out_dir is not None:
        need(plain(out_dir) == out, 'noncanonical output root')
    if context is not None:
        need(plain(context) == out / CONTEXT, 'noncanonical context')
    return out


def extract_methods(raw):
    """Return the three complete, unchanged source byte ranges in source order."""
    parts = []
    for name in METHODS:
        pattern = rb'^  subroutine ' + name.encode() + rb'\([^\n]*\n.*?^  end subroutine ' + name.encode() + rb'\n'
        found = re.findall(pattern, raw, re.M | re.S)
        need(len(found) == 1, 'source method missing or duplicated')
        parts.append(found[0])
    return b'\n'.join(parts)


def case_rows():
    """Pure prescribed input parameters, without analytic solution evaluation."""
    s = read_spec()['design']
    rows = []
    for method in (0, 1):
        for rate in s['rates']:
            for delta in s['density_contrasts']:
                for n in s['nsteps']:
                    rows.append(dict(method_int=method, nstep=n, lambda_=rate, delta=delta, mean_D=s['main_mean_D'], T=s['T']))
        for c in s['controls']:
            rows.append(dict(method_int=method, nstep=c['nstep'], lambda_=c['lambda_'], delta=c['delta'], mean_D=c['mean_D'], T=s['T']))
    for i, row in enumerate(rows, 1):
        row['id'] = i
    need(len(rows) == 112 and sum(r['nstep'] for r in rows) == 98176, 'fixed matrix differs')
    return rows


def case_bytes():
    rows = case_rows()
    lines = ['112']
    for r in rows:
        lines.append('%d %d %d %.17g %.17g %.17g %.17g' % tuple(r[k] for k in ('id', 'method_int', 'nstep', 'lambda_', 'delta', 'mean_D', 'T')))
    return ('\n'.join(lines) + '\n').encode()


def source_authority(path, pin):
    s = read_spec()
    need(plain(path) == ROOT / 'audit/source_sha256.json', 'noncanonical source manifest')
    manifest = pinned(path, pin)
    need(type(manifest) is dict and set(manifest) == set(s['runtime_source_paths']) and len(manifest) == 6, 'exact six-source pool required')
    for name, digest in manifest.items():
        relative(name)
        need(type(digest) is str and re.fullmatch('[0-9a-f]{64}', digest) and sha(plain(ROOT / name).read_bytes()) == digest, 'runtime source differs')
    need(manifest[s['old_source']] == s['old_source_sha256'], 'original common source differs')
    need(manifest[s['native_source']] == s['native_source_sha256'], 'frozen native harness differs')
    raw = plain(ROOT / s['old_source']).read_bytes()
    need(sha(extract_methods(raw)) == s['include_sha256'], 'source method extraction differs')
    return manifest


def prepare(source_manifest, source_sha256, out_dir):
    compute_guard()
    out = locations(out_dir=out_dir)
    s = read_spec()
    manifest = source_authority(source_manifest, source_sha256)
    need(not out.exists() and not out.is_symlink() and out.parent.is_dir(), 'fresh output directory required')
    out.mkdir()
    try:
        inputs = {'pair_cases.dat': case_bytes(), 'ifrk_source_methods.inc': extract_methods((ROOT / s['old_source']).read_bytes()),
                  'ifrk_density_pair.F90': (ROOT / s['native_source']).read_bytes()}
        for name, data in inputs.items():
            write_bytes(out / name, data)
        ctx = dict(schema=SCHEMA, spec_sha256=SPEC_SHA256, source_manifest=str(source_manifest),
                   source_manifest_sha256=source_sha256, source_sha256=manifest,
                   files={n: dict(size_bytes=len(b), sha256=sha(b)) for n, b in inputs.items()},
                   case_count=112, planned_toy_steps=98176, native_programs_max=1, new_MHD_solver_runs=0,
                   candidate_adoption=False)
        write_json(out / CONTEXT, ctx)
        return ctx
    except Exception as error:
        write_json(out / 'prepare_failure.json', dict(pass_=False, error_type=type(error).__name__, partial_outputs_preserved=True))
        raise


def verify(context, pin):
    compute_guard()
    out = locations(context=context)
    ctx = pinned(context, pin)
    need(set(ctx) == {'schema', 'spec_sha256', 'source_manifest', 'source_manifest_sha256', 'source_sha256', 'files', 'case_count', 'planned_toy_steps', 'native_programs_max', 'new_MHD_solver_runs', 'candidate_adoption'}, 'context keys differ')
    need(ctx['schema'] == SCHEMA and ctx['spec_sha256'] == SPEC_SHA256 and ctx['case_count'] == 112 and ctx['planned_toy_steps'] == 98176 and ctx['native_programs_max'] == 1 and ctx['new_MHD_solver_runs'] == 0 and ctx['candidate_adoption'] is False, 'context scope differs')
    need(source_authority(ctx['source_manifest'], ctx['source_manifest_sha256']) == ctx['source_sha256'], 'context sources differ')
    expected = {'pair_cases.dat': case_bytes(), 'ifrk_source_methods.inc': extract_methods((ROOT / read_spec()['old_source']).read_bytes()),
                'ifrk_density_pair.F90': (ROOT / read_spec()['native_source']).read_bytes()}
    need(set(ctx['files']) == set(expected), 'input set differs')
    for name, raw in expected.items():
        need(ctx['files'][name] == dict(size_bytes=len(raw), sha256=sha(raw)) and plain(out / name).read_bytes() == raw, 'pinned native input differs')
    need(all(plain(p).is_file() for p in out.iterdir()), 'output aliases/subdirectories are forbidden')
    return ctx


def parse_output(path):
    """Strict table/schema parser only; oracle and numerical gates are elsewhere."""
    lines = plain(path).read_text().splitlines()
    need(len(lines) == 114 and lines[0] == '# ifrk_density_pair_v1', 'native output row/header count differs')
    m = re.fullmatch(r'# real_bits\s+([0-9]+)\s+precision\s+([0-9]+)\s+epsilon\s+(\S+)', lines[1])
    need(m is not None, 'native real-kind header differs')
    number = lambda x: float(x.lower().replace('d', 'e'))
    eps = number(m[3])
    need(int(m[1]) == 64 and int(m[2]) == 15 and eps == sys.float_info.epsilon, 'native real precision differs')
    rows = []
    for text, expected in zip(lines[2:], case_rows()):
        columns = text.split()
        need(len(columns) == 24, 'native output column count differs')
        for i in (0, 1, 2, 21, 22):
            need(re.fullmatch('[0-9]+', columns[i]) is not None, 'integer native output required')
        row = [int(v) if i in (0, 1, 2, 21, 22) else number(v) for i, v in enumerate(columns)]
        need(all(math.isfinite(v) for v in row), 'nonfinite native output')
        need(row[:3] == [expected['id'], expected['method_int'], expected['nstep']], 'native case order/identity differs')
        need(row[3:7] == [expected[k] for k in ('lambda_', 'delta', 'mean_D', 'T')], 'native case parameters differ')
        rows.append(row)
    return eps, rows


def oracle(row):
    """Stable analytic endpoints; never called by local metadata tests."""
    compute_guard()
    rate, delta, mean, end = row[3:7]
    m0 = math.log(mean) + .5 * math.log1p(-delta * delta)
    a0 = math.atanh(delta)
    if row[1] == 0:
        return m0, a0 * math.exp(-rate * end), m0, a0
    d = delta * math.exp(-rate * end)
    return math.log(mean) + .5 * math.log1p(-d * d), math.atanh(d), m0, a0


def receipt_checks(out, ctx):
    s = read_spec()
    comp, attempt, proc, build = (read_json(out / n) for n in ('compile.json', 'attempt.json', 'process_exit.json', 'build_attempt.json'))
    exe = plain(out / 'ifrk_density_pair')
    need(exe.is_file() and os.access(exe, os.X_OK), 'native executable required')
    executable_sha = sha(exe.read_bytes())
    for d in (comp, proc):
        need(d['status'] == 0 and d['timed_out'] is False and type(d['elapsed_s']) in (int, float) and math.isfinite(d['elapsed_s']) and d['elapsed_s'] >= 0 and d['exe_sha256'] == executable_sha, 'compile/native receipt failed')
    need(type(comp['argv']) is list and bool(comp['argv']) and Path(comp['argv'][0]).is_absolute() and Path(comp['argv'][0]).name == s['compiler']['command'] and comp['argv'][1:] == s['compiler']['flags'], 'compiler command differs')
    need(comp['source_sha256'] == ctx['files']['ifrk_density_pair.F90']['sha256'] and comp['include_sha256'] == ctx['files']['ifrk_source_methods.inc']['sha256'], 'compile source pins differ')
    need(build['ordinal'] == 1 and build['compile_attempts'] == 1 and build['retry'] is False and build['argv'] == comp['argv'] and build['source_sha256'] == comp['source_sha256'] and build['include_sha256'] == comp['include_sha256'], 'single compile attempt differs')
    input_sha = ctx['files']['pair_cases.dat']['sha256']
    need(attempt['compile_attempts'] == 1 and attempt['native_runs'] == 1 and attempt['planned_toy_steps'] == 98176 and attempt['retry'] is False and attempt['input_sha256'] == proc['input_sha256'] == input_sha and attempt['exe_sha256'] == executable_sha, 'single native/input authority differs')
    need(plain(out / 'native.log').read_text().splitlines().count('PAIR_COMPLETE 112') == 1, 'native completion sentinel missing/duplicated')
    return dict(exe_sha256=executable_sha, compile_attempts=1, native_programs=1, new_MHD_solver_runs=0)


def analyze(context, pin):
    compute_guard()
    out = locations(context=context)
    ctx = verify(context, pin)
    need(not (out / ANALYSIS).exists(), 'existing analysis protected')
    result = dict(schema=ANALYSIS_SCHEMA, pass_=False, notes=[], rows=[], gates={},
                  context_sha256=pin, candidate_adoption=False, production_adoption=False, new_MHD_solver_runs=0,
                  limitations=read_spec()['design']['limitations'])
    try:
        result['execution'] = receipt_checks(out, ctx)
        eps, rows = parse_output(out / 'pair_output.dat')
        all_ok = True
        selected = {}
        for r in rows:
            ident, method, n = r[:3]
            exact_m, exact_a, m0, a0 = oracle(r)
            scale = max(1., abs(m0), abs(a0))
            tol0 = 256 * eps * scale
            bound = 256 * eps * n * (1 + r[3] * r[6]) * scale
            error = math.hypot(r[11] - exact_m, r[12] - exact_a)
            nm = r[3] * math.sinh(a0)**2 if method == 1 else 0.
            na = r[3] * (a0 - math.sinh(a0) * math.cosh(a0)) if method == 1 else 0.
            finite_positive = r[17] > 0 and r[13] > 0 and r[14] > 0 and r[23] == 0 and all(r[i] >= 0 for i in (18, 19, 20))
            initial_ok = abs(r[9] - m0) <= tol0 and abs(r[10] - a0) <= tol0
            rhs_ok = abs(r[15] - nm) <= 256 * eps * max(1., abs(nm)) and abs(r[16] - na) <= 256 * eps * max(1., abs(na))
            clock_ok = r[7] == r[6] / n and r[8] == r[6] and r[21] == 3 * n and r[22] == n
            semi_ok = method == 0 or r[20] <= 256 * eps
            log_ok = method == 1 or error <= bound
            control = r[4] == 0 or r[3] == 0
            control_ok = not control or math.hypot(r[11] - m0, r[12] - a0) <= bound
            density_ok = all(abs(x - y) <= 256 * eps * max(1., abs(y)) for x, y in ((r[13], math.exp(r[11] + r[12])), (r[14], math.exp(r[11] - r[12]))))
            gates = dict(finite_positive=finite_positive, initial_oracle=initial_ok, initial_RHS=rhs_ok, clock_counts=clock_ok, split_semimass=semi_ok, log_roundoff=log_ok, stationary_control=control_ok, endpoint_density=density_ok)
            good = all(gates.values())
            all_ok = all_ok and good
            d = r[4] * math.exp(-r[3] * r[6])
            exact_D_m = math.log(r[5]) + .5 * math.log1p(-d*d)
            exact_D_a = math.atanh(d)
            result['rows'].append(dict(id=ident, method='split' if method else 'log', nstep=n, rate=r[3], delta=r[4], mean_D=r[5], pass_=good, gates=gates,
                                       error_log_RMS=error, roundoff_bound=bound, error_resolved=error > bound,
                                       final_m=r[11], final_a=r[12], exact_m=exact_m, exact_a=exact_a,
                                       analytic_log_vs_exact_D_model_difference=math.hypot(exact_m-exact_D_m, exact_a-exact_D_a) if method == 0 else 0.,
                                       mass_change=r[13] + r[14] - 2 * r[5], min_D_all=r[17], max_abs_s_all=r[18],
                                       max_semimass_abs_stages=r[19], max_semimass_scaled_stages=r[20], max_imag_all=r[23],
                                       interpretation='own-equation oracle; stiff sweep reported-only, except fixed integrity/roundoff/semimass gates'))
            if method == 1 and r[3] == 1 and r[4] == .7 and n in (64, 128, 256):
                selected[n] = (error, bound)
        need(set(selected) == {64, 128, 256}, 'fixed fine-order points missing')
        result['reported_convergence'] = []
        for method in ('log', 'split'):
            for rate in read_spec()['design']['rates']:
                for delta in read_spec()['design']['density_contrasts']:
                    family = sorted((r for r in result['rows'] if r['method'] == method and r['rate'] == rate and r['delta'] == delta), key=lambda r: r['nstep'])
                    pairs = []
                    for a, b in zip(family, family[1:]):
                        ea, eb = a['error_log_RMS'], b['error_log_RMS']
                        ratio = ea / eb if eb else None
                        need(ratio is None or math.isfinite(ratio), 'unrepresentable error ratio')
                        p = math.log2(ratio) if ratio is not None and ratio > 0 else None
                        pairs.append(dict(n_coarse=a['nstep'], n_fine=b['nstep'], ratio=ratio, observed_order=p,
                                          roundoff_resolved=a['error_resolved'] and b['error_resolved']))
                    result['reported_convergence'].append(dict(method=method, rate=rate, delta=delta, pairs=pairs, classification='reported_only'))
        orders = []
        for a, b in ((64, 128), (128, 256)):
            ea, ba = selected[a]
            eb, bb = selected[b]
            resolved = ea > ba and eb > bb
            p = math.log2(ea / eb) if resolved else None
            orders.append(dict(n_coarse=a, n_fine=b, error_coarse=ea, error_fine=eb, resolved=resolved, observed_order=p, pass_=p is not None and 2.5 <= p <= 3.5))
        result['fixed_fine_orders'] = orders
        result['gates'] = dict(all_row_integrity=all_ok, fixed_fine_order=all(x['pass_'] for x in orders))
        result['pass_'] = all(result['gates'].values())
        result['observed_sha256'] = {n: sha(plain(out / n).read_bytes()) for n in ('pair_output.dat', 'native.log', 'compile.json', 'build_attempt.json', 'attempt.json', 'process_exit.json')}
        # A finite-only serialization preflight prevents a false JSON success.
        json.dumps(result, allow_nan=False)
    except Exception as error:
        result['pass_'] = False
        result['notes'].append(dict(error_type=type(error).__name__, message=str(error)))
        # Keep valid prior rows; never turn overflow into a JSON NaN/Infinity.
        try:
            json.dumps(result, allow_nan=False)
        except ValueError:
            result = dict(schema=ANALYSIS_SCHEMA, pass_=False, notes=[dict(error_type=type(error).__name__, message='nonfinite analysis rejected')], partial_outputs_preserved=True, candidate_adoption=False, production_adoption=False, new_MHD_solver_runs=0)
    write_json(out / ANALYSIS, result)
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    p = sub.add_parser('prepare')
    p.add_argument('--source-manifest', type=Path, required=True)
    p.add_argument('--source-sha256', required=True)
    p.add_argument('--out-dir', type=Path, required=True)
    for name in ('verify', 'analyze'):
        p = sub.add_parser(name)
        p.add_argument('--context', type=Path, required=True)
        p.add_argument('--sha256', required=True)
    args = parser.parse_args(argv)
    compute_guard()
    if args.command == 'prepare':
        prepare(args.source_manifest, args.source_sha256, args.out_dir)
        result = dict(pass_=True, case_count=112, planned_toy_steps=98176, native_programs=0)
    elif args.command == 'verify':
        verify(args.context, args.sha256)
        result = dict(pass_=True, verified=True, native_programs=0)
    else:
        result = analyze(args.context, args.sha256)
    print(json.dumps(result, allow_nan=False))
    return 0 if result['pass_'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
