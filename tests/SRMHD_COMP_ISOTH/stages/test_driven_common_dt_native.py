#!/usr/bin/env python3
"""Native extension guards; science/input phases require one compute allocation.

No test launches the native solver or submits a job. Input tests use actual
copied source/IC/proofs and explicit MPI/checker stubs on that disposable copy.
"""
import argparse
import ast
import copy
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import types
import unittest
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location('native_candidate', HERE/'driven_common_dt_native.py')
N = importlib.util.module_from_spec(SPEC); SPEC.loader.exec_module(N)
ARGS = None


class TempTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(dir=ARGS.work_dir)
        self.addCleanup(self.temp.cleanup); self.root = Path(self.temp.name).resolve()


class StdlibTests(TempTests):
    def test_separate_exact_base334_and_extension3(self):
        base = {'source%d'%i: 'a'*64 for i in range(334)}
        ext = {name: 'b'*64 for name in N.EXTENSIONS}; N.source_maps(base, ext)
        collision = dict(base); collision.pop('source0'); collision[N.EXTENSIONS[0]] = 'b'*64
        for bad_base, bad_ext in ((dict(list(base.items())[:-1]), ext), (base, dict(list(ext.items())[:-1])),
                                  (collision, ext), (base, dict(ext, arbitrary='c'*64))):
            with self.assertRaises(ValueError): N.source_maps(bad_base, bad_ext)
        self.assertEqual(N.C.SOURCE_COUNT, 334); self.assertEqual(N.C.COMPILED_PIN, '198491a8d174fb8ce3cd48bb003abfc5ad8df3638d145732b0d19c43612f883d')

    def test_external_sha_and_old_base_cannot_be_rebased(self):
        p = self.root/'authority.json'; N.write_json(p, dict(value=1)); pin = N.digest(p)
        self.assertEqual(N.pinned(p, pin), dict(value=1))
        p.write_text('{"value":2}')
        with self.assertRaises(ValueError): N.pinned(p, pin)
        with self.assertRaises(ValueError): N.verify_sources(p, N.digest(p), p, N.digest(p), root=self.root)
        self.assertNotEqual(N.BASE_PIN, N.PREFLIGHT_PIN)

    def test_relative_paths_aliases_and_nonregular_files(self):
        p = self.root/'file'; p.write_text('fixture'); (self.root/'alias').symlink_to(p)
        for bad in ('../file', '/file', 'a/../file', 'a\\file', 'alias'):
            with self.assertRaises(ValueError): N.safe(self.root, bad)
        with self.assertRaises(ValueError): N.safe(self.root, 'missing')
        with self.assertRaises(ValueError): N.plain(self.root)

    def test_finite_exclusive_output_and_classification(self):
        p = self.root/'result.json'; N.write_json(p, N.partial_record(N.NAMES[0])); before = p.read_bytes()
        with self.assertRaises(ValueError): N.write_json(p, dict(value=2))
        self.assertEqual(p.read_bytes(), before)
        bad = self.root/'bad.json'
        with self.assertRaises(ValueError): N.write_json(bad, dict(value=float('nan')))
        self.assertFalse(bad.exists())
        with self.assertRaises(ValueError): N.write_json(bad, dict(schema=N.SCHEMA, classification='accuracy', scientific_verdict='pass'))

    def test_missing_allocation_precedes_scientific_import(self):
        modules = {k for k in sys.modules if k == 'numpy' or k.startswith('numpy.')}
        with patch.dict(os.environ, {}, clear=True):
            with self.assertRaises(ValueError): N.science()
        self.assertEqual(modules, {k for k in sys.modules if k == 'numpy' or k.startswith('numpy.')})
        tree = ast.parse((HERE/'driven_common_dt_native.py').read_text())
        self.assertFalse(any(isinstance(n, (ast.Import, ast.ImportFrom)) and 'numpy' in ast.dump(n) for n in tree.body))

    def test_partial_cases_never_create_comparison_acceptance(self):
        records = [N.partial_record(n) for n in N.NAMES]
        self.assertFalse(N.comparison(records)['available'])
        records[0]['pass_'] = True; self.assertFalse(N.comparison(records)['available'])
        self.assertEqual(records[1]['native_status']['state'], 'not_run')
        self.assertIsNone(records[1]['windows'])
        with self.assertRaises(ValueError): N.partial_record('unknown_case')

    def test_incomplete_prerequisite_receipts_rejected(self):
        d = dict(pass_=True, phase='science', tests=6, expected_tests=6, skips=0, errors=0, failures=0, source_unchanged=True)
        N.receipt_gate(d, 'science', 6)
        for key, value in [('pass_', False), ('tests', 5), ('expected_tests', 5), ('skips', 1), ('errors', 1), ('failures', 1), ('source_unchanged', False)]:
            with self.subTest(key=key), self.assertRaises(ValueError): N.receipt_gate(dict(d, **{key: value}), 'science', 6)

    def test_cli_guard_and_no_old_globals_or_regeneration(self):
        tree = ast.parse((HERE/'driven_common_dt_native.py').read_text())
        forbidden = {'prepare', 'verify_inputs', 'check_run', 'analyze', 'generate', 'load_reference'}
        for node in ast.walk(tree):
            if isinstance(node, (ast.Assign, ast.AnnAssign, ast.AugAssign)):
                for target in node.targets if isinstance(node, ast.Assign) else [node.target]:
                    self.assertFalse(isinstance(target, ast.Attribute) and isinstance(target.value, ast.Name)
                                     and target.value.id in ('C', 'P', 'K', 'W', 'G'))
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and isinstance(node.func.value, ast.Name):
                if node.func.value.id == 'C':
                    self.assertNotIn(node.func.attr, {'prepare', 'generate'})
                elif node.func.value.id in ('P', 'K', 'W', 'G'):
                    self.assertNotIn(node.func.attr, forbidden)
        with patch.dict(os.environ, {}, clear=True):
            with self.assertRaises(ValueError):
                N.main(['install', '--base-manifest', str(self.root/'absent'), '--base-sha256', N.BASE_PIN,
                        '--extension-manifest', str(self.root/'absent2'), '--extension-sha256', '0'*64])
        self.assertFalse((self.root/'native_context.json').exists())
        # Execute only the real batch's stdlib copy/stub guard, never its shell
        # body or commands. Tiny files stand in for executable stub authorities.
        text = (HERE/'job-driven-common-dt-native.sh').read_text()
        body = re.search(r"<<'STUB'\n(.*?)\nSTUB", text, re.S).group(1)
        block = ast.parse(body)
        block.body = [n for n in block.body if not isinstance(n, (ast.Import, ast.ImportFrom))]
        guard = compile(block, '<actual-batch-copy-guard>', 'exec')
        origin = self.root/'calliope_srmhd_driven_dyadic_dt_native_20261210'
        root = origin/'audit/native_input_work/fixture/native_test_copy'
        stubs = root/'audit/stubs'; stubs.mkdir(parents=True)
        for name in ('mpi', 'checker'):
            p = stubs/name; p.write_text('fixture'); p.chmod(0o700)
        marker = root/'audit/native_test_copy.json'
        data = dict(schema='srmhd-native-test-copy-v1', original_root=str(origin), copy_root=str(root),
                    context_sha256='a'*64, extension_sha256='b'*64)
        marker.write_text(json.dumps(data)); event = stubs/'events'
        argv = ['guard', str(root), str(root/'audit/native_context.json'), str(stubs/'mpi'), str(stubs/'checker'), str(event), 'a'*64, 'b'*64]
        def run_guard(values=argv):
            exec(guard, dict(Path=Path, json=json, os=os, sys=types.SimpleNamespace(argv=values)))
        run_guard()
        with self.assertRaises(AssertionError): run_guard([argv[0], str(origin), str(origin/'audit/native_context.json'), *argv[3:]])
        for key, value in (('original_root', str(root)), ('context_sha256', '0'*64), ('copy_root', str(self.root))):
            marker.write_text(json.dumps(dict(data, **{key: value})))
            with self.subTest(key=key), self.assertRaises(AssertionError): run_guard()
        marker.write_text(json.dumps(data)); event.write_text('existing')
        with self.assertRaises(AssertionError): run_guard()
        event.unlink()
        alias_parent = root.parent/'alias_parent'; alias_parent.mkdir()
        alias = alias_parent/'native_test_copy'; alias.symlink_to(root, target_is_directory=True)
        with self.assertRaises(AssertionError): run_guard([argv[0], str(alias), str(alias/'audit/native_context.json'), *argv[3:]])
        outside = self.root/'outside/native_test_copy'; (outside/'audit').mkdir(parents=True)
        (outside/'audit/native_test_copy.json').write_text(json.dumps(dict(data, copy_root=str(outside))))
        with self.assertRaises(AssertionError): run_guard([argv[0], str(outside), str(outside/'audit/native_context.json'), *argv[3:]])


class AnalyticTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.np, cls.P, cls.K, _, _ = N.science()

    def fixture(self):
        np = self.np; cj = N.C.expected_case(64, self.P); n, dt = N.NSTEPS, cj['dt']
        shapes = {'conservation.dat': (n+1, 27), 'budget.dat': (n, 27), 'cfl.dat': (n, 7), 'reg.dat': (n, 6)}
        tables = {name: np.zeros(shape) for name, shape in shapes.items()}
        for name, a in tables.items(): a[:, 0] = np.arange(len(a))*dt; a[:, 1] = dt
        c, f, r = [tables[k] for k in ('conservation.dat', 'cfl.dat', 'reg.dat')]
        c[:, 17:21] = 1.; c[:, 21] = 1.; f[:, 2] = cj['dt_adv']; r[:, 2] = cj['dt_reg']
        stats = dict(reg_on=True, calls=3*n, active_calls=0, invalid_calls=0, max_nu_ratio=0.)
        return tables, cj, stats

    def test_00_valid_allrows_then_fixed_dt_clock_schema_negative(self):
        tables, cj, stats = self.fixture(); N.table_gates(tables, cj, stats)
        for name, row, col, value in [('budget.dat', -1, 1, cj['dt']/2), ('conservation.dat', 7353, 0, 999.), ('reg.dat', -1, 5, self.np.nan)]:
            before = tables[name][row, col]; tables[name][row, col] = value
            with self.subTest(name=name), self.assertRaises(ValueError): N.table_gates(tables, cj, stats)
            tables[name][row, col] = before
        tables['cfl.dat'] = tables['cfl.dat'][:-1]
        with self.assertRaises(ValueError): N.table_gates(tables, cj, stats)

    def test_10_every_row_bounded_integer_counts_including_0_100(self):
        tables, cj, stats = self.fixture(); c, f = tables['conservation.dat'], tables['cfl.dat']
        for a, mx, av in ((c, 23, 24), (f, 5, 6)):
            a[-1, mx] = 100; a[-1, av] = 100; N.table_gates(tables, cj, stats)
            for maximum, mean in ((101., 0.), (.5, 0.), (1., 0.), (1., 1./(2*cj['N']**3)), (100., 1.e308)):
                a[-1, mx], a[-1, av] = maximum, mean
                with self.np.errstate(over='raise', invalid='raise'), self.assertRaises(ValueError): N.table_gates(tables, cj, stats)
            a[-1, mx] = a[-1, av] = 0.

    def test_20_causal_and_stage1_global_RJD_failures(self):
        tables, cj, stats = self.fixture()
        for key, value in [('calls', 39935), ('invalid_calls', 1), ('active_calls', 39937), ('max_nu_ratio', 1.1)]:
            with self.assertRaises(ValueError): N.table_gates(tables, cj, dict(stats, **{key: value}))
        for name, col, value in [('cfl.dat', 2, cj['dt']/2), ('reg.dat', 2, cj['dt']/2), ('reg.dat', 3, .5), ('reg.dat', 4, 1.1), ('reg.dat', 5, -1.)]:
            before = tables[name][-1, col]; tables[name][-1, col] = value
            with self.assertRaises(ValueError): N.table_gates(tables, cj, stats)
            tables[name][-1, col] = before
        tables['reg.dat'][:, 3] = .5
        N.table_gates(tables, cj, dict(stats, active_calls=39936, max_nu_ratio=.5))  # activity is not a new gate.

    def test_30_actual_recovery_physical25_tolerance_and_nit_separate(self):
        np, P, K = self.np, self.P, self.K; g = P.G.Grid(4, 4, 4)
        rho = np.ones((4, 4, 4)); v = np.zeros((3, 4, 4, 4)); B = np.zeros_like(v); B[2] = 1.
        m = P.S3.Map(g, .01, dissip=None); u = m.state(*P.G.state_from_prim(g, .01, rho, v, B))
        p = m.prim(m.filter_state(u)); mo = m.monitors(p); expected = np.asarray([m.cons_row(0., .001, mo, mo['M'])])
        scale = max(abs(mo['M']), abs(mo['E']), 1.); actual = expected.copy()
        self.assertEqual(K.physical_rows(actual, expected, scale), 0.)
        actual[0, 24] = 100.; self.assertEqual(K.physical_rows(actual, expected, scale), 0.)
        actual[0, 12] += 4*K.RTOL*(scale+abs(expected[0, 12]))
        with self.assertRaises(ValueError): K.physical_rows(actual, expected, scale)
        # A synthetic raw restart sentinel outside the momentum mask proves
        # that a second filter would change recovered diagnostics. It is not
        # presented as a native evolved solution.
        raw = u.copy(); raw[1, 2, 0, 0] = .01
        raw_mon = m.monitors(m.prim(raw)); filtered_mon = m.monitors(m.prim(m.filter_state(raw)))
        a = np.asarray([m.cons_row(1., .001, raw_mon, mo['M'])])
        b = np.asarray([m.cons_row(1., .001, filtered_mon, mo['M'])])
        with self.assertRaises(ValueError): K.physical_rows(a, b, scale)

    def test_40_native_failure_provenance_and_unique_counts(self):
        text = 'invalid state at t = 1.25D+00, step 17, stage 2\n'
        failure = self.K.parse_failure(text, 'exit 1', complete=False)
        self.assertEqual(failure['cause'], 'invalid_state'); self.assertEqual(failure['step'], 17)
        self.assertEqual(failure['stage'], 2)
        normal = 'SRMHD_COMP_ISOTH '+self.K.RANK_HEADER+'\n # of steps advanced 13312\n  step (solve) 1.0 2.0 50.0 %\n'
        self.assertTrue(self.K.timer_check(normal, N.NSTEPS)['available'])
        for bad in ('', normal+' # of steps advanced 13312\n', normal.replace('1.0 2.0', '3.0 2.0')):
            self.assertFalse(self.K.timer_check(bad, N.NSTEPS)['available'])

    def test_50_signed_windows_actual_times_and_partial_comparison(self):
        # Reuse the independently frozen analytic rate fixture and window equations.
        spec = importlib.util.spec_from_file_location('frozen_window_tests', HERE/'test_driven_common_dt.py')
        module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
        obj = module.AnalyticTests(); obj.np, obj.P, obj.K = self.np, self.P, self.K
        cons, budget, reg, cj = obj.fixture(); budget[:, 4] = -.5; budget[:, 21] = .25
        windows = N.C.window_report(cons, budget, reg, cj)
        self.assertEqual(len(windows), 10)
        for w in windows:
            self.assertAlmostEqual(w['signed']['mass']['hyper'], -.5*w['duration'])
            self.assertEqual(w['actual_end_TA'], w['actual_end_time']/cj['T_A'])
            self.assertNotEqual(w['actual_end_TA'], w['nominal_end_TA'])
        records = [dict(N.partial_record(name), pass_=True, windows=copy.deepcopy(windows)) for name in N.NAMES]
        for record, early, late in zip(records, (-.01, -.02), (-.03, -.01)):
            byname = {w['name']: w for w in record['windows']}
            byname['0_4TA']['signed']['mass_over_M0']['change'] = early
            byname['4_8TA']['signed']['mass_over_M0']['change'] = late
        result = N.comparison(records); self.assertTrue(result['available'])
        delta = result['N128_minus_N64']
        self.assertAlmostEqual(delta['early_mass_change_over_M0'], -.01)
        self.assertAlmostEqual(delta['late_mass_change_over_M0'], .02)
        self.assertAlmostEqual(delta['late_minus_early_mass_change_over_M0'], .03)
        self.assertEqual(result['grids'][N.NAMES[1]]['late']['actual_end_time'], records[1]['windows'][8]['actual_end_time'])
        self.assertFalse(N.comparison(records[::-1])['available'])
        records[1]['pass_'] = False
        self.assertFalse(N.comparison(records)['available'])


class InputTests(TempTests):
    def common(self):
        return [ARGS.base_manifest, ARGS.base_sha256, ARGS.extension_manifest, ARGS.extension_sha256]

    def copy_context(self):
        N.verify_inputs(*self.common(), context=ARGS.context, context_sha256=ARGS.context_sha256, fresh=True)
        ctx = N.pinned(ARGS.context, ARGS.context_sha256)
        base = N.pinned(ARGS.base_manifest, ARGS.base_sha256); ext = N.pinned(ARGS.extension_manifest, ARGS.extension_sha256)
        root = self.root/'native_test_copy'; root.mkdir()
        names = set(base)|set(ext)|set(ctx['copied_files'])|{N.CONTEXT, str(ARGS.base_manifest.relative_to(N.ROOT)), str(ARGS.extension_manifest.relative_to(N.ROOT))}
        for name in sorted(names):
            source = N.safe(N.ROOT, name); target = root/name; target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, target); target.chmod(source.stat().st_mode & 0o777)
        N.write_json(root/'audit/native_test_copy.json', dict(schema='srmhd-native-test-copy-v1',
            original_root=str(N.ROOT), copy_root=str(root), context_sha256=ARGS.context_sha256,
            extension_sha256=ARGS.extension_sha256))
        return root, ctx

    def flags(self, root, *, context_sha=None):
        return ['--base-manifest', str(root/ARGS.base_manifest.relative_to(N.ROOT)), '--base-sha256', ARGS.base_sha256,
                '--extension-manifest', str(root/ARGS.extension_manifest.relative_to(N.ROOT)), '--extension-sha256', ARGS.extension_sha256,
                '--context', str(root/N.CONTEXT), '--context-sha256', context_sha or ARGS.context_sha256]

    def verify(self, root, **kw):
        return subprocess.run([sys.executable, '-I', '-B', str(root/'tests/SRMHD_COMP_ISOTH/stages/driven_common_dt_native.py'), 'verify', '--fresh', *self.flags(root, **kw)],
                              cwd=root, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)

    def test_actual_copied_verifier_and_context_input_source_mutants(self):
        root, ctx = self.copy_context(); result = self.verify(root)
        self.assertEqual(result.returncode, 0, result.stdout.decode(errors='replace'))
        path = root/N.CONTEXT; original = path.read_bytes()
        for key in ('base_sha256', 'preflight_transfer_sha256', 'reference_sha256', 'compiled_build_sha256'):
            changed = json.loads(original); changed[key] = '0'*64; path.write_text(json.dumps(changed))
            with self.subTest(key=key): self.assertNotEqual(self.verify(root, context_sha=N.digest(path)).returncode, 0)
        path.write_bytes(original)
        for rel in (N.RUNS.relative_to(N.ROOT)/N.NAMES[0]/'calliope.in', Path('src/force_common.F90'), Path(N.PROOF)/'analytic.json'):
            p = root/rel; raw = p.read_bytes(); p.write_bytes(raw+b'\n# quarantine mutation\n')
            with self.subTest(path=str(rel)): self.assertNotEqual(self.verify(root).returncode, 0)
            p.write_bytes(raw)

    def test_actual_batch_sharedrunner_stub_failure_stops_next_native(self):
        root, ctx = self.copy_context(); stubs = root/'audit/stubs'; stubs.mkdir(); events = stubs/'events.jsonl'
        mpi = stubs/'mpirun'; mpi.write_text('#!'+sys.executable+'\nimport json,os\nfrom pathlib import Path\n'
            'with Path(os.environ["NATIVE_TEST_EVENT_LOG"]).open("a") as f:f.write(json.dumps(dict(kind="mpi",case=Path.cwd().name))+"\\n")\n')
        checker = stubs/'checker'; checker.write_text('#!'+sys.executable+'\nimport json,os,subprocess,sys\nfrom pathlib import Path\n'
            'args=sys.argv[1:];case=args[1];flags=args[2:]\n'
            'r=subprocess.run([sys.executable,"-I","-B","tests/SRMHD_COMP_ISOTH/stages/driven_common_dt_native.py","verify",*flags],stdout=subprocess.PIPE,stderr=subprocess.STDOUT)\n'
            'sys.stdout.buffer.write(r.stdout)\n'
            'with Path(os.environ["NATIVE_TEST_EVENT_LOG"]).open("a") as f:f.write(json.dumps(dict(kind="check",case=Path(case).name,verified=r.returncode==0))+"\\n")\n'
            'raise SystemExit(1)\n')
        tripwire = stubs/'qsub_called'; qsub = stubs/'qsub'; qsub.write_text('#!/bin/sh\n: > "$NATIVE_QSUB_TRIPWIRE"\nexit 99\n')
        for p in (mpi, checker, qsub): p.chmod(0o700)
        env = dict(os.environ)
        for key in ('DRYRUN', 'MPIRUN', 'DRYRUN_CHECKER', 'CONTEXT', 'CONTEXT_SHA256', 'CASES', 'CASEFILE', 'JOB_DEADLINE', 'RESUME_MANIFEST', 'EXE'):
            env.pop(key, None)
        env.update(BASE_MANIFEST=str(root/ARGS.base_manifest.relative_to(N.ROOT)), BASE_SHA256=ARGS.base_sha256,
            EXTENSION_MANIFEST=str(root/ARGS.extension_manifest.relative_to(N.ROOT)), EXTENSION_SHA256=ARGS.extension_sha256,
            PY=sys.executable, NATIVE_TEST_EVENT_LOG=str(events), NATIVE_QSUB_TRIPWIRE=str(tripwire), PATH=str(stubs)+os.pathsep+env.get('PATH', ''))
        argv = ['bash', 'tests/SRMHD_COMP_ISOTH/stages/job-driven-common-dt-native.sh', '--test-inside', '--context', str(root/N.CONTEXT),
                '--context-sha256', ARGS.context_sha256, '--mpirun', str(mpi), '--checker', str(checker), '--event-log', str(events)]
        result = subprocess.run(argv, cwd=root, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=180)
        self.assertEqual(result.returncode, 1, result.stdout.decode(errors='replace')); self.assertFalse(tripwire.exists())
        rows = [json.loads(line) for line in events.read_text().splitlines()]
        self.assertEqual([r['case'] for r in rows if r['kind'] == 'mpi'], [N.NAMES[0]])
        checks = [r for r in rows if r['kind'] == 'check']; self.assertEqual(len(checks), 1); self.assertTrue(checks[0]['verified'])
        summary = json.loads((root/N.RUNS.relative_to(N.ROOT)/N.SUMMARY).read_text())
        self.assertFalse(summary['pass_']); self.assertFalse(summary['comparison']['available'])
        self.assertEqual(summary['cases'][1]['native_status']['state'], 'not_run')
        self.assertFalse((root/N.RUNS.relative_to(N.ROOT)/N.NAMES[1]/'calliope.out.std').exists())


def main(argv=None):
    global ARGS
    ap = argparse.ArgumentParser(description=__doc__); group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument('--stdlib-only', action='store_true'); group.add_argument('--analytic-only', action='store_true'); group.add_argument('--inputs-only', action='store_true')
    ap.add_argument('--work-dir', type=Path, required=True); ap.add_argument('--report', type=Path, required=True)
    for flag in ('base-manifest', 'extension-manifest', 'context'): ap.add_argument('--'+flag, type=Path)
    for flag in ('base-sha256', 'extension-sha256', 'context-sha256'): ap.add_argument('--'+flag)
    ARGS = ap.parse_args(argv)
    if not ARGS.stdlib_only: N.C.guard()
    if ARGS.inputs_only:
        N.need(all(getattr(ARGS, name) is not None for name in ('base_manifest', 'base_sha256', 'extension_manifest', 'extension_sha256', 'context', 'context_sha256')), 'all actual input authorities required')
    N.need(not N.plain(ARGS.work_dir, file=False).exists(), 'fresh test work directory required')
    ARGS.work_dir.mkdir(parents=True)
    tracked = {p: N.digest(p) for p in (Path(__file__), HERE/'driven_common_dt_native.py', HERE/'driven_common_dt.py', HERE/'job-driven-common-dt-native.sh')}
    if ARGS.inputs_only:
        ctx = N.pinned(ARGS.context, ARGS.context_sha256)
        base = N.pinned(ARGS.base_manifest, ARGS.base_sha256); ext = N.pinned(ARGS.extension_manifest, ARGS.extension_sha256)
        tracked.update({N.safe(N.ROOT, rel): sha for rel, sha in {**base, **ext}.items()})
        tracked.update({N.safe(N.ROOT, rel): desc['sha256'] for rel, desc in ctx['copied_files'].items()})
        tracked.update({p: N.digest(p) for p in (ARGS.context, ARGS.base_manifest, ARGS.extension_manifest)})
    cls, phase, expected = (StdlibTests, 'stdlib', 8) if ARGS.stdlib_only else ((AnalyticTests, 'analytic', 6) if ARGS.analytic_only else (InputTests, 'inputs', 2))
    result = unittest.TextTestRunner(verbosity=2, failfast=True).run(unittest.defaultTestLoader.loadTestsFromTestCase(cls))
    unchanged = all(N.digest(p) == sha for p, sha in tracked.items())
    passed = result.wasSuccessful() and result.testsRun == expected and not result.skipped and unchanged
    N.write_json(ARGS.report, dict(schema='srmhd-driven-common-dt-native-tests-v1', phase=phase, pass_=passed,
        tests=result.testsRun, expected_tests=expected, unexecuted_tests=expected-result.testsRun, skips=len(result.skipped),
        failures=len(result.failures), errors=len(result.errors), source_unchanged=unchanged, sources_unchanged=unchanged,
        actual_copy_verifier=bool(ARGS.inputs_only and passed), sharedrunner_stub_failfast=bool(ARGS.inputs_only and passed),
        native_solver_runs=0, qsub_calls=0, scientific_verdict='not_assessed'))
    return 0 if passed else 1


if __name__ == '__main__':
    raise SystemExit(main())
