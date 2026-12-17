#!/usr/bin/env python3
"""Byte/metadata regressions only; no NumPy import, solver or scheduler execution."""
import argparse
import ast
import copy
import hashlib
import importlib.util
import io
import json
import math
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location('_driven_under_test', HERE/'density_split_driven.py')
E = importlib.util.module_from_spec(sp); sp.loader.exec_module(E)
EXPECTED_TESTS = 20


class MetadataTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(); self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name).resolve()

    def rejected(self, fun, *args, **kwargs):
        with self.assertRaises((ValueError, OSError)): fun(*args, **kwargs)

    def test_01_frozen_scope(self):
        s = E.read_spec()
        self.assertEqual(len(s['baseline_sources']), 336)
        self.assertEqual(len(set(s['runtime_source_paths'])), 340)
        self.assertEqual(set(s['runtime_source_paths'])-set(s['baseline_sources']),
            {'tests/SRMHD_COMP_ISOTH/stages/'+x for x in ('density_split_driven.py',
                'density_split_driven_spec.json', 'test_density_split_driven.py', 'job-density-split-driven.sh')})
        self.assertEqual(E.case_names(), ['fresh_log_n1', 'fresh_split_n1', 'mature_log_n1', 'mature_split_n1', 'mature_log_n128', 'mature_split_n128'])
        self.assertEqual(sum(E.expected_case(n)['nstep'] for n in E.case_names()), 260)
        self.assertNotIn('budget_identity_rtol', s['gates']); self.assertNotIn('budget_delta_eps', s['gates'])

    def test_02_case_controls(self):
        a, b = [E.expected_case(n) for n in E.case_names()[:2]]
        for k in ('forcing', 'dt', 'hyper', 'theta', 'reg', 'exe', 'exe_sha256'):
            self.assertEqual(a[k], b[k])
        self.assertEqual((a['budget_columns'], b['budget_columns']), (27, 29))
        self.assertEqual((a['density_diffusion_form'], b['density_diffusion_form']), ('log', 'split_D'))
        self.assertFalse(a['original_trajectory_continuation']); self.assertFalse(a['production_adoption'])
        self.rejected(E.expected_case, 'fresh_split_n2')

    def test_03_compute_guards(self):
        r = Path(E.read_spec()['remote_root'])
        ok = dict(environ={'JOB_ID': '123', 'NSLOTS': '4', 'NHOSTS': '1'}, system='Linux', isolated=1,
                  no_bytecode=True, root=r, cwd=r)
        E.compute_guard(**ok)
        for key, value in [('system', 'Darwin'), ('isolated', 0), ('no_bytecode', False), ('cwd', self.root), ('root', self.root)]:
            bad = dict(ok); bad[key] = value; self.rejected(E.compute_guard, **bad)
        for key, value in [('JOB_ID', ''), ('JOB_ID', '0'), ('NSLOTS', '8'), ('NHOSTS', '2')]:
            bad = copy.deepcopy(ok); bad['environ'][key] = value; self.rejected(E.compute_guard, **bad)

    def test_04_lazy_import_boundary(self):
        tree = ast.parse((HERE/'density_split_driven.py').read_text(), feature_version=(3, 9))
        imports = {n.names[0].name.split('.')[0] for n in tree.body if isinstance(n, ast.Import)}
        self.assertNotIn('numpy', imports)
        f = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == 'packages')
        self.assertEqual(ast.unparse(f.body[0]), 'compute_guard()')
        with patch.dict(E.os.environ, {}, clear=True), patch.object(E.importlib, 'import_module', side_effect=AssertionError('science imported')):
            self.rejected(E.packages)

    def test_05_safe_paths_alias(self):
        for n in ('../x', '/tmp/x', 'a//b', 'a/./b', 'a\\b', ''): self.rejected(E.relative, n)
        target = self.root/'actual'; target.write_text('x'); link = self.root/'alias'; link.symlink_to(target)
        self.rejected(E.descriptor, link)
        aliasdir = self.root/'dirlink'; aliasdir.symlink_to(self.root, target_is_directory=True)
        self.rejected(E.safe, aliasdir, 'actual')

    def test_06_strict_json_pin(self):
        p = self.root/'j'; p.write_text('{"a":1,"a":2}')
        self.rejected(E.strict_json, p)
        p.write_text('{"a":NaN}'); self.rejected(E.strict_json, p)
        p.write_text('{"a":1}'); pin = E.descriptor(p)['sha256']; self.assertEqual(E.pinned(p, pin), {'a': 1})
        p.write_text('{"a":2}'); self.rejected(E.pinned, p, pin)

    def test_07_exclusive_output(self):
        p = self.root/'j'; E.write_json(p, {'pass_': False})
        self.rejected(E.write_json, p, {'pass_': True}); self.assertFalse(E.strict_json(p)['pass_'])
        q = self.root/'copy'; E.copy_new(p, q); self.assertEqual(E.descriptor(p), E.descriptor(q))
        self.rejected(E.copy_new, p, q)
        bad = self.root/'bad'; self.rejected(E.write_json, bad, {'x': math.inf}); self.assertFalse(bad.exists())

    def test_08_origin_selected_bytes(self):
        p = self.root/'origin'; p.write_text('original')
        rows = [dict(path=str(p), **E.descriptor(p))]
        self.assertTrue(E.verify_origin_snapshot(rows)['pass_'])
        (self.root/'unselected').write_text('not traversed')
        self.assertEqual(E.verify_origin_snapshot(rows)['checked_files'], 1)
        p.write_text('changed'); self.assertFalse(E.verify_origin_snapshot(rows)['pass_'])
        p.unlink(); self.assertFalse(E.verify_origin_snapshot(rows)['pass_'])

    def test_09_descriptor_formats(self):
        d = {'size': 4, 'md5': 'm', 'sha256': 's'}
        self.assertEqual(E.normalized_descriptor(d), {'size_bytes': 4, 'md5': 'm', 'sha256': 's'})
        self.rejected(E.normalized_descriptor, dict(d, unrecognized=1))
        self.rejected(E.normalized_descriptor, {'size': 4})

    def test_10_canonical_output(self):
        self.rejected(E.locations, runs=self.root)
        self.rejected(E.locations, context=self.root/E.CONTEXT)
        self.rejected(E.locations, run=self.root/'fresh_log_n1')
        self.rejected(E.locations, runs=Path(E.read_spec()['authorities']['donor']['root']))

    def test_11_exact_ic_before_native(self):
        run = self.root/'run'; (run/'ic').mkdir(parents=True)
        for n in E.FIELDS+('time',): (run/'ic'/(n+'.dat')).write_bytes(b'x')
        E.ic_leaves(run)
        extra = run/'ic/extra.dat'; extra.write_bytes(b'x'); self.rejected(E.ic_leaves, run)
        extra.unlink(); field = run/'ic/lnD.dat'; field.unlink(); field.symlink_to(run/'ic/sx.dat')
        self.rejected(E.ic_leaves, run)
        # The common metadata verifier invokes this without calling scientific read_ic.
        node = next(n for n in ast.parse((HERE/'density_split_driven.py').read_text()).body if isinstance(n, ast.FunctionDef) and n.name == 'read_context')
        self.assertTrue(any(isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id == 'ic_leaves' for n in ast.walk(node)))

    def test_12_time_zero_derivation(self):
        p = self.root/'time.dat'; p.write_text('tt tsc\n0.0D0 0.0E0\n')
        self.assertEqual(E.read_time(p), [0., 0.])
        p.write_text('tt tsc\nNaN 0\n'); self.rejected(E.read_time, p)
        p.write_text('tt tsc\n0\n'); self.rejected(E.read_time, p)

    def test_13_executed_input_contract(self):
        # Pure renderer fixture; no existing module globals or science imports are patched.
        C = SimpleNamespace(render=lambda n: 'dt = 0.25\nmax_wall_time = 100\nform = log\n')
        p = self.root/'calliope_run.in'
        with patch.object(E, 'namelist', return_value={}):
            p.write_text('dt = 0.25\nmax_wall_time = 5.0D1\nform = log\n'); E.executed_input(self.root, {}, C)
            for text in ('dt = 0.5\nmax_wall_time = 50\nform = log\n',
                         'dt = 0.25\nmax_wall_time = -1\nform = log\n',
                         'dt = 0.25\nmax_wall_time = 50\nform = split_D\n'):
                p.write_text(text); self.rejected(E.executed_input, self.root, {}, C)

    def test_14_terminal_prefix_bytes(self):
        short, long = self.root/'mature_log_n1', self.root/'mature_log_n128'; short.mkdir(); long.mkdir()
        for leaf, count in {'conservation.dat': 2, 'budget.dat': 1, 'cfl.dat': 1, 'reg.dat': 1}.items():
            data = b'# header\n\n'+b'1 2 3\n'*count
            (short/leaf).write_bytes(data); (long/leaf).write_bytes(data+b'4 5 6\n')
        self.assertTrue(E.prefix_gate(long)['terminal_row_included'])
        (long/'conservation.dat').write_bytes(b'1 2 3\n1 2 4\n4 5 6\n')
        self.rejected(E.prefix_gate, long)

    def test_15_failure_diagnostics(self):
        p = self.root/'density_diffusion_fail_p000000.dat'; p.write_text('# diagnostics\n1 NaN\n')
        d = E.failure_evidence(self.root, 'nonfinite density diffusion at 1 points (step 17, stage 2); see density_diffusion_fail_p*.dat')
        self.assertEqual(d['stdout_step_stage'], [{'step': 17, 'stage': 2}])
        self.assertEqual(d['files'][p.name], E.descriptor(p)); self.assertIn('not an RK stage time', d['stored_time_scope'])

    def test_16_finite_detail_commit(self):
        result = dict(pass_=False, notes=[])
        try:
            detail = E.json_finite_record({'signed_budget': {'rate': math.inf}})
            result.update(detail, pass_=True)
        except ValueError: result['notes'].append('nonfinite detail')
        p = self.root/'postcheck.json'; E.write_json(p, result)
        self.assertFalse(E.strict_json(p)['pass_']); self.assertNotIn('signed_budget', result)

    def test_17_method_pairs_report_only(self):
        rows = [dict(case=f+'_'+m+'_n1', pass_=True, signed_budget={'mass_drift_over_M0': v})
                for f in ('fresh', 'mature') for m, v in (('log', 0.), ('split', -1.))]
        d = E.method_comparison(rows)
        self.assertEqual(len(d['pairs']), 2); self.assertIsNone(d['pairs'][0]['abs_split_over_abs_log'])
        self.assertEqual(d['pairs'][0]['delta_split_minus_log'], -1.)
        self.assertFalse(d['improvement_gate']); self.assertFalse(d['production_adoption'])

    def test_18_attempt_process_binding(self):
        run = self.root/'fresh_log_n1'; run.mkdir(); cj = E.expected_case(run.name)
        (run/'calliope.in').write_text('pinned')
        a = dict(ordinal=1, native_runs=1, resolved_origin_exe=cj['exe'], exe_sha256=cj['exe_sha256'], nstep=1,
                 input_sha256=E.descriptor(run/'calliope.in')['sha256'], retry=False, independent_zero_origin=True)
        E.write_json(run/'attempt.json', a); E.write_json(run/'process_exit.json', dict(status=0, timed_out=False, elapsed_s=1.))
        E.process_metadata(run, cj, 'exit 0')
        self.rejected(E.process_metadata, run, cj, 'exit 1')
        (run/'attempt.json').write_text(json.dumps(dict(a, retry=True))); self.rejected(E.process_metadata, run, cj, 'exit 0')

    def test_19_failfast_partial_analysis(self):
        seen = []
        def check(run, *args):
            seen.append(run.name); return dict(case=run.name, pass_=False, notes=['intentional physical failure'])
        with patch.object(E, 'compute_guard'), patch.object(E, 'locations'), patch.object(E, 'read_context', return_value=({}, None)), patch.object(E, 'check', side_effect=check):
            result = E.analyze(self.root, self.root/E.CONTEXT, 'a'*64)
        self.assertEqual(seen, ['fresh_log_n1']); self.assertFalse(result['pass_']); self.assertEqual(len(result['cases']), 1)
        self.assertEqual(result['native_runs_observed'], 0); E.write_json(self.root/E.SUMMARY, result)

    def test_20_check_preserves_native_failure(self):
        run = self.root/'fresh_split_n1'; run.mkdir()
        for leaf, text in {'case.json': '{"nstep":1,"dt":0.25}', 'calliope.out.std': 'nonfinite density diffusion at 1 points (step 1, stage 2)', 'exit_status': 'exit 1'}.items():
            (run/leaf).write_text(text)
        K = SimpleNamespace(ST=SimpleNamespace(RE_STEPS=__import__('re').compile(r'never-match')), parse_failure=lambda *a, **k: dict(cause='nonfinite_or_s_abort', value=math.nan))
        with patch.object(E, 'compute_guard'), patch.object(E, 'locations'), patch.object(E, 'read_context', return_value=({}, SimpleNamespace(np=None, K=K, C=None))), patch.object(E, 'executed_input'):
            result = E.check(run, self.root/E.CONTEXT, 'a'*64)
        self.assertFalse(result['pass_']); self.assertEqual(result['native_status']['failure']['cause'], 'nonfinite_or_s_abort')
        self.assertEqual(result['native_status']['failure']['value'], 'NaN')
        E.write_json(run/E.POSTCHECK, result); self.assertTrue((run/E.POSTCHECK).is_file())


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--stdlib-only', action='store_true', required=True)
    p.add_argument('--report', type=Path, required=True); a = p.parse_args(argv)
    sources = [HERE/n for n in ('density_split_driven.py', 'density_split_driven_spec.json', 'test_density_split_driven.py')]
    before = {str(x): hashlib.sha256(x.read_bytes()).hexdigest() for x in sources}
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(MetadataTests)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    unchanged = before == {str(x): hashlib.sha256(x.read_bytes()).hexdigest() for x in sources}
    good = result.wasSuccessful() and result.testsRun == EXPECTED_TESTS and not result.skipped and unchanged
    report = dict(schema='srmhd-density-split-driven-stdlib-v1', pass_=good, tests=result.testsRun,
        expected_tests=EXPECTED_TESTS, skips=len(result.skipped), errors=len(result.errors), failures=len(result.failures),
        source_unchanged=unchanged, sources_unchanged=unchanged, source_sha256=before,
        scientific_tests_executed=0, native_solver_runs=0, qsub_calls=0)
    E.write_json(a.report, report)
    return 0 if good else 1


if __name__ == '__main__': raise SystemExit(main())
