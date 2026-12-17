#!/usr/bin/env python3
"""Fresh-long tests: --stdlib-only imports no scientific modules.

Scientific/integration tests require the four explicit original context paths
on TSUBAME. Missing original evidence fails, never silently skips. No native
solver, reference evolution, OU step, submission or shared-global edit occurs.
"""
import argparse
import ast
import copy
import hashlib
import importlib
import json
import math
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path, PurePosixPath
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
CASE, NSTEPS = 'cold_N64_chi0p01_8TA', 6656
CONTEXTS = None


def configure_contexts(prior_runs, prior_manifest, prior_summary, component_evidence):
    global CONTEXTS
    values = (prior_runs, prior_manifest, prior_summary, component_evidence)
    if not all(values):
        raise ValueError('all four original context paths are required')
    CONTEXTS = dict(zip(('prior_runs', 'prior_manifest', 'prior_summary', 'component_evidence'), map(Path, values)))


class StdlibSafetyTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(dir=str(Path(tempfile.gettempdir()).resolve()))
        self.addCleanup(self.tmp.cleanup); self.root = Path(self.tmp.name)
        tree = ast.parse((HERE/'gen_driven_perf.py').read_text())
        ns = dict(Path=Path, PurePosixPath=PurePosixPath, os=os)
        functions = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in ('_no_alias', 'safe')]
        exec(compile(ast.Module(body=functions, type_ignores=[]), '<actual-safe-paths>', 'exec'), ns)
        weak = ast.parse((HERE/'driven_weak.py').read_text())
        old = dict(ROOT=self.root, Path=Path, json=json, P=SimpleNamespace(_no_alias=ns['_no_alias'], safe=ns['safe']))
        functions = [n for n in weak.body if isinstance(n, ast.FunctionDef) and n.name in ('_new_tree', 'write_json')]
        exec(compile(ast.Module(body=functions, type_ignores=[]), '<immutable-weak-guards>', 'exec'), old)
        tree = ast.parse((HERE/'driven_long.py').read_text())
        literal = next(ast.literal_eval(n.value) for n in tree.body if isinstance(n, ast.Assign)
                       and any(isinstance(t, ast.Name) and t.id == '_PROTOCOL_JSON' for t in n.targets))
        self.ns = dict(json=json, hashlib=hashlib, _PROTOCOL_JSON=literal, PROTOCOL=json.loads(literal),
                       A=SimpleNamespace(write_json=old['write_json']), ROOT=self.root, P=old['P'])
        wanted = {'protocol_definition', 'protocol_hash', 'case_names', '_new_tree', 'write_json'}
        functions = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in wanted]
        self.assertEqual({n.name for n in functions}, wanted)
        exec(compile(ast.Module(body=functions, type_ignores=[]), '<actual-long-guards>', 'exec'), self.ns)

    def test_protocol_time_windows_fresh_copy_and_mutation_guard(self):
        p = self.ns['protocol_definition']()
        self.assertEqual(p['case_order'], [CASE]); self.assertEqual(p['nstep'], NSTEPS)
        self.assertEqual(p['all_stage_calls'], 19968); self.assertEqual(len(p['windows']), 10)
        self.assertEqual(p['windows'][-1], dict(name='0_8TA', start_step=0, end_step=6656))
        self.assertFalse(p['native_job']['approved']); self.assertFalse(p['native_job']['resume'])
        self.assertEqual(p['scientific_verdict'], 'not_assessed')
        p['windows'].clear(); self.assertEqual(len(self.ns['protocol_definition']()['windows']), 10)
        self.ns['PROTOCOL']['chi'] = .03
        with self.assertRaises(ValueError): self.ns['protocol_definition']()

    def test_protocol_canonical_hash_and_no_shared_global_rebinding(self):
        p = self.ns['protocol_definition']()
        self.assertEqual(self.ns['protocol_hash'](), hashlib.sha256(json.dumps(p, sort_keys=True, separators=(',', ':')).encode()).hexdigest())
        tree = ast.parse((HERE/'driven_long.py').read_text())
        for n in ast.walk(tree):
            self.assertFalse(isinstance(n, (ast.Global, ast.Nonlocal)))
            if isinstance(n, ast.Attribute) and isinstance(n.ctx, (ast.Store, ast.Del)):
                self.assertFalse(isinstance(n.value, ast.Name) and n.value.id in ('P', 'K', 'G', 'A'))
            if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and isinstance(n.func.value, ast.Name):
                self.assertFalse(n.func.value.id == 'A' and n.func.attr in ('check_run', 'analyze', 'verify_inputs'))

    def test_exclusive_report_finite_and_alias_guards(self):
        write = self.ns['write_json']; path = self.root/'report.json'
        write(path, dict(pass_=False))
        with self.assertRaises(ValueError): write(path, dict(pass_=True))
        with self.assertRaises(ValueError): write(self.root/'bad.json', dict(x=float('nan')))
        self.assertFalse((self.root/'bad.json').exists())
        alias = self.root/'alias'; alias.symlink_to(self.root, target_is_directory=True)
        with self.assertRaises(ValueError): write(alias/'new.json', {})
        self.assertFalse((self.root/'new.json').exists())

    def test_new_trees_protect_previous_runs_source_and_outside(self):
        new = self.ns['_new_tree']
        for name in ('src', 'tasks', 'check_old', 'tests/SRMHD_COMP_ISOTH/runs/old'):
            p = self.root/name; p.mkdir(parents=True, exist_ok=True); (p/'sentinel').write_text('old')
            with self.assertRaises(ValueError): new(p/'replacement')
            self.assertEqual((p/'sentinel').read_text(), 'old')
        with self.assertRaises(ValueError): new(self.root.parent/(self.root.name+'_outside'))
        candidate = self.root/'tests/SRMHD_COMP_ISOTH/runs/new'
        self.assertEqual(new(candidate), candidate); self.assertFalse(candidate.exists())


class AnalyticPhysicsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(HERE)); cls.L = importlib.import_module('driven_long')
        cls.np = importlib.import_module('numpy')

    def fixture(self):
        np = self.np; cj = copy.deepcopy(self.L.expected_case())
        cj.update(dt=.125, T_A=104., volume=1., B0=2., theta=1., h=5.)
        i = np.arange(NSTEPS+1); alt = i % 2; cons = np.zeros((NSTEPS+1, 27))
        cons[:, 0], cons[:, 1] = .125*i, .125
        cons[:, 2], cons[:, 7] = 10.+.0625*i, 100.+1.25*i
        cons[:, 3] = (cons[:, 2]-10.)/10.
        cons[:, 12], cons[:, 13] = 2.+6.*alt, 1.+2.*alt
        cons[:, 14] = 5.*(2.+6.*alt)*cons[:, 13]
        cons[:, 15], cons[:, 16] = .01+.08*alt, .04+.12*alt
        cons[:, 17:21], cons[:, 21], cons[:, 22] = 1., 1.1+.5*alt, .3+.3*alt
        cj['initial'] = dict(M0=10., E0=100., initial_cons=list(cons[0])); cj['initial_cons'] = list(cons[0])
        budget = np.zeros((NSTEPS, 27)); budget[:, 0], budget[:, 1] = .125*np.arange(NSTEPS), .125
        budget[:, 2:6], budget[:, 6:12] = (.5, 1., -.25, -.25), (10., 4.75, 2., 2.75, -1., 6.25)
        budget[:, 18], budget[:, 19] = cons[:-1, 7], cons[1:, 7]
        budget[:, 20:24], budget[:, 24:27] = (-.5, .1, 7., 3.), (1., -2., 3.)
        reg = np.zeros((NSTEPS, 6)); reg[:, 0], reg[:, 1], reg[:, 2] = .125*np.arange(NSTEPS), .125, 1.
        return cons, budget, reg, cj

    def test_long_old_four_windows_match_unchanged_helper(self):
        cons, budget, reg, cj = self.fixture()
        result = self.L.window_report(cons, budget, reg, cj)
        old = self.L.G.window_report(cons[:3329], budget[:3328], reg[:3328], cj)
        self.assertEqual(result[:4], old)
        self.assertEqual([r['name'] for r in result], [w['name'] for w in self.L.protocol_definition()['windows']])

    def test_RMS_and_sigma_average_not_wrong_alternatives(self):
        for row in self.L.window_report(*self.fixture()):
            self.assertAlmostEqual(row['state']['Aeff'], math.sqrt(2.5), places=13)
            self.assertNotAlmostEqual(row['state']['Aeff'], 1.5, places=5)
            self.assertAlmostEqual(row['state']['veff'], math.sqrt(.05), places=13)
            self.assertAlmostEqual(row['state']['Ms'], .5, places=13)
            self.assertAlmostEqual(row['state']['sigma_b_mean'], 5., places=13)
            self.assertNotAlmostEqual(row['state']['sigma_b_mean'], 6.5, places=5)

    def test_eight_TA_fixed_initial_normalizers_no_midpoint_rebase(self):
        cons, budget, reg, cj = self.fixture()
        rows = self.L.window_report(cons, budget, reg, cj)
        late = next(r for r in rows if r['name'] == '4_8TA')
        self.assertEqual(late['signed']['mass']['drift_start'], 208.)
        self.assertEqual(late['signed']['mass_over_M0']['drift_start'], 20.8)
        self.assertEqual(late['signed']['mass_over_M0']['change'], 20.8)
        self.assertEqual(late['signed']['energy_over_EdB0']['heat'], 416.)
        self.assertEqual(cj['initial']['initial_cons'][12], 2.)
        self.assertNotEqual(cj['initial']['M0'], cons[3328, 2])

    def test_half_open_rates_closed_state_endpoints_across4TA(self):
        cons, budget, reg, cj = self.fixture(); budget[:, 8] = 0.
        budget[3327, 8], budget[3328, 8], budget[4160, 8], budget[6655, 8] = 8., 16., 32., 64.
        cons[3328, 17], cons[6656, 17] = .01, .005
        rows = {r['name']:r for r in self.L.window_report(cons, budget, reg, cj)}
        self.assertEqual(rows['3_4TA']['signed']['energy']['heat'], 1.)
        self.assertEqual(rows['4_5TA']['signed']['energy']['heat'], 2.)
        self.assertEqual(rows['5_6TA']['signed']['energy']['heat'], 4.)
        self.assertEqual(rows['7_8TA']['signed']['energy']['heat'], 8.)
        self.assertEqual(rows['4_5TA']['state']['rho_min'], .01)
        self.assertEqual(rows['7_8TA']['state']['rho_min'], .005)

    def test_signed_force_reg_split_excludes_stored_energy_columns(self):
        r = self.L.window_report(*self.fixture())[-1]
        self.assertEqual(r['signed']['rate_columns_one_based'], list(range(3, 19))+list(range(21, 28)))
        self.assertAlmostEqual(r['signed']['energy']['heat'], 1664.)
        self.assertAlmostEqual(r['signed']['energy']['force_direct'], 5824.)
        self.assertAlmostEqual(r['signed']['energy']['force_work'], 2496.)
        self.assertAlmostEqual(r['signed']['energy']['RJD'], -416.)
        self.assertAlmostEqual(r['signed']['energy']['pure_alias'], 208.)
        self.assertAlmostEqual(r['signed']['mass']['N_without_RJD'], 748.8)
        self.assertEqual(len(r['signed']['rate_integrals']), 23)

    def test_five_adjacent_changes_preserve_chronological_1TA_scope(self):
        c, b, r, cj = self.fixture()
        c[4160:4993, 15] *= 4
        windows = self.L.window_report(c, b, r, cj)
        changes = self.L.window_changes(windows)
        self.assertEqual(len(changes), 5)
        self.assertEqual((changes[0]['previous'], changes[0]['current']), ('2_3TA', '3_4TA'))
        self.assertEqual((changes[-1]['previous'], changes[-1]['current']), ('6_7TA', '7_8TA'))
        self.assertGreater(changes[2]['state_difference_current_minus_previous']['veff'], 0.)
        self.assertTrue(all(row['classification'] == 'reported_only' for row in changes))

    def test_bad_shape_nonfinite_domain_and_endpoint_definition(self):
        np = self.np; c, b, r, cj = self.fixture()
        for args in ((c[:-1], b, r, cj), (c, b[:-1], r, cj)):
            with self.assertRaises(ValueError): self.L.window_report(*args)
        c[6000, 15] = -1e-8
        with self.assertRaises(ValueError): self.L.window_report(c, b, r, cj)
        c, b, r, cj = self.fixture(); b[6000, 23] = np.inf
        with self.assertRaises(ValueError): self.L.window_report(c, b, r, cj)
        result = self.L.endpoint_distributions(np.asarray([.01, .01, .1, 1.]), np.asarray([1., 1.5, 1.5, 2.]))
        self.assertEqual(result['rho']['volume_fractions_below'], {'0.01':0., '0.1':.5})
        self.assertEqual(result['W']['volume_fractions_above'], {'1.5':.25, '2.0':0.})

    def test_sequential_native_double_clock_8TA_fits_unchanged_allowance(self):
        np = self.np; dt = self.L.expected_case()['dt']
        times = np.empty(NSTEPS+1, dtype=np.float64); times[0] = 0.
        t = 0.
        for i in range(1, NSTEPS+1):
            t += dt; times[i] = t
        target = np.arange(NSTEPS+1)*dt
        self.assertLessEqual(float(np.max(np.abs(times-target))), self.L.K.CLOCK*dt)
        original = np.empty(3329, dtype=np.float64); original[0] = 0.
        t = 0.
        for i in range(1, 3329):
            t += dt; original[i] = t
        np.testing.assert_array_equal(times[:3329], original)
        self.assertLessEqual(float(np.max(np.abs(original-np.arange(3329)*dt))), self.L.K.CLOCK*dt)


class RealContextTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if CONTEXTS is None:
            raise RuntimeError('scientific integration tests require all four explicit real prior contexts')
        sys.path.insert(0, str(HERE)); cls.L = importlib.import_module('driven_long')
        cls.np = importlib.import_module('numpy')

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='long_tests_', dir=str(self.L.ROOT))
        self.addCleanup(self.tmp.cleanup); self.top = Path(self.tmp.name)
        originals = list(CONTEXTS['prior_runs'].rglob('*'))+list(CONTEXTS['prior_manifest'].parent.rglob('*'))
        originals += [CONTEXTS['prior_summary'], CONTEXTS['component_evidence']]
        self.original_hashes = {p:hashlib.sha256(p.read_bytes()).hexdigest() for p in originals if p.is_file()}
        self.original_sources = self.L.source_hashes()
        self.addCleanup(self.check_originals_unchanged)
        self.runs, self.ref = self.top/'runs', self.top/'reference'
        self.report, self.paths, self.manifest, self.pin = self.L.generate(self.runs, self.ref, **CONTEXTS)
        self.run = self.paths[0]

    def check_originals_unchanged(self):
        self.assertEqual({p:hashlib.sha256(p.read_bytes()).hexdigest() for p in self.original_hashes}, self.original_hashes)
        self.assertEqual(self.L.source_hashes(), self.original_sources)

    def fake_outputs(self):
        """Exact measured prefix plus a frozen-state tail, intentionally not an RK solution."""
        L, np = self.L, self.np
        cj = json.loads((self.run/'case.json').read_text())
        oldrun = CONTEXTS['prior_runs']/L.A.case_names()[0]
        oldcj = json.loads((oldrun/'case.json').read_text())
        _, u = L.K.read_state(oldrun, oldcj)
        g = L.P.G.Grid(64, 64, 64)
        L.P.G.write_restart(str(self.run/'restart'), g, u[0], tuple(u[1:4]), tuple(u[4:]), tt=cj['t_end'], tsc=cj['t_end'])
        shapes = {'conservation.dat':(6657,27), 'budget.dat':(6656,27), 'cfl.dat':(6656,7), 'reg.dat':(6656,6)}
        old_summary = json.loads(CONTEXTS['prior_summary'].read_text())['cases'][0]
        for name, shape in shapes.items():
            old = np.loadtxt(oldrun/name)
            new = np.tile(old[-1], (shape[0]-len(old), 1))
            new[:, 0], new[:, 1] = np.arange(len(old), shape[0])*cj['dt'], cj['dt']
            if name == 'budget.dat':
                new[:, 2:18] = 0.; new[:, 20:27] = 0.
                new[:, 18:20] = np.loadtxt(oldrun/'conservation.dat')[-1, 7]
            with (self.run/name).open('wb') as f:
                f.write(b'# synthetic extension after exact native prefix\n')
                f.writelines(L.K.numerical_lines(oldrun/name))
                for row in new:
                    f.write((' '.join('%.17e'%v for v in row)+'\n').encode())
        stats = old_summary['stats']
        text = (' # of steps advanced 6656\n forcing: nk_stir = 25 modes per field, stir_seed = 314159\n'
                ' SRMHD_COMP_ISOTH reg_stage_stats: reg_on=T calls=19968 active_calls=%d invalid_calls=0 max_nu_ratio=%.17e\n'
                ' SRMHD_COMP_ISOTH timers [s] (min, max over ranks; %% of max step)\n step (solve) 1.0 2.0 100.0%%\n') % (stats['active_calls'], stats['max_nu_ratio'])
        (self.run/'calliope.out.std').write_text(text); (self.run/'exit_status').write_text('exit 0\n')
        shutil.copyfile(self.run/'calliope.in', self.run/'calliope_run.in')

    def test_real_context_initial_copy_manifest19_and_fresh_gate(self):
        L = self.L
        prior = L.verify_prior_inputs(CONTEXTS['prior_runs'], CONTEXTS['prior_manifest'])
        self.assertEqual(prior['case_order'], L.A.case_names())
        self.assertNotEqual(CONTEXTS['prior_runs'].resolve(), (L.ROOT/'tests/SRMHD_COMP_ISOTH/runs/driven_weak_20261209').resolve())
        d = L.verify_inputs(self.runs, self.manifest, self.pin, fresh=True)
        self.assertEqual(len([p for p in self.ref.rglob('*') if p.is_file()]), 19)
        self.assertEqual(len(d['input_snapshot']), 14)
        cj = json.loads((self.run/'case.json').read_text())
        old = json.loads((self.ref/'weak_case.json').read_text())
        self.assertEqual(cj['initial'], old['initial']); self.assertEqual(cj['ic_md5'], old['ic_md5'])
        self.assertEqual((cj['nstep'], cj['dt']), (6656, old['dt']))
        self.assertAlmostEqual(cj['t_end']/cj['T_A'], 8., places=14)
        a, b = L.namelist(old), L.namelist(cj); a['time_parameters']['nstep'] = 6656
        self.assertEqual(a, b)
        self.assertFalse((self.run/'restart').exists())

    def test_synthetic_full_run_own_checker_no_old_decision_rerun(self):
        self.fake_outputs()
        result = self.L.check_run(self.run, self.manifest, self.pin)
        self.assertTrue(result['pass_'], result['notes'])
        self.assertEqual(result['stats']['calls'], 19968)
        self.assertEqual(len(result['windows']), 10)
        self.assertEqual(result['prefix_pair']['rows']['conservation.dat'], 3329)
        report = self.L.analyze(self.runs, self.manifest, self.pin)
        self.assertTrue(report['pass_']); self.assertEqual(report['scientific_verdict'], 'not_assessed')

    def test_exact_all_columns_old_final_row_and_rate_boundary(self):
        self.fake_outputs(); L = self.L
        for name, row in (('conservation.dat', 3328), ('budget.dat', 3327), ('cfl.dat', 0), ('reg.dat', 100)):
            path = self.run/name; original = path.read_bytes()
            lines = path.read_bytes().splitlines(keepends=True)
            numeric = [i for i, line in enumerate(lines) if not line.startswith(b'#')]
            lines[numeric[row]] = b' '+lines[numeric[row]]
            path.write_bytes(b''.join(lines))
            with self.assertRaises(ValueError): L.prefix_pair(self.run, self.manifest, self.pin)
            self.assertFalse(L.check_run(self.run, self.manifest, self.pin)['pass_'])
            self.assertFalse(L.analyze(self.runs, self.manifest, self.pin)['pass_'])
            path.write_bytes(original)
        path = self.run/'budget.dat'; lines = path.read_bytes().splitlines(keepends=True)
        numeric = [i for i, line in enumerate(lines) if not line.startswith(b'#')]
        lines[numeric[3328]] = b' '+lines[numeric[3328]]
        path.write_bytes(b''.join(lines))
        self.assertTrue(L.prefix_pair(self.run, self.manifest, self.pin)['pass_'])

    def test_reference_pin_context_component_and_IC_mutation_rejected(self):
        L = self.L
        for path in (self.ref/'weak_summary.json', self.ref/'component_evidence.json',
                     self.ref/'prior_budget.dat', self.run/'ic/lnD.dat'):
            original = path.read_bytes(); raw = bytearray(original); raw[-1] ^= 1; path.write_bytes(raw)
            with self.assertRaises(L.ERRORS): L.verify_inputs(self.runs, self.manifest, self.pin)
            path.write_bytes(original)
        with self.assertRaises(ValueError): L.read_manifest(self.manifest, '0'*64)
        (self.ref/'extra.json').write_text('{}')
        with self.assertRaises(ValueError): L.read_manifest(self.manifest, self.pin)

    def test_repinning_input_cannot_change_canonical_dt_or_rebase_mass(self):
        L = self.L; data = json.loads(self.manifest.read_text()); path = self.run/'case.json'
        original = path.read_bytes()
        for field in ('dt', 'M0'):
            cj = json.loads(original)
            if field == 'dt': cj['dt'] *= 1.000000001
            else: cj['initial']['M0'] *= 1.01
            path.write_text(json.dumps(cj)+'\n')
            data['input_snapshot'][self.run.name+'/case.json'] = L.P.md5(path)
            self.manifest.write_text(json.dumps(data)+'\n'); pin = L.P.sha256(self.manifest)
            with self.assertRaises(ValueError): L.verify_inputs(self.runs, self.manifest, pin)
            path.write_bytes(original)

    def test_missing_incomplete_stats_clock_and_exclusive_report(self):
        L = self.L; self.fake_outputs()
        path = self.run/'calliope.out.std'; original = path.read_text()
        path.write_text(original.replace('calls=19968', 'calls=9984'))
        self.assertFalse(L.check_run(self.run, self.manifest, self.pin)['pass_'])
        path.write_text(original); (self.run/'exit_status').write_text('incomplete\n')
        self.assertFalse(L.check_run(self.run, self.manifest, self.pin)['pass_'])
        (self.run/'exit_status').write_text('exit 0\n')
        p = self.run/'reg.dat'; a = self.np.loadtxt(p); a[-1, 1] *= 2
        self.np.savetxt(p, a, fmt='%.17e')
        self.assertFalse(L.check_run(self.run, self.manifest, self.pin)['pass_'])
        out = self.runs/L.SUMMARY; L.write_json(out, dict(pass_=False))
        with self.assertRaises(ValueError): L.write_json(out, dict(pass_=True))
        self.assertFalse(json.loads(out.read_text())['pass_'])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('--stdlib-only', action='store_true')
    ap.add_argument('--report', type=Path)
    for key in ('prior-runs', 'prior-manifest', 'prior-summary', 'component-evidence'):
        ap.add_argument('--'+key, type=Path)
    args = ap.parse_args(argv)
    if args.report is not None and (args.report.exists() or args.report.is_symlink() or not args.report.parent.is_dir()):
        raise ValueError('test report must be new')
    if not args.stdlib_only:
        configure_contexts(args.prior_runs, args.prior_manifest, args.prior_summary, args.component_evidence)
    classes = (StdlibSafetyTests,) if args.stdlib_only else (StdlibSafetyTests, AnalyticPhysicsTests, RealContextTests)
    suite = unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromTestCase(cls) for cls in classes)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    expected = 4 if args.stdlib_only else 18
    record = dict(schema='srmhd-driven-long-tests-v1', pass_=result.wasSuccessful() and not result.skipped and result.testsRun == expected,
                  tests=result.testsRun, expected_tests=expected, skips=len(result.skipped), failures=len(result.failures), errors=len(result.errors),
                  stdlib_only=args.stdlib_only, native_jobs=0, scientific_execution_local=False)
    if args.report is not None:
        with args.report.open('x') as f:
            f.write(json.dumps(record, indent=2, allow_nan=False)+'\n')
    return 0 if record['pass_'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
