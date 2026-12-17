#!/usr/bin/env python3
"""Dedicated amplitude-workflow tests; scientific suite runs on TSUBAME only.

NumPy and the workflow are imported only by scientific test classes. Expected
window values below come from two-point populations and constant-rate balances,
not from a second copy of the production reductions. No solver is launched.
"""
import ast
import copy
import hashlib
import importlib
import json
import math
import os
import sys
import tempfile
import unittest
from pathlib import Path, PurePosixPath
from types import SimpleNamespace
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
NAMES = ['cold_chi0p01', 'hot_chi0p01', 'cold_chi0p03', 'hot_chi0p03']


class StdlibSafetyTests(unittest.TestCase):
    """Compile actual pure functions without importing scientific modules."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(dir=str(Path(tempfile.gettempdir()).resolve()))
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        qtree = ast.parse((HERE/'gen_driven_perf.py').read_text())
        qns = dict(Path=Path, PurePosixPath=PurePosixPath, os=os)
        funcs = [n for n in qtree.body if isinstance(n, ast.FunctionDef) and n.name in ('_no_alias', 'safe')]
        exec(compile(ast.Module(body=funcs, type_ignores=[]), '<actual-input-guards>', 'exec'), qns)
        tree = ast.parse((HERE/'driven_amplitude.py').read_text())
        literal = next(ast.literal_eval(n.value) for n in tree.body if isinstance(n, ast.Assign)
                       and any(isinstance(t, ast.Name) and t.id == '_PROTOCOL_JSON' for t in n.targets))
        self.ns = dict(Path=Path, json=json, hashlib=hashlib, ROOT=self.root,
                       Q=SimpleNamespace(_no_alias=qns['_no_alias'], safe=qns['safe']),
                       _PROTOCOL_JSON=literal, PROTOCOL=json.loads(literal))
        names = {'protocol_definition', 'protocol_hash', 'case_names', 'safe', '_new_tree', 'write_json'}
        funcs = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in names]
        self.assertEqual({n.name for n in funcs}, names)
        exec(compile(ast.Module(body=funcs, type_ignores=[]), '<actual-amplitude-pure>', 'exec'), self.ns)

    def test_protocol_hash_fresh_copy_and_mutation_guard(self):
        definition = self.ns['protocol_definition']
        p = definition()
        self.assertEqual(p['case_order'], NAMES)
        self.assertEqual(p['scientific_verdict'], 'not_assessed')
        self.assertFalse(p['independent_realizations'])
        digest = hashlib.sha256(json.dumps(p, sort_keys=True, separators=(',', ':')).encode()).hexdigest()
        self.assertEqual(self.ns['protocol_hash'](), digest)
        p['case_order'].clear()
        self.assertEqual(self.ns['case_names'](), NAMES)
        self.ns['PROTOCOL']['independent_realizations'] = True
        with self.assertRaises(ValueError):
            definition()

    def test_exclusive_report_preserves_failure_and_rejects_nonfinite(self):
        write = self.ns['write_json']
        p = self.root/'summary.json'
        write(p, dict(pass_=False))
        with self.assertRaises(ValueError):
            write(p, dict(pass_=True))
        self.assertFalse(json.loads(p.read_text())['pass_'])
        bad = self.root/'nan.json'
        with self.assertRaises(ValueError):
            write(bad, dict(value=float('nan')))
        self.assertFalse(bad.exists())
        with self.assertRaises(ValueError):
            write(self.root/'missing'/'summary.json', {})

    def test_artifact_traversal_and_symbolic_parent_rejected(self):
        p = self.root/'data'
        p.mkdir()
        (p/'input').write_text('original')
        self.assertEqual(self.ns['safe'](p, 'input').read_text(), 'original')
        with self.assertRaises(ValueError):
            self.ns['safe'](p, '../outside')
        alias = self.root/'alias'
        alias.symlink_to(p, target_is_directory=True)
        with self.assertRaises(ValueError):
            self.ns['safe'](alias, 'input')
        with self.assertRaises(ValueError):
            self.ns['write_json'](alias/'new', {})
        self.assertFalse((p/'new').exists())

    def test_existing_source_audit_and_old_runs_are_protected(self):
        new = self.ns['_new_tree']
        for rel in ('src', 'tasks', 'check_old', 'tests/SRMHD_COMP_ISOTH/runs/old'):
            p = self.root/rel
            p.mkdir(parents=True, exist_ok=True)
            (p/'sentinel').write_text('original')
            with self.assertRaises(ValueError):
                new(p/'replacement')
            self.assertEqual((p/'sentinel').read_text(), 'original')
        with self.assertRaises(ValueError):
            new(self.root)
        target = self.root/'tests/SRMHD_COMP_ISOTH/runs/fresh'
        self.assertEqual(new(target), target)
        self.assertFalse(target.exists())


class WindowPhysicsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(HERE))
        cls.A = importlib.import_module('driven_amplitude')
        cls.np = importlib.import_module('numpy')

    def fixture(self):
        np, a = self.np, self.A
        cj = copy.deepcopy(a.expected_case(NAMES[0]))
        cj.update(dt=.25, T_A=104., volume=1., B0=2., theta=1., h=5.)
        n = 1664
        i = np.arange(n+1)
        alt = i % 2
        cons = np.zeros((n+1, 27))
        cons[:, 0], cons[:, 1] = .25*i, .25
        cons[:, 2] = 10.+.125*i
        cons[:, 3] = (cons[:, 2]-10.)/10.
        cons[:, 7] = 100.+2.5*i
        cons[:, 12] = 2.+6.*alt  # A^2 = 1,4: rms sqrt(5/2), mean A=3/2.
        cons[0, 12] = 4.  # Independent fixed normalization, not a window mean.
        cons[:, 13] = 1.+2.*alt
        cons[:, 14] = 5.*(2.+6.*alt)*cons[:, 13]  # instantaneous sigma = 2,8.
        cons[:, 15] = .01+.08*alt
        cons[:, 16] = .04+.12*alt
        cons[:, 17:21] = 1.
        cons[:, 21] = 1.1+.5*alt
        cons[:, 22] = .3+.3*alt
        cj['initial'] = dict(M0=10., E0=100., initial_cons=list(cons[0]))
        cj['initial_cons'] = list(cons[0])
        budget = np.zeros((n, 27))
        budget[:, 0], budget[:, 1] = .25*np.arange(n), .25
        # Mdot = 1 - 1/4 - 1/4 = 1/2. RJD mass is already part of Mdot_N.
        budget[:, 2:6] = (.5, 1., -.25, -.25)
        # Edot=heat+work+RJD+alias+hyper+time = 10.
        budget[:, 6:12] = (10., 4.75, 2., 2.75, -1., 6.25)
        budget[:, 18], budget[:, 19] = cons[:-1, 7], cons[1:, 7]
        budget[:, 20:24] = (-.5, .1, 7., 3.)
        budget[:, 24:27] = (1., -2., 3.)
        reg = np.zeros((n, 6))
        reg[:, 0], reg[:, 1], reg[:, 2] = .25*np.arange(n), .25, 1.
        return cons, budget, reg, cj

    def reports(self):
        return self.A.window_report(*self.fixture())

    def test_fixed_index_windows_and_rms_not_mean_amplitude(self):
        rows = self.reports()
        self.assertEqual([(r['name'], r['start_step'], r['end_step']) for r in rows],
                         [('2_3TA', 832, 1248), ('3_4TA', 1248, 1664), ('2_4TA', 832, 1664)])
        for r in rows:
            self.assertAlmostEqual(r['state']['Aeff'], math.sqrt(2.5), places=13)
            self.assertNotAlmostEqual(r['state']['Aeff'], 1.5, places=4)
            self.assertAlmostEqual(r['state']['veff'], math.sqrt(.05), places=13)
            self.assertAlmostEqual(r['state']['ueff'], math.sqrt(.1), places=13)
            self.assertAlmostEqual(r['state']['Ms'], .5, places=13)
            self.assertAlmostEqual(r['state']['a2'], .2, places=14)

    def test_average_instantaneous_sigma_not_ratio_of_time_averages(self):
        for r in self.reports():
            # Equal trapezoid populations: sigma=(2+8)/2=5. Averaging b² and
            # rho separately would instead give ((2+24)/2)/((1+3)/2)=6.5.
            self.assertAlmostEqual(r['state']['sigma_b_mean'], 5., places=13)
            self.assertNotAlmostEqual(r['state']['sigma_b_mean'], 6.5, places=4)

    def test_signed_rates_exclude_stored_energies_and_direct_is_not_work(self):
        r = self.reports()[0]
        self.assertEqual(r['duration'], 104.)
        signed = r['signed']
        self.assertEqual(signed['rate_columns_one_based'], list(range(3, 19))+list(range(21, 28)))
        self.assertEqual(len(signed['rate_integrals']), 23)
        energy = signed['energy']
        expected = dict(heat=208., force_direct=728., force_work=312., RJD=-52., hyper=-104.,
                        pure_alias=26., time_residual=650., energy_change=1040., energy_telescoping_error=0.)
        for key, value in expected.items():
            self.assertAlmostEqual(energy[key], value, places=10, msg=key)
            self.assertAlmostEqual(signed['energy_over_EdB0'][key], value/4., places=10, msg=key)
        self.assertAlmostEqual(sum(energy[k] for k in ('heat', 'force_work', 'RJD', 'hyper',
                                                       'pure_alias', 'time_residual')),
                               energy['energy_change'], places=10)
        by_column = dict(zip(signed['rate_columns_one_based'], signed['rate_integrals']))
        self.assertNotIn(19, by_column)
        self.assertNotIn(20, by_column)
        self.assertAlmostEqual(by_column[25], 104.)
        self.assertAlmostEqual(by_column[26], -208.)
        self.assertAlmostEqual(by_column[27], 312.)

    def test_mass_window_change_initial_drift_and_fixed_normalization(self):
        r = self.reports()[0]['signed']
        expected = dict(change=52., drift_start=104., drift_end=156., actual_rate_integral=52.,
                        hyper=-26., RJD=10.4, residual=-26.)
        for key, value in expected.items():
            self.assertAlmostEqual(r['mass'][key], value, places=10, msg=key)
            self.assertAlmostEqual(r['mass_over_M0'][key], value/10., places=10, msg=key)
        # The extra RJD diagnostic is not added to the already inclusive N rate.
        integral = dict(zip(r['rate_columns_one_based'], r['rate_integrals']))
        self.assertAlmostEqual(integral[4]+integral[5]+integral[6], r['mass']['change'], places=10)

    def test_rk_row_indices_and_stage1_counts_are_half_open(self):
        cons, budget, reg, cj = self.fixture()
        budget[:, 8] = 0.
        budget[831, 8] = 1e6  # Must not leak from the excluded transient.
        budget[832, 8], budget[1248, 8], budget[1663, 8] = 4., 8., 16.
        reg[831, 3:5] = (.9, .9)
        reg[832, 3:5], reg[1248, 3:5], reg[1663, 3:5] = (.25, .5), (.75, .8), (1., 1.)
        # State extrema use the closed endpoint interval, unlike RK rows and
        # stage-one counts. The policy explicitly retains the final state.
        cons[1248, 17], cons[1248, 21] = .01, 3.
        cons[1664, 17], cons[1664, 21] = .005, 4.
        rows = self.A.window_report(cons, budget, reg, cj)
        for r, heat, active, peak in zip(rows, (1., 6., 7.), (1, 2, 3), (.25, 1., 1.)):
            self.assertAlmostEqual(r['signed']['energy']['heat'], heat)
            self.assertEqual(r['stage1']['active_steps'], active)
            self.assertEqual(r['stage1']['steps'], r['end_step']-r['start_step'])
            self.assertEqual(r['stage1']['max_nu_ratio'], peak)
        self.assertEqual([r['state']['rho_min'] for r in rows], [.01, .005, .005])
        self.assertEqual([r['state']['W_max'] for r in rows], [3., 4., 4.])

    def test_trapezoid_combined_window_uses_integrand_not_average_of_rms(self):
        cons, budget, reg, cj = self.fixture()
        # A² is linear in the step index. Trapezoids integrate it exactly.
        cons[:, 12] = 2.*self.np.arange(1665)
        rows = self.A.window_report(cons, budget, reg, cj)
        expected = (math.sqrt(1040.), math.sqrt(1456.), math.sqrt(1248.))
        for r, value in zip(rows, expected):
            self.assertAlmostEqual(r['state']['Aeff'], value, places=12)
        self.assertNotAlmostEqual(rows[2]['state']['Aeff'],
                                  (rows[0]['state']['Aeff']+rows[1]['state']['Aeff'])/2., places=5)

    def test_window_shape_nonfinite_and_normalization_domains_fail(self):
        cons, budget, reg, cj = self.fixture()
        for arrays in ((cons[:-1], budget, reg), (cons, budget[:, :-1], reg), (cons, budget, reg[:-1])):
            with self.assertRaises(ValueError):
                self.A.window_report(*arrays, cj)
        for index, col in ((0, 7), (1000, 14)):
            bad = cons.copy()
            bad[index, col] = float('nan')
            with self.assertRaises(ValueError):
                self.A.window_report(bad, budget, reg, cj)
        for target, index, col in (('budget', 0, 8), ('reg', 1000, 3)):
            b, r = budget.copy(), reg.copy()
            (b if target == 'budget' else r)[index, col] = float('inf')
            with self.assertRaises(ValueError):
                self.A.window_report(cons, b, r, cj)
        for key in ('M0', 'EdB0'):
            bad = copy.deepcopy(cj)
            if key == 'M0':
                bad['initial']['M0'] = 0.
            else:
                bad['initial']['initial_cons'][12] = 0.
            with self.assertRaises(ValueError):
                self.A.window_report(cons, budget, reg, bad)
        bad = cons.copy()
        bad[900, 13] = 0.
        with self.assertRaises((ValueError, FloatingPointError)):
            self.A.window_report(bad, budget, reg, cj)

    def test_nonnegative_quadratic_domains_and_signed_edb_without_clamping(self):
        cons, budget, reg, cj = self.fixture()
        for col in (14, 15, 16):  # b², v², W²v² are native sums of nonnegative values.
            bad = cons.copy()
            bad[900, col] = -1e-8
            with self.assertRaises(ValueError):
                self.A.window_report(bad, budget, reg, cj)
        # EdB is a subtraction of two extensive energies. Preserve a negative
        # roundoff observation and report unavailable RMS, rather than clamp.
        cons[:, 12] = -1e-15
        for row in self.A.window_report(cons, budget, reg, cj):
            self.assertIsNone(row['state']['Aeff'])
            self.assertLess(row['state']['mean_squares']['Aeff'], 0.)
            json.dumps(row, allow_nan=False)


class ScientificWorkflowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(HERE))
        cls.A = importlib.import_module('driven_amplitude')
        cls.np = importlib.import_module('numpy')
        a = cls.A
        sources = a.source_hashes()
        cls.source_patch = patch.object(a, 'source_hashes', return_value=sources)
        cls.source_patch.start()
        cls.tmp = tempfile.TemporaryDirectory(dir=str(Path(tempfile.gettempdir()).resolve()))
        cls.root = Path(cls.tmp.name)
        cls.root_patch = patch.object(a, 'ROOT', cls.root)
        cls.root_patch.start()
        (cls.root/'bin').mkdir()
        p = cls.root/a.EXE
        p.write_text('#!/bin/bash\nexit 99\n')
        p.chmod(0o700)
        cls.binary_patch = patch.object(a, 'binary_digest', return_value=a.EXE_MD5)
        cls.binary_patch.start()
        cls.qbinary_patch = patch.object(a.Q, 'binary_digest', return_value=a.EXE_MD5)
        cls.qbinary_patch.start()
        cls.runs = cls.root/'amplitude'
        _, _, cls.manifest, cls.pin = a.generate(cls.runs, cls.root/'reference')
        cls.original = {p.relative_to(cls.root).as_posix(): p.read_bytes()
                        for p in cls.root.rglob('*') if p.is_file()}

    @classmethod
    def tearDownClass(cls):
        cls.qbinary_patch.stop()
        cls.binary_patch.stop()
        cls.root_patch.stop()
        cls.source_patch.stop()
        cls.tmp.cleanup()

    def tearDown(self):
        for p in sorted(self.root.rglob('*'), key=lambda p: len(p.parts), reverse=True):
            rel = p.relative_to(self.root).as_posix()
            if p.is_symlink() or (p.is_file() and rel not in self.original):
                p.unlink()
            elif p.is_dir() and not any(k.startswith(rel+'/') for k in self.original):
                p.rmdir()
        for name, data in self.original.items():
            p = self.root/name
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(data)

    def repin(self, transform):
        d = json.loads(self.manifest.read_text())
        transform(d)
        self.manifest.write_text(json.dumps(d, allow_nan=False))
        return hashlib.sha256(self.manifest.read_bytes()).hexdigest()

    def fake_outputs(self):
        a, np = self.A, self.np
        for name in NAMES:
            run = self.runs/name
            cj = json.loads((run/'case.json').read_text())
            n, dt, N = cj['nstep'], cj['dt'], cj['N']
            u = a.load_reference(run, cj, self.manifest, self.pin)
            g = a.Q.G.Grid(N, N, N)
            m = a.Q.S3.Map(g, cj['theta'])
            u = m.filter_state(u)
            mo = m.monitors(m.prim(u))
            cons = np.asarray([m.cons_row(i*dt, dt, mo, mo['M']) for i in range(n+1)])
            budget = np.zeros((n, 27))
            budget[:, 0], budget[:, 1] = np.arange(n)*dt, dt
            budget[:, 18:20] = mo['E']
            cfl = np.asarray([[i*dt, dt, cj['dt_adv'], mo['W_max'], mo['v_max'], 0., 0.] for i in range(n)])
            reg = np.asarray([[i*dt, dt, cj['dt_reg'], 0., 0., 0.] for i in range(n)])
            for file, array in (('conservation.dat', cons), ('budget.dat', budget), ('cfl.dat', cfl), ('reg.dat', reg)):
                np.savetxt(run/file, array, fmt='%.17e')
            a.Q.G.write_restart(str(run/'restart'), g, u[0], tuple(u[1:4]), tuple(u[4:]), tt=n*dt, tsc=n*dt)
            (run/'calliope.out.std').write_text(
                ' forcing: nk_stir = 25 modes per field, stir_seed = 314159\n # of steps advanced '+str(n)+'\n'+
                f' SRMHD_COMP_ISOTH reg_stage_stats: reg_on=T calls={3*n} active_calls=0 invalid_calls=0 max_nu_ratio=0.0\n'+
                f' SRMHD_COMP_ISOTH {a.K.RANK_HEADER}\n   step (solve) 1.0 2.0 100.0 %\n')
            (run/'exit_status').write_text('exit 0\n')
            (run/'calliope_run.in').write_bytes((run/'calliope.in').read_bytes())

    def test_fixed_matrix_references_paired_noise_and_no_scientific_verdict(self):
        a = self.A
        self.assertEqual(a.case_names(), NAMES)
        manifest = a.verify_inputs(self.runs, self.manifest, self.pin, fresh=True)
        self.assertEqual(len(manifest['references']), 2)
        protocol = a.protocol_definition()
        self.assertFalse(protocol['independent_realizations'])
        self.assertFalse(protocol['initial_memory_removed_claim'])
        self.assertFalse(protocol['out3d_and_spatial_resolution_assessed'])
        self.assertEqual(protocol['scientific_verdict'], 'not_assessed')
        for left, right in ((NAMES[0], NAMES[2]), (NAMES[1], NAMES[3])):
            ca, cb = [json.loads((self.runs/n/'case.json').read_text()) for n in (left, right)]
            self.assertEqual(ca['nstep'], 1664)
            self.assertEqual(ca['dt'], cb['dt'])
            self.assertEqual(ca['forcing']['stir_seed'], cb['forcing']['stir_seed'])
            self.assertEqual(ca['ic_md5'], cb['ic_md5'])
            self.assertEqual(ca['initial_cons'], cb['initial_cons'])
            self.assertAlmostEqual(cb['forcing']['amplitude']/ca['forcing']['amplitude'], 3., places=14)
            # The shared IC is not permission to reuse the smaller-chi forcing
            # annotation: the coherent startup forcing scales by exactly three.
            fa, fb = [c['initial']['forcing_initial'] for c in (ca, cb)]
            self.assertAlmostEqual(fb['projected_rms']/fa['projected_rms'], 3., places=13)
            self.assertAlmostEqual(fa['projected_rms_TA_over_inertia'], math.sqrt(48.)*.01, places=13)
            self.assertAlmostEqual(fb['projected_rms_TA_over_inertia'], math.sqrt(48.)*.03, places=13)
            self.assertEqual(ca['scientific_verdict'], 'not_assessed')

    def test_external_pin_protocol_source_and_binary_tamper_fail(self):
        a = self.A
        with self.assertRaises(ValueError):
            a.read_manifest(self.manifest, '0'*64)
        with patch.object(a, 'source_hashes', return_value={}):
            with self.assertRaises(ValueError):
                a.read_manifest(self.manifest, self.pin)
        with patch.object(a, 'binary_digest', return_value='0'*32):
            with self.assertRaises(ValueError):
                a.read_manifest(self.manifest, self.pin)
        original = self.manifest.read_bytes()
        for change in (lambda d: d.update(protocol_sha256='0'*64),
                       lambda d: d['binary'].update(path='bin/another_model')):
            self.manifest.write_bytes(original)
            pin = self.repin(change)
            with self.assertRaises(ValueError):
                a.read_manifest(self.manifest, pin)

    def test_fixed_input_and_canonical_metadata_cannot_be_repinned_away(self):
        a = self.A
        p = self.runs/NAMES[0]/'calliope.in'
        p.write_text(p.read_text().replace('nstep = 1664', 'nstep = 1663'))
        with self.assertRaises(ValueError):
            a.verify_inputs(self.runs, self.manifest, self.pin)
        p.write_bytes(self.original[p.relative_to(self.root).as_posix()])
        p = self.runs/NAMES[0]/'case.json'
        cj = json.loads(p.read_text())
        cj['forcing']['chi'] = .02
        p.write_text(json.dumps(cj))
        pin = self.repin(lambda d: d['input_snapshot'].update({NAMES[0]+'/case.json': a.Q.md5(p)}))
        with self.assertRaises(ValueError):
            a.verify_inputs(self.runs, self.manifest, pin)

    def test_npy_ic_clock_and_alias_mutations_rejected(self):
        a = self.A
        d = a.read_manifest(self.manifest, self.pin)
        desc = next(iter(d['references'].values()))
        p = self.manifest.parent/desc['filename']
        old = p.read_bytes()
        p.write_bytes(old[:-1]+bytes([old[-1]^1]))
        with self.assertRaises(ValueError):
            a.verify_inputs(self.runs, self.manifest, self.pin)
        p.write_bytes(old)
        p = self.runs/NAMES[0]/'ic/time.dat'
        p.write_text('# t\n1 1\n')
        with self.assertRaises(ValueError):
            a.verify_inputs(self.runs, self.manifest, self.pin)
        p.write_bytes(self.original[p.relative_to(self.root).as_posix()])
        alias = self.root/'aliased_runs'
        alias.symlink_to(self.runs, target_is_directory=True)
        with self.assertRaises(ValueError):
            a.verify_inputs(alias, self.manifest, self.pin)

    def test_new_output_freshness_and_no_evolution_during_verification(self):
        a = self.A
        with self.assertRaises(ValueError):
            a.generate(self.runs)
        new = self.root/'not_created'
        with self.assertRaises(ValueError):
            a.generate(new, new/'reference')
        self.assertFalse(new.exists())
        with patch.object(a.Q.S3.Map, 'rhs', side_effect=AssertionError('verification must not evolve')):
            a.verify_inputs(self.runs, self.manifest, self.pin, fresh=True)
        (self.runs/NAMES[0]/'exit_status').write_text('incomplete\n')
        with self.assertRaises(ValueError):
            a.verify_inputs(self.runs, self.manifest, self.pin, fresh=True)

    def test_native_shaped_io_fixture_passes_and_partial_remains_invalid(self):
        self.fake_outputs()
        result = self.A.analyze(self.runs, self.manifest, self.pin)
        self.assertTrue(result['pass_'], result)
        self.assertEqual(result['scientific_verdict'], 'not_assessed')
        p = self.runs/NAMES[0]/'exit_status'
        p.write_text('incomplete\n')
        result = self.A.analyze(self.runs, self.manifest, self.pin)
        self.assertFalse(result['pass_'])

    def test_operational_shape_clock_cfl_and_all_stage_counts_fail(self):
        self.fake_outputs()
        a, np = self.A, self.np
        run = self.runs/NAMES[0]
        for file, col, value in (('budget.dat', 0, 999.), ('cfl.dat', 2, 0.), ('reg.dat', 3, 1.1)):
            p = run/file
            old = p.read_bytes()
            table = np.loadtxt(p)
            table[0, col] = value
            np.savetxt(p, table, fmt='%.17e')
            self.assertFalse(a.check_run(run, self.manifest, self.pin)['pass_'], file)
            p.write_bytes(old)
        p = run/'budget.dat'
        old = p.read_bytes()
        np.savetxt(p, np.loadtxt(p)[:, :-1])
        self.assertFalse(a.check_run(run, self.manifest, self.pin)['pass_'])
        p.write_bytes(old)
        p = run/'calliope.out.std'
        p.write_text(p.read_text().replace('calls=4992', 'calls=4991'))
        self.assertFalse(a.check_run(run, self.manifest, self.pin)['pass_'])

    def test_nonfinite_final_state_recovery_table_and_protected_reports(self):
        self.fake_outputs()
        a, np = self.A, self.np
        run = self.runs/NAMES[0]
        p = run/'conservation.dat'
        original = p.read_bytes()
        table = np.loadtxt(p)
        table[-1, 7] = float('nan')
        np.savetxt(p, table)
        result = a.check_run(run, self.manifest, self.pin)
        self.assertFalse(result['pass_'])
        json.dumps(result, allow_nan=False)
        p.write_bytes(original)
        # A non-finite actual saved field must fail separately from table data.
        state_file = run/'restart/sx.dat'
        raw = np.fromfile(state_file, dtype='<c16')
        raw[0] = complex(float('nan'), 0.)
        raw.tofile(state_file)
        result = a.check_run(run, self.manifest, self.pin)
        self.assertFalse(result['pass_'])
        json.dumps(result, allow_nan=False)
        dest = run/a.POSTCHECK
        a.write_json(dest, result)
        with self.assertRaises(ValueError):
            a.write_json(dest, dict(pass_=True))
        self.assertFalse(json.loads(dest.read_text())['pass_'])
        old = self.root/'old_case'
        old.mkdir()
        with self.assertRaises(ValueError):
            a.main(['check', str(old), '--manifest', str(self.manifest), '--sha256', self.pin])
        self.assertFalse((old/a.POSTCHECK).exists())


if __name__ == '__main__':
    if '--stdlib-only' in sys.argv:
        suite = unittest.defaultTestLoader.loadTestsFromTestCase(StdlibSafetyTests)
        raise SystemExit(not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful())
    unittest.main(verbosity=2)
