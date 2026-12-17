#!/usr/bin/env python3
"""Matched-grid workflow tests; scientific tests run on TSUBAME only.

--stdlib-only extracts actual path/protocol/report functions through AST. It
does not import NumPy or any scientific module. Analytic window fixtures use
two-point populations and signed balances rather than a copied reduction.
"""
import argparse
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
NAMES = ['cold_N32', 'hot_N32', 'cold_N64', 'hot_N64']
NSTEPS = 3328
DONOR = None


def configure_donor(runs, manifest, sha256):
    """Configure this test module only; production policy is never patched."""
    global DONOR
    if not runs or not manifest or not isinstance(sha256, str) or len(sha256) != 64 \
            or any(c not in '0123456789abcdef' for c in sha256):
        raise ValueError('all three external donor test arguments are required')
    DONOR = (Path(runs), Path(manifest), sha256)


class StdlibSafetyTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(dir=str(Path(tempfile.gettempdir()).resolve()))
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        tree = ast.parse((HERE/'gen_driven_perf.py').read_text())
        ns = dict(Path=Path, PurePosixPath=PurePosixPath, os=os)
        funcs = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in ('_no_alias', 'safe')]
        exec(compile(ast.Module(body=funcs, type_ignores=[]), '<actual-perf-guards>', 'exec'), ns)
        tree = ast.parse((HERE/'driven_grid.py').read_text())
        literal = next(ast.literal_eval(n.value) for n in tree.body if isinstance(n, ast.Assign)
                       and any(isinstance(t, ast.Name) and t.id == '_PROTOCOL_JSON' for t in n.targets))
        helper = SimpleNamespace(_no_alias=ns['_no_alias'], safe=ns['safe'])
        self.ns = dict(Path=Path, json=json, hashlib=hashlib, ROOT=self.root, P=helper,
                       _PROTOCOL_JSON=literal, PROTOCOL=json.loads(literal))
        names = {'protocol_definition', 'protocol_hash', 'case_names', 'safe', '_new_tree', 'write_json'}
        funcs = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in names]
        self.assertEqual({n.name for n in funcs}, names)
        exec(compile(ast.Module(body=funcs, type_ignores=[]), '<actual-grid-pure>', 'exec'), self.ns)

    def test_protocol_hash_fresh_copy_and_mutation_guard(self):
        definition = self.ns['protocol_definition']
        p = definition()
        self.assertEqual(p['case_order'], NAMES)
        self.assertEqual(p['nstep'], NSTEPS)
        self.assertFalse(p['independent_realizations'])
        self.assertEqual(p['scientific_verdict'], 'not_assessed')
        self.assertEqual(self.ns['protocol_hash'](), hashlib.sha256(
            json.dumps(p, sort_keys=True, separators=(',', ':')).encode()).hexdigest())
        p['case_order'].clear()
        self.assertEqual(self.ns['case_names'](), NAMES)
        self.ns['PROTOCOL']['independent_realizations'] = True
        with self.assertRaises(ValueError):
            definition()

    def test_exclusive_failure_report_and_nonfinite_rejection(self):
        p = self.root/'summary.json'
        self.ns['write_json'](p, dict(pass_=False))
        with self.assertRaises(ValueError):
            self.ns['write_json'](p, dict(pass_=True))
        self.assertFalse(json.loads(p.read_text())['pass_'])
        with self.assertRaises(ValueError):
            self.ns['write_json'](self.root/'nan.json', dict(value=float('nan')))
        self.assertFalse((self.root/'nan.json').exists())

    def test_traversal_and_symbolic_parent_rejected(self):
        directory = self.root/'data'; directory.mkdir()
        (directory/'input').write_text('original')
        self.assertEqual(self.ns['safe'](directory, 'input').read_text(), 'original')
        with self.assertRaises(ValueError):
            self.ns['safe'](directory, '../outside')
        alias = self.root/'alias'; alias.symlink_to(directory, target_is_directory=True)
        with self.assertRaises(ValueError):
            self.ns['safe'](alias, 'input')
        with self.assertRaises(ValueError):
            self.ns['write_json'](alias/'new', {})
        self.assertFalse((directory/'new').exists())

    def test_old_source_audit_and_data_trees_protected(self):
        new = self.ns['_new_tree']
        for rel in ('src', 'tasks', 'check_old', 'tests/SRMHD_COMP_ISOTH/runs/old'):
            path = self.root/rel; path.mkdir(parents=True, exist_ok=True)
            (path/'sentinel').write_text('original')
            with self.assertRaises(ValueError):
                new(path/'replacement')
            self.assertEqual((path/'sentinel').read_text(), 'original')
        target = self.root/'tests/SRMHD_COMP_ISOTH/runs/fresh'
        self.assertEqual(new(target), target)
        self.assertFalse(target.exists())
        outside = self.root.parent/(self.root.name+'_outside')
        with self.assertRaises(ValueError): new(outside)
        self.assertFalse(outside.exists())


class WindowPhysicsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(HERE))
        cls.A = importlib.import_module('driven_grid')
        cls.np = importlib.import_module('numpy')

    def fixture(self):
        np, a = self.np, self.A
        cj = copy.deepcopy(a.expected_case(NAMES[0]))
        cj.update(dt=.125, T_A=104., volume=1., B0=2., theta=1., h=5.)
        i = np.arange(NSTEPS+1); alt = i % 2
        cons = np.zeros((NSTEPS+1, 27))
        cons[:, 0], cons[:, 1] = .125*i, .125
        cons[:, 2], cons[:, 7] = 10.+.0625*i, 100.+1.25*i
        cons[:, 3] = (cons[:, 2]-10.)/10.
        cons[:, 12] = 2.+6.*alt  # A^2 = 1,4 -> RMS sqrt(2.5), mean A=1.5.
        cons[:, 13] = 1.+2.*alt
        cons[:, 14] = 5.*(2.+6.*alt)*cons[:, 13]  # instantaneous sigma=2,8.
        cons[:, 15], cons[:, 16] = .01+.08*alt, .04+.12*alt
        cons[:, 17:21], cons[:, 21], cons[:, 22] = 1., 1.1+.5*alt, .3+.3*alt
        cj['initial'] = dict(M0=10., E0=100., initial_cons=list(cons[0]))
        cj['initial_cons'] = list(cons[0])
        budget = np.zeros((NSTEPS, 27))
        budget[:, 0], budget[:, 1] = .125*np.arange(NSTEPS), .125
        budget[:, 2:6] = (.5, 1., -.25, -.25)  # N includes RJD, total Mdot=.5.
        budget[:, 6:12] = (10., 4.75, 2., 2.75, -1., 6.25)
        budget[:, 18], budget[:, 19] = cons[:-1, 7], cons[1:, 7]
        budget[:, 20:24], budget[:, 24:27] = (-.5, .1, 7., 3.), (1., -2., 3.)
        reg = np.zeros((NSTEPS, 6))
        reg[:, 0], reg[:, 1], reg[:, 2] = .125*np.arange(NSTEPS), .125, 1.
        return cons, budget, reg, cj

    def test_four_integer_windows_rms_and_instantaneous_sigma_average(self):
        rows = self.A.window_report(*self.fixture())
        self.assertEqual([(r['name'], r['start_step'], r['end_step']) for r in rows],
                         [('2_3TA', 1664, 2496), ('3_4TA', 2496, 3328),
                          ('2_4TA', 1664, 3328), ('0_4TA', 0, 3328)])
        for r in rows:
            state = r['state']
            self.assertAlmostEqual(state['Aeff'], math.sqrt(2.5), places=13)
            self.assertNotAlmostEqual(state['Aeff'], 1.5, places=4)
            self.assertAlmostEqual(state['veff'], math.sqrt(.05), places=13)
            self.assertAlmostEqual(state['ueff'], math.sqrt(.1), places=13)
            self.assertAlmostEqual(state['Ms'], .5, places=13)
            self.assertAlmostEqual(state['sigma_b_mean'], 5., places=13)
            self.assertNotAlmostEqual(state['sigma_b_mean'], 6.5, places=4)

    def test_signed_energy_rates_endpoints_and_direct_not_work(self):
        row = self.A.window_report(*self.fixture())[0]; signed = row['signed']
        self.assertEqual(signed['rate_columns_one_based'], list(range(3, 19))+list(range(21, 28)))
        self.assertEqual(len(signed['rate_integrals']), 23)
        expected = dict(heat=208., force_direct=728., force_work=312., RJD=-52., hyper=-104.,
                        pure_alias=26., time_residual=650., energy_change=1040., energy_telescoping_error=0.)
        for key, value in expected.items():
            self.assertAlmostEqual(signed['energy'][key], value, places=10, msg=key)
            self.assertAlmostEqual(signed['energy_over_EdB0'][key], value/2., places=10, msg=key)
        by_column = dict(zip(signed['rate_columns_one_based'], signed['rate_integrals']))
        self.assertNotIn(19, by_column); self.assertNotIn(20, by_column)
        self.assertEqual([by_column[c] for c in (25, 26, 27)], [104., -208., 312.])
        self.assertAlmostEqual(sum(signed['energy'][k] for k in (
            'heat', 'force_work', 'RJD', 'hyper', 'pure_alias', 'time_residual')), 1040.)

    def test_mass_decomposition_subtracts_rjd_from_inclusive_n(self):
        for row in self.A.window_report(*self.fixture()):
            duration = row['duration']; mass = row['signed']['mass']
            expected = dict(change=.5*duration, N_inclusive=duration, N_without_RJD=.9*duration,
                            direct_RJD=.1*duration, hyper=-.25*duration, time_residual=-.25*duration)
            for key, value in expected.items():
                self.assertAlmostEqual(mass[key], value, places=10, msg=key)
                self.assertAlmostEqual(row['signed']['mass_over_M0'][key], value/10., places=10, msg=key)
            self.assertAlmostEqual(sum(mass[k] for k in ('N_without_RJD', 'direct_RJD', 'hyper', 'time_residual')),
                                   mass['change'], places=10)
            self.assertAlmostEqual(mass['N_inclusive']+mass['hyper']+mass['time_residual'], mass['change'])

    def test_half_open_rates_closed_state_extrema_and_full_window(self):
        cons, budget, reg, cj = self.fixture(); budget[:, 8] = 0.
        budget[1663, 8], budget[1664, 8], budget[2496, 8], budget[3327, 8] = 800., 8., 16., 32.
        reg[1663, 3], reg[1664, 3], reg[2496, 3], reg[3327, 3] = .9, .25, .75, 1.
        cons[2496, 17], cons[3328, 17] = .01, .005
        rows = self.A.window_report(cons, budget, reg, cj)
        self.assertEqual([r['signed']['energy']['heat'] for r in rows], [1., 6., 7., 107.])
        self.assertEqual([r['stage1']['active_steps'] for r in rows], [1, 2, 3, 4])
        self.assertEqual([r['state']['rho_min'] for r in rows], [.01, .005, .005, .005])

    def test_combined_rms_is_integrated_before_square_root(self):
        cons, budget, reg, cj = self.fixture()
        cons[:, 12] = 2.*self.np.arange(NSTEPS+1)
        rows = self.A.window_report(cons, budget, reg, cj)
        for row, expected in zip(rows, (math.sqrt(2080.), math.sqrt(2912.), math.sqrt(2496.), math.sqrt(1664.))):
            self.assertAlmostEqual(row['state']['Aeff'], expected, places=12)
        self.assertNotAlmostEqual(rows[2]['state']['Aeff'],
                                  (rows[0]['state']['Aeff']+rows[1]['state']['Aeff'])/2., places=5)

    def test_shape_finite_domains_and_signed_edb_without_floor(self):
        cons, budget, reg, cj = self.fixture()
        for arrays in ((cons[:-1], budget, reg), (cons, budget[:, :-1], reg), (cons, budget, reg[:-1])):
            with self.assertRaises(ValueError): self.A.window_report(*arrays, cj)
        for col in (13, 14, 15, 16):
            bad = cons.copy(); bad[1700, col] = -1e-8
            with self.assertRaises((ValueError, FloatingPointError)):
                self.A.window_report(bad, budget, reg, cj)
        bad = budget.copy(); bad[1700, 22] = float('nan')
        with self.assertRaises(ValueError): self.A.window_report(cons, bad, reg, cj)
        cons[:, 12] = -1e-15
        for row in self.A.window_report(cons, budget, reg, cj):
            self.assertIsNone(row['state']['Aeff'])
            self.assertLess(row['state']['mean_squares']['Aeff'], 0.)
            json.dumps(row, allow_nan=False)


class ScientificWorkflowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(HERE)); cls.A = importlib.import_module('driven_grid')
        cls.np = importlib.import_module('numpy'); a = cls.A
        sources = a.source_hashes()
        cls.patches = []
        cls.tmp = tempfile.TemporaryDirectory(dir=str(Path(tempfile.gettempdir()).resolve()))
        cls.addClassCleanup(cls.tmp.cleanup); cls.root = Path(cls.tmp.name)
        def apply(target, name, **kwargs):
            item = patch.object(target, name, **kwargs); item.start()
            cls.addClassCleanup(item.stop); cls.patches.append(item)
        apply(a, 'source_hashes', return_value=sources)
        apply(a, 'ROOT', new=cls.root)
        apply(a, 'binary_digest', return_value=a.EXE_MD5)
        apply(a.P, 'binary_digest', return_value=a.EXE_MD5)
        (cls.root/'bin').mkdir(); exe = cls.root/a.EXE
        exe.write_text('#!/bin/bash\nexit 99\n'); exe.chmod(0o700)
        if DONOR is None:
            raise RuntimeError('real fixed donor required: pass --donor-runs/--donor-manifest/--donor-sha256 or configure_donor()')
        cls.donor, cls.donor_manifest, cls.donor_pin = DONOR
        if not cls.donor.is_dir() or not cls.donor_manifest.is_file():
            raise RuntimeError('real external donor dataset is unavailable; integration tests are not skipped')
        if cls.donor_pin != a.protocol_definition()['donor']['manifest_sha256']:
            raise ValueError('test donor must use the immutable production manifest pin')
        cls.runs = cls.root/'grid'
        # New inputs must copy existing bytes, never silently regenerate an IC.
        with patch.object(a.P.G6, 'setup', side_effect=AssertionError('new generator may only copy donor')):
            _, _, cls.manifest, cls.pin = a.generate(cls.runs, cls.root/'reference',
                donor_runs=cls.donor, donor_manifest=cls.donor_manifest, donor_sha256=cls.donor_pin)
        cls.original = {p.relative_to(cls.root).as_posix():p.read_bytes()
                        for p in cls.root.rglob('*') if p.is_file()}

    def tearDown(self):
        for p in sorted(self.root.rglob('*'), key=lambda p: len(p.parts), reverse=True):
            rel = p.relative_to(self.root).as_posix()
            if p.is_symlink() or (p.is_file() and rel not in self.original): p.unlink()
            elif p.is_dir() and not any(k.startswith(rel+'/') for k in self.original): p.rmdir()
        for name, data in self.original.items():
            p = self.root/name; p.parent.mkdir(parents=True, exist_ok=True); p.write_bytes(data)

    def repin(self, transform):
        d = json.loads(self.manifest.read_text()); transform(d)
        self.manifest.write_text(json.dumps(d, allow_nan=False)); return self.A.P.sha256(self.manifest)

    def fake_outputs(self):
        a, np = self.A, self.np
        for name in NAMES:
            run = self.runs/name; cj = json.loads((run/'case.json').read_text())
            n, dt, N = cj['nstep'], cj['dt'], cj['N']
            u = a.load_reference(run, cj, self.manifest, self.pin); g = a.P.G.Grid(N, N, N)
            m = a.P.S3.Map(g, cj['theta']); u = m.filter_state(u); mo = m.monitors(m.prim(u))
            cons = np.asarray([m.cons_row(i*dt, dt, mo, mo['M']) for i in range(n+1)])
            budget = np.zeros((n, 27)); budget[:, 0], budget[:, 1] = np.arange(n)*dt, dt
            budget[:, 18:20] = mo['E']
            cfl = np.asarray([[i*dt, dt, cj['dt_adv'], mo['W_max'], mo['v_max'], 0., 0.] for i in range(n)])
            reg = np.asarray([[i*dt, dt, cj['dt_reg'], 0., 0., 0.] for i in range(n)])
            for file, arr in (('conservation.dat', cons), ('budget.dat', budget), ('cfl.dat', cfl), ('reg.dat', reg)):
                np.savetxt(run/file, arr, fmt='%.17e')
            a.P.G.write_restart(str(run/'restart'), g, u[0], tuple(u[1:4]), tuple(u[4:]), tt=n*dt, tsc=n*dt)
            (run/'calliope.out.std').write_text(' forcing: nk_stir = 25 modes per field, stir_seed = 314159\n'+
                f' # of steps advanced {n}\n SRMHD_COMP_ISOTH reg_stage_stats: reg_on=T calls={3*n} active_calls=0 invalid_calls=0 max_nu_ratio=0.0\n'+
                f' SRMHD_COMP_ISOTH {a.K.RANK_HEADER}\n   step (solve) 1.0 2.0 100.0 %\n')
            (run/'exit_status').write_text('exit 0\n')
            (run/'calliope_run.in').write_bytes((run/'calliope.in').read_bytes())

    def test_four_matrix_common_dt_forcing_and_exact_donor_copies(self):
        a = self.A; d = a.verify_inputs(self.runs, self.manifest, self.pin, fresh=True)
        self.assertEqual(a.case_names(), NAMES); self.assertEqual(len(d['references']), 4)
        self.assertEqual(len(d['input_snapshot']), 50)
        self.assertEqual((self.manifest.parent/'donor_manifest.json').read_bytes(), self.donor_manifest.read_bytes())
        cases = [json.loads((self.runs/n/'case.json').read_text()) for n in NAMES]
        self.assertEqual(len({c['dt'] for c in cases}), 1)
        self.assertTrue(all(c['nstep'] == NSTEPS and c['scientific_verdict'] == 'not_assessed' for c in cases))
        for cj, name in zip(cases, NAMES):
            donor = self.donor/(name+'_n110')
            self.assertEqual(cj['donor_case'], name+'_n110')
            self.assertEqual(cj['donor_manifest_sha256'], self.donor_pin)
            for field in a.P.G.NAMES+('time',):
                self.assertEqual((self.runs/name/'ic'/(field+'.dat')).read_bytes(), (donor/'ic'/(field+'.dat')).read_bytes())
        for i in (0, 1):
            self.assertEqual(cases[i]['forcing'], cases[i+2]['forcing'])
            self.assertLess(cases[i]['dt'], min(cases[i]['dt_adv'], cases[i]['dt_reg']))

    def test_common_low_mode_and_fine_only_initial_gates(self):
        a = self.A
        c0, c1 = [json.loads((self.runs/n/'case.json').read_text()) for n in ('cold_N32', 'cold_N64')]
        u0, u1 = [a.load_reference(self.runs/n, c, self.manifest, self.pin) for n, c in zip(('cold_N32', 'cold_N64'), (c0, c1))]
        self.assertTrue(a.compare_initials(u0, u1, c0, c1)['pass_'])
        for ky in (1, 12):
            bad = u1.copy(); bad[4, 0, 0, ky] += 1e-4*c1['A']*c1['B0']
            with self.assertRaises(ValueError): a.compare_initials(u0, bad, c0, c1)

    def test_donor_pin_and_embedded_original_manifest_tamper_rejected(self):
        a = self.A
        with self.assertRaises(ValueError):
            a.generate(self.root/'bad_donor', donor_runs=self.donor,
                       donor_manifest=self.donor_manifest, donor_sha256='0'*64)
        p = self.manifest.parent/'donor_manifest.json'; p.write_bytes(p.read_bytes()+b'\n')
        with self.assertRaises(ValueError): a.read_manifest(self.manifest, self.pin)

    def test_reference_payload_source_binary_and_protocol_pin_fail(self):
        a = self.A
        with self.assertRaises(ValueError): a.read_manifest(self.manifest, '0'*64)
        for target, name in ((a, 'source_hashes'), (a, 'binary_digest')):
            with patch.object(target, name, return_value={} if name == 'source_hashes' else '0'*32):
                with self.assertRaises(ValueError): a.read_manifest(self.manifest, self.pin)
        original = self.manifest.read_bytes()
        pin = self.repin(lambda d: d.update(protocol_sha256='0'*64))
        with self.assertRaises(ValueError): a.read_manifest(self.manifest, pin)
        self.manifest.write_bytes(original)
        desc = next(iter(a.read_manifest(self.manifest, self.pin)['references'].values()))
        p = self.manifest.parent/desc['filename']; data = p.read_bytes()
        p.write_bytes(data[:-1]+bytes([data[-1]^1]))
        with self.assertRaises(ValueError): a.verify_inputs(self.runs, self.manifest, self.pin)

    def test_repinned_new_npy_cannot_replace_original_donor_payload(self):
        a, np = self.A, self.np
        d = a.read_manifest(self.manifest, self.pin)
        key = 'cold_N32'; desc = copy.deepcopy(d['references'][key])
        u = np.load(self.manifest.parent/desc['filename'], allow_pickle=False)
        u[1, 0, 0, 1] += 1e-8
        digest = hashlib.sha256(u.tobytes()).hexdigest()
        path = self.manifest.parent/('array_'+digest+'.npy')
        with path.open('xb') as f: np.save(f, u, allow_pickle=False)
        desc.update(filename=path.name, array_sha256=digest, file_sha256=a.P.sha256(path))
        pin = self.repin(lambda manifest: manifest['references'].update({key: desc}))
        with self.assertRaisesRegex(ValueError, 'donor references'):
            a.read_manifest(self.manifest, pin)

    def test_canonical_metadata_and_input_cannot_be_repinned_away(self):
        a = self.A; path = self.runs/NAMES[0]/'case.json'
        original_case, original_manifest = path.read_bytes(), self.manifest.read_bytes()
        cj = json.loads(path.read_text()); cj['dt'] *= 2; path.write_text(json.dumps(cj))
        pin = self.repin(lambda d: d['input_snapshot'].update({NAMES[0]+'/case.json': a.P.md5(path)}))
        with self.assertRaises(ValueError): a.verify_inputs(self.runs, self.manifest, pin)
        path.write_bytes(original_case); self.manifest.write_bytes(original_manifest)
        gatefile = self.runs/a.GATEFILE; gate = json.loads(gatefile.read_text())
        gate['initial_comparison']['cold']['low_mode_max_abs_scaled'] = 1e-5
        gatefile.write_text(json.dumps(gate, allow_nan=False))
        pin = self.repin(lambda d: d['input_snapshot'].update({a.GATEFILE: a.P.md5(gatefile)}))
        with self.assertRaises(ValueError): a.verify_inputs(self.runs, self.manifest, pin)

    def test_fresh_alias_clock_and_verification_without_regeneration(self):
        a = self.A
        with patch.object(a.P.G6, 'setup', side_effect=AssertionError('no IC regeneration')):
            a.verify_inputs(self.runs, self.manifest, self.pin, fresh=True)
        alias = self.root/'alias'; alias.symlink_to(self.runs, target_is_directory=True)
        with self.assertRaises(ValueError): a.verify_inputs(alias, self.manifest, self.pin)
        path = self.runs/NAMES[0]/'ic/time.dat'; original = path.read_bytes(); path.write_text('# t\n0 1\n')
        with self.assertRaises(ValueError): a.verify_inputs(self.runs, self.manifest, self.pin)
        path.write_bytes(original); (self.runs/NAMES[0]/'exit_status').write_text('incomplete\n')
        with self.assertRaises(ValueError): a.verify_inputs(self.runs, self.manifest, self.pin, fresh=True)

    def test_variable_grid_native_io_and_partial_failure_reporting(self):
        self.fake_outputs(); a = self.A; result = a.analyze(self.runs, self.manifest, self.pin)
        self.assertTrue(result['pass_'], result)
        self.assertEqual(result['scientific_verdict'], 'not_assessed')
        self.assertEqual(len(result['cases']), 4)
        (self.runs/'cold_N64'/'exit_status').write_text('incomplete\n')
        result = a.analyze(self.runs, self.manifest, self.pin)
        self.assertFalse(result['pass_'])
        self.assertFalse(next(c for c in result['cases'] if c['case'] == 'cold_N64')['pass_'])

    def test_variable_n_schema_clock_cfl_and_global_stats_fail(self):
        self.fake_outputs(); a, np = self.A, self.np
        for case in ('cold_N32', 'cold_N64'):
            run = self.runs/case
            for name, col, value in (('budget.dat', 0, 999.), ('cfl.dat', 2, 0.), ('reg.dat', 3, 1.1)):
                p = run/name; raw = p.read_bytes(); table = np.loadtxt(p)
                table[0, col] = value; np.savetxt(p, table, fmt='%.17e')
                self.assertFalse(a.check_run(run, self.manifest, self.pin)['pass_'], case+'/'+name)
                p.write_bytes(raw)
            p = run/'budget.dat'; raw = p.read_bytes(); np.savetxt(p, np.loadtxt(p)[:, :-1])
            self.assertFalse(a.check_run(run, self.manifest, self.pin)['pass_']); p.write_bytes(raw)
            p = run/'calliope.out.std'; raw = p.read_bytes(); p.write_text(p.read_text().replace('calls=9984', 'calls=9983'))
            self.assertFalse(a.check_run(run, self.manifest, self.pin)['pass_']); p.write_bytes(raw)

    def test_nonfinite_restart_and_exclusive_report_preservation(self):
        self.fake_outputs(); a, np = self.A, self.np; run = self.runs/'cold_N64'
        path = run/'restart/sx.dat'; data = np.fromfile(path, dtype='<c16')
        data[0] = complex(float('nan'), 0.); data.tofile(path)
        result = a.check_run(run, self.manifest, self.pin)
        self.assertFalse(result['pass_']); json.dumps(result, allow_nan=False)
        out = run/a.POSTCHECK; a.write_json(out, result)
        with self.assertRaises(ValueError): a.write_json(out, dict(pass_=True))
        self.assertFalse(json.loads(out.read_text())['pass_'])


if __name__ == '__main__':
    if '--stdlib-only' in sys.argv:
        suite = unittest.defaultTestLoader.loadTestsFromTestCase(StdlibSafetyTests)
        raise SystemExit(not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful())
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument('--donor-runs', type=Path)
    parser.add_argument('--donor-manifest', type=Path)
    parser.add_argument('--donor-sha256')
    args, remainder = parser.parse_known_args()
    if any(x is not None for x in (args.donor_runs, args.donor_manifest, args.donor_sha256)):
        configure_donor(args.donor_runs, args.donor_manifest, args.donor_sha256)
    sys.argv = [sys.argv[0], *remainder]
    unittest.main(verbosity=2)
