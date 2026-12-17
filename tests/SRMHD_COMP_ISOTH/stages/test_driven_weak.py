#!/usr/bin/env python3
"""Weak-control workflow tests. Scientific tests run only on TSUBAME.

--stdlib-only never imports NumPy or a scientific module. Integration tests
require all seven explicit real context arguments; missing data fails rather
than skipping, and the production protocol/pins are never weakened for tests.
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
CASE = 'cold_N64_chi0p01'
NSTEPS = 3328
CONTEXTS = None
CONTEXT_ARGUMENTS = ('donor_runs', 'donor_manifest', 'donor_sha256', 'strong_runs',
                     'strong_manifest', 'strong_summary', 'endpoint_report')


def configure_contexts(donor_runs, donor_manifest, donor_sha256, strong_runs,
                       strong_manifest, strong_summary, endpoint_report):
    """Configure the test module only; all original data remain read-only."""
    global CONTEXTS
    values = dict(zip(CONTEXT_ARGUMENTS, (donor_runs, donor_manifest, donor_sha256,
                  strong_runs, strong_manifest, strong_summary, endpoint_report)))
    if not all(values.values()) or not isinstance(donor_sha256, str) or len(donor_sha256) != 64 \
            or any(c not in '0123456789abcdef' for c in donor_sha256):
        raise ValueError('all seven real context arguments and a SHA256 donor pin are required')
    CONTEXTS = {k:(v if k == 'donor_sha256' else Path(v)) for k, v in values.items()}


class StdlibSafetyTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(dir=str(Path(tempfile.gettempdir()).resolve()))
        self.addCleanup(self.tmp.cleanup); self.root = Path(self.tmp.name)
        tree = ast.parse((HERE/'gen_driven_perf.py').read_text())
        ns = dict(Path=Path, PurePosixPath=PurePosixPath, os=os)
        funcs = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in ('_no_alias', 'safe')]
        exec(compile(ast.Module(body=funcs, type_ignores=[]), '<actual-path-guards>', 'exec'), ns)
        tree = ast.parse((HERE/'driven_weak.py').read_text())
        literal = next(ast.literal_eval(n.value) for n in tree.body if isinstance(n, ast.Assign)
                       and any(isinstance(t, ast.Name) and t.id == '_PROTOCOL_JSON' for t in n.targets))
        self.ns = dict(Path=Path, json=json, hashlib=hashlib, ROOT=self.root,
                       P=SimpleNamespace(_no_alias=ns['_no_alias'], safe=ns['safe']),
                       _PROTOCOL_JSON=literal, PROTOCOL=json.loads(literal))
        names = {'protocol_definition', 'protocol_hash', 'case_names', 'safe', '_new_tree', 'write_json'}
        funcs = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in names]
        self.assertEqual({n.name for n in funcs}, names)
        exec(compile(ast.Module(body=funcs, type_ignores=[]), '<actual-weak-guards>', 'exec'), self.ns)

    def test_protocol_fresh_copy_hash_and_mutation_guard(self):
        definition = self.ns['protocol_definition']; p = definition()
        self.assertEqual(p['case_order'], [CASE]); self.assertEqual(p['nstep'], NSTEPS)
        self.assertEqual(p['chi'], .01); self.assertEqual(p['scientific_verdict'], 'not_assessed')
        self.assertFalse(p['independent_realizations'])
        self.assertEqual(self.ns['protocol_hash'](), hashlib.sha256(
            json.dumps(p, sort_keys=True, separators=(',', ':')).encode()).hexdigest())
        p['case_order'].clear(); self.assertEqual(self.ns['case_names'](), [CASE])
        self.ns['PROTOCOL']['chi'] = .03
        with self.assertRaises(ValueError): definition()

    def test_exclusive_failure_report_and_nonfinite_rejection(self):
        out = self.root/'summary.json'; write = self.ns['write_json']
        write(out, dict(pass_=False))
        with self.assertRaises(ValueError): write(out, dict(pass_=True))
        self.assertFalse(json.loads(out.read_text())['pass_'])
        with self.assertRaises(ValueError): write(self.root/'nan.json', dict(value=float('nan')))
        self.assertFalse((self.root/'nan.json').exists())

    def test_traversal_and_symbolic_parent_rejected(self):
        data = self.root/'data'; data.mkdir(); (data/'input').write_text('original')
        self.assertEqual(self.ns['safe'](data, 'input').read_text(), 'original')
        with self.assertRaises(ValueError): self.ns['safe'](data, '../outside')
        alias = self.root/'alias'; alias.symlink_to(data, target_is_directory=True)
        with self.assertRaises(ValueError): self.ns['safe'](alias, 'input')
        with self.assertRaises(ValueError): self.ns['write_json'](alias/'new', {})
        self.assertFalse((data/'new').exists())

    def test_old_trees_and_outside_workspace_are_protected(self):
        new = self.ns['_new_tree']
        for rel in ('src', 'tasks', 'check_old', 'tests/SRMHD_COMP_ISOTH/runs/old'):
            path = self.root/rel; path.mkdir(parents=True, exist_ok=True)
            (path/'sentinel').write_text('original')
            with self.assertRaises(ValueError): new(path/'replacement')
            self.assertEqual((path/'sentinel').read_text(), 'original')
        outside = self.root.parent/(self.root.name+'_outside')
        with self.assertRaises(ValueError): new(outside)
        self.assertFalse(outside.exists())
        target = self.root/'tests/SRMHD_COMP_ISOTH/runs/fresh'
        self.assertEqual(new(target), target); self.assertFalse(target.exists())


class AnalyticPhysicsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(HERE)); cls.A = importlib.import_module('driven_weak')
        cls.np = importlib.import_module('numpy')

    def fixture(self):
        np = self.np; cj = copy.deepcopy(self.A.expected_case(CASE))
        cj.update(dt=.125, T_A=104., volume=1., B0=2., theta=1., h=5.)
        i = np.arange(NSTEPS+1); alt = i % 2; cons = np.zeros((NSTEPS+1, 27))
        cons[:, 0], cons[:, 1] = .125*i, .125
        cons[:, 2], cons[:, 7] = 10.+.0625*i, 100.+1.25*i
        cons[:, 3] = (cons[:, 2]-10.)/10.
        cons[:, 12], cons[:, 13] = 2.+6.*alt, 1.+2.*alt
        cons[:, 14] = 5.*(2.+6.*alt)*cons[:, 13]
        cons[:, 15], cons[:, 16] = .01+.08*alt, .04+.12*alt
        cons[:, 17:21], cons[:, 21], cons[:, 22] = 1., 1.1+.5*alt, .3+.3*alt
        cj['initial'] = dict(M0=10., E0=100., initial_cons=list(cons[0]))
        cj['initial_cons'] = list(cons[0])
        budget = np.zeros((NSTEPS, 27)); budget[:, 0], budget[:, 1] = .125*np.arange(NSTEPS), .125
        budget[:, 2:6], budget[:, 6:12] = (.5, 1., -.25, -.25), (10., 4.75, 2., 2.75, -1., 6.25)
        budget[:, 18], budget[:, 19] = cons[:-1, 7], cons[1:, 7]
        budget[:, 20:24], budget[:, 24:27] = (-.5, .1, 7., 3.), (1., -2., 3.)
        reg = np.zeros((NSTEPS, 6)); reg[:, 0], reg[:, 1], reg[:, 2] = .125*np.arange(NSTEPS), .125, 1.
        return cons, budget, reg, cj

    def test_fixed_windows_rms_not_mean_and_sigma_not_ratio_of_means(self):
        rows = self.A.window_report(*self.fixture())
        self.assertEqual([(r['name'], r['start_step'], r['end_step']) for r in rows],
                         [('2_3TA', 1664, 2496), ('3_4TA', 2496, 3328), ('2_4TA', 1664, 3328), ('0_4TA', 0, 3328)])
        for r in rows:
            self.assertAlmostEqual(r['state']['Aeff'], math.sqrt(2.5), places=13)
            self.assertNotAlmostEqual(r['state']['Aeff'], 1.5, places=4)
            self.assertAlmostEqual(r['state']['veff'], math.sqrt(.05), places=13)
            self.assertAlmostEqual(r['state']['Ms'], .5, places=13)
            self.assertAlmostEqual(r['state']['sigma_b_mean'], 5., places=13)
            self.assertNotAlmostEqual(r['state']['sigma_b_mean'], 6.5, places=4)

    def test_signed_rates_exclude_endpoint_energies_and_no_double_reg(self):
        signed = self.A.window_report(*self.fixture())[0]['signed']
        self.assertEqual(signed['rate_columns_one_based'], list(range(3, 19))+list(range(21, 28)))
        self.assertEqual(len(signed['rate_integrals']), 23)
        for key, expected in dict(heat=208., force_direct=728., force_work=312., RJD=-52.,
                                  hyper=-104., pure_alias=26., time_residual=650., energy_change=1040.).items():
            self.assertAlmostEqual(signed['energy'][key], expected, places=10, msg=key)
        mass = signed['mass']
        for key, expected in dict(N_inclusive=104., N_without_RJD=93.6, direct_RJD=10.4,
                                  hyper=-26., time_residual=-26., change=52.).items():
            self.assertAlmostEqual(mass[key], expected, places=10, msg=key)
        self.assertAlmostEqual(sum(mass[k] for k in ('N_without_RJD', 'direct_RJD', 'hyper', 'time_residual')), 52.)

    def test_half_open_rates_closed_extrema_and_bad_domains(self):
        cons, budget, reg, cj = self.fixture(); budget[:, 8] = 0.
        budget[1663, 8], budget[1664, 8], budget[2496, 8], budget[3327, 8] = 800., 8., 16., 32.
        cons[2496, 17], cons[3328, 17] = .01, .005
        rows = self.A.window_report(cons, budget, reg, cj)
        self.assertEqual([r['signed']['energy']['heat'] for r in rows], [1., 6., 7., 107.])
        self.assertEqual([r['state']['rho_min'] for r in rows], [.01, .005, .005, .005])
        bad = cons.copy(); bad[1700, 15] = -1e-8
        with self.assertRaises(ValueError): self.A.window_report(bad, budget, reg, cj)
        bad = budget.copy(); bad[1700, 22] = float('nan')
        with self.assertRaises(ValueError): self.A.window_report(cons, bad, reg, cj)

    def test_distribution_linear_quantiles_and_strict_threshold_ties(self):
        np = self.np
        r = self.A.endpoint_distributions(np.array([.01, .01, .1, 1.]).reshape(2, 1, 2),
                                          np.array([1., 1.5, 1.5, 2.]).reshape(2, 1, 2))
        self.assertEqual(len(r['probabilities']), 11); self.assertEqual(r['quantile_method'], 'linear')
        self.assertAlmostEqual(r['rho']['quantiles'][r['probabilities'].index(.5)], .055)
        self.assertAlmostEqual(r['rho']['quantiles'][r['probabilities'].index(.9)], .73)
        self.assertEqual(r['rho']['volume_fractions_below'], {'0.01': 0., '0.1': .5})
        self.assertEqual(r['rho']['volume_counts_below'], {'0.01': 0, '0.1': 2})
        self.assertEqual(r['rho']['volume_percentages_below'], {'0.01': 0., '0.1': 50.})
        self.assertEqual(r['W']['volume_fractions_above'], {'1.5': .25, '2.0': 0.})
        self.assertEqual(r['W']['volume_counts_above'], {'1.5': 1, '2.0': 0})
        self.assertEqual(r['W']['volume_percentages_above'], {'1.5': 25., '2.0': 0.})

    def test_uniform_distribution_bounds_and_input_permutation(self):
        np = self.np; rho = np.array([.2, .4, .1, .3]); W = np.array([1., 1.4, 1.2, 1.1])
        a = self.A.endpoint_distributions(rho, W)
        b = self.A.endpoint_distributions(rho[::-1], W[::-1])
        self.assertEqual(a, b)
        uniform = self.A.endpoint_distributions(np.ones((2, 2, 2)), np.ones((2, 2, 2)))
        for field in ('rho', 'W'):
            self.assertEqual(uniform[field]['sample_count'], 8)
            self.assertEqual(uniform[field]['quantiles'], [1.]*11)
            self.assertEqual(uniform[field]['minimum'], 1.)

    def test_distribution_invalid_shape_empty_nonfinite_and_physics_domains(self):
        np = self.np
        for rho, W in ((np.ones(2), np.ones(3)), (np.array([]), np.array([])),
                       (np.array([0., 1.]), np.ones(2)), (np.ones(2), np.array([.9, 1.])),
                       (np.array([np.nan]), np.ones(1)), (np.ones(1), np.array([np.inf]))):
            with self.assertRaises(ValueError): self.A.endpoint_distributions(rho, W)

    def test_pure_comparison_signed_difference_and_zero_denominator(self):
        rows = self.A.window_report(*self.fixture()); d = self.A.endpoint_distributions(self.np.ones(4), self.np.ones(4))
        weak = dict(pass_=True, windows=copy.deepcopy(rows), endpoint_distributions=d)
        strong_case = dict(case='cold_N64', pass_=True, windows=copy.deepcopy(rows))
        final = dict(rho_min=.5, W_max=1.2, vrms=.2, urms=.21, sigma_b=10.,
                     mass_drift_over_M0=-.01, energy_change_over_EdB0=.1, scope='synthetic')
        for case in (weak, strong_case):
            case.update(final_state=copy.deepcopy(final), final_Aeff=.1,
                        stats=dict(reg_on=True, calls=9984, active_calls=0, invalid_calls=0, max_nu_ratio=0.))
        weak['stats'].update(active_calls=10, max_nu_ratio=.1)
        strong = dict(pass_=True, cases=[strong_case])
        endpoint = dict(cases={'cold_N64': {'final': {'distributions': copy.deepcopy(d)}}})
        weak['windows'][0]['state']['Aeff'] = 2.; strong_case['windows'][0]['state']['Aeff'] = 0.
        original = copy.deepcopy((strong, endpoint))
        report = self.A.compare_reports(weak, strong, endpoint)
        pair = report['windows'][0]['state']['Aeff']
        self.assertEqual(pair, dict(weak=2., strong=0., delta_weak_minus_strong=2., ratio_weak_over_strong=None))
        self.assertTrue(report['strong_original_decision']); self.assertEqual((strong, endpoint), original)
        self.assertEqual(report['classification'], 'reported_only'); json.dumps(report, allow_nan=False)
        self.assertEqual(report['all_stage_stats']['active_calls']['delta_weak_minus_strong'], 10.)
        self.assertIsNone(report['all_stage_stats']['active_calls']['ratio_weak_over_strong'])
        self.assertEqual(report['all_stage_stats']['reg_on'], dict(weak=True, strong=True))
        self.assertEqual(report['final_state']['mass_drift_over_M0']['delta_weak_minus_strong'], 0.)
        weak['endpoint_distributions']['rho']['quantiles'][0] = float('nan')
        with self.assertRaises(ValueError): self.A.compare_reports(weak, strong, endpoint)


class ScientificWorkflowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(HERE)); cls.A = importlib.import_module('driven_weak')
        cls.np = importlib.import_module('numpy'); a = cls.A
        if CONTEXTS is None:
            raise RuntimeError('real donor/strong/endpoint contexts required; use seven CLI context arguments or configure_contexts()')
        cls.contexts = dict(CONTEXTS)
        for name, path in cls.contexts.items():
            if name == 'donor_sha256': continue
            if not (path.is_dir() if name.endswith('_runs') else path.is_file()):
                raise RuntimeError('real context data unavailable: '+name+'; integration tests are not skipped')
        cls.tmp = tempfile.TemporaryDirectory(dir=str(Path(tempfile.gettempdir()).resolve()))
        cls.addClassCleanup(cls.tmp.cleanup); cls.root = Path(cls.tmp.name)
        sources = a.source_hashes()
        for name, kwargs in [('source_hashes', dict(return_value=sources)), ('ROOT', dict(new=cls.root)),
                             ('binary_digest', dict(return_value=a.EXE_MD5))]:
            patcher = patch.object(a, name, **kwargs); patcher.start(); cls.addClassCleanup(patcher.stop)
        (cls.root/'bin').mkdir(); exe = cls.root/a.EXE
        exe.write_text('#!/bin/bash\nexit 99\n'); exe.chmod(0o700)
        cls.runs = cls.root/'weak'
        with patch.object(a.P.G6, 'setup', side_effect=AssertionError('new generator must copy donor')):
            _, _, cls.manifest, cls.pin = a.generate(cls.runs, cls.root/'reference', **cls.contexts)
        cls.original = {p.relative_to(cls.root).as_posix():p.read_bytes() for p in cls.root.rglob('*') if p.is_file()}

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
        a, np = self.A, self.np; run = self.runs/CASE; cj = json.loads((run/'case.json').read_text())
        dt = cj['dt']; u = a.load_reference(run, cj, self.manifest, self.pin); g = a.P.G.Grid(64, 64, 64)
        m = a.P.S3.Map(g, cj['theta']); u = m.filter_state(u); mo = m.monitors(m.prim(u))
        cons = np.asarray([m.cons_row(i*dt, dt, mo, mo['M']) for i in range(NSTEPS+1)])
        budget = np.zeros((NSTEPS, 27)); budget[:, 0], budget[:, 1] = np.arange(NSTEPS)*dt, dt
        budget[:, 18:20] = mo['E']
        cfl = np.asarray([[i*dt, dt, cj['dt_adv'], mo['W_max'], mo['v_max'], 0., 0.] for i in range(NSTEPS)])
        reg = np.asarray([[i*dt, dt, cj['dt_reg'], 0., 0., 0.] for i in range(NSTEPS)])
        for name, array in (('conservation.dat', cons), ('budget.dat', budget), ('cfl.dat', cfl), ('reg.dat', reg)):
            np.savetxt(run/name, array, fmt='%.17e')
        a.P.G.write_restart(str(run/'restart'), g, u[0], tuple(u[1:4]), tuple(u[4:]), tt=NSTEPS*dt, tsc=NSTEPS*dt)
        (run/'calliope.out.std').write_text(' forcing: nk_stir = 25 modes per field, stir_seed = 314159\n'+
            f' # of steps advanced {NSTEPS}\n SRMHD_COMP_ISOTH reg_stage_stats: reg_on=T calls=9984 active_calls=0 invalid_calls=0 max_nu_ratio=0.0\n'+
            f' SRMHD_COMP_ISOTH {a.K.RANK_HEADER}\n   step (solve) 1.0 2.0 100.0 %\n')
        (run/'exit_status').write_text('exit 0\n'); (run/'calliope_run.in').write_bytes((run/'calliope.in').read_bytes())

    def test_one_case_self_contained_context_and_copied_ic(self):
        a = self.A; d = a.verify_inputs(self.runs, self.manifest, self.pin, fresh=True)
        self.assertEqual(a.case_names(), [CASE]); self.assertEqual(len(list(self.manifest.parent.iterdir())), 11)
        self.assertEqual(d['reference']['shape'], [7, 64, 64, 33]); self.assertEqual(len(d['input_snapshot']), 14)
        cj = json.loads((self.runs/CASE/'case.json').read_text())
        self.assertEqual(cj['N'], 64); self.assertEqual(cj['nstep'], NSTEPS); self.assertEqual(cj['forcing']['chi'], .01)
        strong_case = json.loads((self.contexts['strong_runs']/'cold_N64'/'case.json').read_text())
        self.assertEqual(cj['dt'], strong_case['dt']); self.assertEqual(cj['forcing']['stir_seed'], strong_case['forcing']['stir_seed'])
        self.assertAlmostEqual(cj['forcing']['amplitude']/strong_case['forcing']['amplitude'], 1./3., places=14)
        for field in a.P.G.NAMES+('time',):
            self.assertEqual((self.runs/CASE/'ic'/(field+'.dat')).read_bytes(),
                             (self.contexts['donor_runs']/'cold_N64_n110'/'ic'/(field+'.dat')).read_bytes())
        self.assertEqual(a.protocol_definition()['scientific_verdict'], 'not_assessed')

    def test_each_copied_context_json_tamper_rejected_even_if_new_pin(self):
        a = self.A
        original_manifest = self.manifest.read_bytes()
        # These fixed names are part of the dedicated self-contained ref API.
        for name in ('donor_manifest.json', 'strong_manifest.json', 'strong_summary.json', 'strong_case.json', 'endpoint_report.json'):
            path = self.manifest.parent/name; original = path.read_bytes(); path.write_bytes(original+b'\n')
            pin = self.repin(lambda d: d['contexts'].update({name.removesuffix('.json'): a.P.sha256(path)}))
            with self.assertRaises(ValueError, msg=name): a.read_manifest(self.manifest, pin)
            path.write_bytes(original); self.manifest.write_bytes(original_manifest)

    def test_source_binary_protocol_and_npy_payload_tamper_fail(self):
        a = self.A
        with self.assertRaises(ValueError): a.read_manifest(self.manifest, '0'*64)
        for name, value in (('source_hashes', {}), ('binary_digest', '0'*32)):
            with patch.object(a, name, return_value=value):
                with self.assertRaises(ValueError): a.read_manifest(self.manifest, self.pin)
        original = self.manifest.read_bytes(); pin = self.repin(lambda d: d.update(protocol_sha256='0'*64))
        with self.assertRaises(ValueError): a.read_manifest(self.manifest, pin)
        self.manifest.write_bytes(original)
        desc = a.read_manifest(self.manifest, self.pin)['reference']
        path = self.manifest.parent/desc['filename']; data = path.read_bytes(); path.write_bytes(data[:-1]+bytes([data[-1]^1]))
        with self.assertRaises(ValueError): a.verify_inputs(self.runs, self.manifest, self.pin)

    def test_copied_strong_tables_remain_bound_to_original_observed_hashes(self):
        a = self.A
        for name in ('conservation.dat', 'budget.dat', 'cfl.dat', 'reg.dat'):
            path = self.manifest.parent/('strong_'+name); data = path.read_bytes()
            path.write_bytes(data[:-1]+bytes([data[-1]^1]))
            with self.assertRaises(ValueError, msg=name): a.read_manifest(self.manifest, self.pin)
            path.write_bytes(data)

    def test_canonical_weak_amplitude_cannot_be_repinned_as_strong(self):
        a = self.A; path = self.runs/CASE/'case.json'; cj = json.loads(path.read_text())
        cj['forcing']['chi'] = .03; path.write_text(json.dumps(cj))
        pin = self.repin(lambda d: d['input_snapshot'].update({CASE+'/case.json': a.P.md5(path)}))
        with self.assertRaises(ValueError): a.verify_inputs(self.runs, self.manifest, pin)

    def test_fresh_alias_clock_and_verification_without_regeneration(self):
        a = self.A
        with patch.object(a.P.G6, 'setup', side_effect=AssertionError('verification may not regenerate')):
            a.verify_inputs(self.runs, self.manifest, self.pin, fresh=True)
        alias = self.root/'alias'; alias.symlink_to(self.runs, target_is_directory=True)
        with self.assertRaises(ValueError): a.verify_inputs(alias, self.manifest, self.pin)
        path = self.runs/CASE/'ic/time.dat'; original = path.read_bytes(); path.write_text('# t\n0 1\n')
        with self.assertRaises(ValueError): a.verify_inputs(self.runs, self.manifest, self.pin)
        path.write_bytes(original); (self.runs/CASE/'exit_status').write_text('incomplete\n')
        with self.assertRaises(ValueError): a.verify_inputs(self.runs, self.manifest, self.pin, fresh=True)

    def test_native_shaped_io_distribution_and_preserved_partial_report(self):
        self.fake_outputs(); a = self.A; result = a.analyze(self.runs, self.manifest, self.pin)
        self.assertTrue(result['pass_'], result); self.assertEqual(result['scientific_verdict'], 'not_assessed')
        post = a.check_run(self.runs/CASE, self.manifest, self.pin)
        self.assertTrue(post['pass_'], post); self.assertEqual(post['endpoint_distributions']['rho']['sample_count'], 64**3)
        (self.runs/CASE/'exit_status').write_text('incomplete\n')
        result = a.analyze(self.runs, self.manifest, self.pin); self.assertFalse(result['pass_'])
        out = self.runs/a.SUMMARY; a.write_json(out, result)
        with self.assertRaises(ValueError): a.write_json(out, dict(pass_=True))
        self.assertFalse(json.loads(out.read_text())['pass_'])

    def test_table_clocks_schemas_cfl_and_stage_statistics_fail(self):
        self.fake_outputs(); a, np = self.A, self.np; run = self.runs/CASE
        for name, col, value in (('budget.dat', 0, 999.), ('cfl.dat', 2, 0.), ('reg.dat', 3, 1.1)):
            path = run/name; original = path.read_bytes(); data = np.loadtxt(path); data[0, col] = value
            np.savetxt(path, data, fmt='%.17e'); self.assertFalse(a.check_run(run, self.manifest, self.pin)['pass_'], name)
            path.write_bytes(original)
        path = run/'budget.dat'; original = path.read_bytes(); np.savetxt(path, np.loadtxt(path)[:, :-1])
        self.assertFalse(a.check_run(run, self.manifest, self.pin)['pass_']); path.write_bytes(original)
        path = run/'calliope.out.std'; path.write_text(path.read_text().replace('calls=9984', 'calls=9983'))
        self.assertFalse(a.check_run(run, self.manifest, self.pin)['pass_'])

    def test_nonfinite_restart_fails_without_replacing_original_decision(self):
        self.fake_outputs(); a, np = self.A, self.np; run = self.runs/CASE
        path = run/'restart/sx.dat'; data = np.fromfile(path, dtype='<c16'); data[0] = complex(float('nan'), 0.); data.tofile(path)
        result = a.check_run(run, self.manifest, self.pin); self.assertFalse(result['pass_']); json.dumps(result, allow_nan=False)
        out = run/a.POSTCHECK; a.write_json(out, result)
        with self.assertRaises(ValueError): a.write_json(out, dict(pass_=True))
        self.assertFalse(json.loads(out.read_text())['pass_'])


if __name__ == '__main__':
    if '--stdlib-only' in sys.argv:
        suite = unittest.defaultTestLoader.loadTestsFromTestCase(StdlibSafetyTests)
        raise SystemExit(not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful())
    parser = argparse.ArgumentParser(add_help=False)
    for name in CONTEXT_ARGUMENTS:
        parser.add_argument('--'+name.replace('_', '-'), type=str if name == 'donor_sha256' else Path)
    args, rest = parser.parse_known_args()
    if any(getattr(args, name) is not None for name in CONTEXT_ARGUMENTS):
        configure_contexts(**{name:getattr(args, name) for name in CONTEXT_ARGUMENTS})
    sys.argv = [sys.argv[0], *rest]
    unittest.main(verbosity=2)
