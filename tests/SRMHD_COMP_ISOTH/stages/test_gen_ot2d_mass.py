#!/usr/bin/env python3
"""Mixed-grid IC/provenance tests; scientific Python runs on TSUBAME only.

Legacy completion uses independent native-format fixture writers, never a
solver, launcher or submission. Only the executable MD5 is substituted.
"""
import copy
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gen_ot2d_mass as M  # noqa: E402
import test_analyze_ot2d_2c_runs as F  # noqa: E402

Q = M.Q


class FormulaTests(unittest.TestCase):
    def test_production_pair_uses_actual_fine_grid_bounds_and_hyper(self):
        a, b = [M.expected_case(n, M.EPS) for n in (128, 256)]
        old = Q.expected_case(128, M.EPS)
        self.assertEqual(M.case_names(), ['sr_e1sqrt5_N128_half', 'sr_e1sqrt5_N256_matched'])
        self.assertEqual((a['m'], a['nstep'], a['targets']), (184, 4416, {'3':2208, '6':4416}))
        self.assertEqual(a['dt'], old['dt']/2)
        for key in ('dt', 'm', 'nstep', 'output_interval', 'targets', 'expected_output_steps'):
            self.assertEqual(a[key], b[key])
        self.assertEqual(a['c_h'], old['c_h'])
        self.assertNotEqual(a['c_h'], b['c_h'])
        bounds = Q.O.bounds(Q.G.Grid(256, 256, 2))
        self.assertEqual(b['dt_adv'], bounds['dt_adv'])
        self.assertEqual(b['dt_reg'], bounds['dt_reg'])
        self.assertLessEqual(b['dt'], min(b['dt_adv'], b['dt_reg']))
        self.assertFalse(a['test_only']); self.assertFalse(b['test_only'])
        couple = M.target_clock_check(old, a)
        self.assertTrue(couple['pass_'])
        for label in ('3', '6'):
            proof = couple['targets'][label]
            self.assertEqual(proof['baseline_native_time'], Q.step_times(old)[old['targets'][label]])
            self.assertEqual(proof['half_native_time'], M.step_times(a)[a['targets'][label]])
            self.assertLessEqual(abs(proof['native_clock_difference']), Q.TOL_TIME_DT*min(old['dt'], a['dt']))
        with self.assertRaisesRegex(ValueError, 'coupled target clocks'):
            M.target_clock_check(old, dict(a, dt=a['dt']*1.01))
        with self.assertRaisesRegex(ValueError, 'coupled target steps'):
            M.target_clock_check(old, dict(a, targets={'3':-1, '6':a['nstep']}))
        for c in (a, b):
            s = M.schedule_check(c)
            self.assertEqual(s['raw_steps'], c['expected_output_steps'])
            self.assertEqual(len(s['raw_steps']), 26)
            self.assertEqual(len(set(s['raw_steps'])), 25)
            self.assertEqual(M.scheduled_times(c)[-1], M.scheduled_times(c)[-2])
            self.assertEqual(M.namelist(c)['box_parameters']['nlx'], c['N'])

    def test_test_pair_and_variant_flags_have_honest_origins(self):
        a, b = [M.expected_case(n, M.EPS) for n in (16, 32)]
        self.assertEqual(M.case_names(16), ['sr_e1sqrt5_N16_half', 'sr_e1sqrt5_N32_matched'])
        self.assertTrue(a['test_only']); self.assertTrue(b['test_only'])
        self.assertIn('copied_baseline_equal', M.generation_gate_names(a))
        self.assertNotIn('independent_generation_equal', M.generation_gate_names(a))
        self.assertIn('independent_generation_equal', M.generation_gate_names(b))
        self.assertEqual(a['protocol_sha256'], M.protocol_hash(16))
        self.assertNotEqual(M.protocol_hash(16), M.protocol_hash(128))

    def test_only_fixed_epsilon_and_permitted_grids(self):
        for N in (True, 0, 64, 512, 128.0):
            with self.assertRaises(ValueError):
                M.expected_case(N, M.EPS)
        for eps in (True, 0, .1, .2, .447, float('nan')):
            with self.assertRaises(ValueError):
                M.expected_case(128, eps)
        for base in (32, 256, True):
            with self.assertRaises(ValueError):
                M.case_names(base)
        with self.assertRaisesRegex(ValueError, 'copied'):
            M.setup(16)


class ReferenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory(prefix='ot2d_mass_generator_')
        cls.root = Path(cls.temp.name)
        cls.old_runs, cls.old_ref = cls.root/'legacy_runs', cls.root/'legacy_ref'
        with patch.object(Q, 'binary_digest', return_value=Q.EXE_MD5):
            _, _, cls.old_manifest, cls.old_pin = Q.generate(cls.old_runs, cls.old_ref, 16)
        cls.baseline = cls.old_runs/Q.case_name(16, M.EPS)
        F.fake_outputs(cls.baseline)
        cls.runs, cls.ref = cls.root/'mass', cls.root/'mass_ref'
        with patch.object(Q, 'binary_digest', return_value=Q.EXE_MD5), \
                patch.object(M, 'binary_digest', return_value=M.EXE_MD5):
            cls.report, cls.paths, cls.manifest, cls.pin = M.generate(
                cls.runs, cls.ref, baseline_run=cls.baseline, baseline_manifest=cls.old_manifest,
                baseline_sha256=cls.old_pin, base_N=16)
        cls.original = {p.relative_to(cls.root).as_posix():p.read_bytes()
                        for p in cls.root.rglob('*') if p.is_file()}

    @classmethod
    def tearDownClass(cls):
        cls.temp.cleanup()

    def tearDown(self):
        for p in list(self.root.rglob('*')):
            if p.is_symlink() or (p.is_file() and p.relative_to(self.root).as_posix() not in self.original):
                p.unlink()
        for name, data in self.original.items():
            p = self.root/name
            if p.is_symlink():
                p.unlink()
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(data)

    def load(self, index=0, pin=None):
        name = M.case_names(16)[index]
        cj = M.expected_case((16, 32)[index], M.EPS)
        return M.load_reference(self.runs/name, cj, self.manifest, pin or self.pin)

    def reseal(self, manifest):
        self.manifest.write_text(json.dumps(manifest, indent=1)+'\n')
        return M.sha256(self.manifest)

    def generate_fresh(self, name, **kw):
        return M.generate(self.root/(name+'_runs'), self.root/(name+'_ref'), baseline_run=self.baseline,
                          baseline_manifest=self.old_manifest, baseline_sha256=self.old_pin, base_N=16, **kw)

    def test_copy_fine_generation_snapshot_and_runtime_never_regenerates(self):
        d = M.read_reference_manifest(self.manifest, self.pin)
        self.assertEqual(d['base_N'], 16)
        self.assertEqual(len(d['cases']), 2)
        self.assertEqual(len(d['input_snapshot']), 26)
        self.assertEqual(len(list(self.ref.glob('*.npy'))), 2)
        self.assertTrue(self.report['test_only'])
        self.assertTrue(self.report['target_clock_check']['pass_'])
        self.assertEqual(self.report['target_clock_check'], d['target_clock_check'])
        self.assertEqual(M.file_snapshot(self.baseline), d['baseline']['file_snapshot'])
        a, b = [json.loads((p/'case.json').read_text()) for p in self.paths]
        self.assertTrue(a['gates']['copied_baseline_equal'])
        self.assertFalse(a['gates']['independent_generation_equal'])
        self.assertFalse(b['gates']['copied_baseline_equal'])
        self.assertTrue(b['gates']['independent_generation_equal'])
        old = json.loads((self.baseline/'case.json').read_text())
        self.assertEqual(a['initial']['initial_cons'][2], old['initial']['initial_cons'][2])
        self.assertEqual(a['initial']['initial_cons'][1], a['dt'])
        for p in (self.baseline/'ic').iterdir():
            self.assertEqual((self.paths[0]/'ic'/p.name).read_bytes(), p.read_bytes())
        with patch.object(M, 'setup', side_effect=AssertionError('runtime regeneration forbidden')), \
                patch.object(Q, 'setup', side_effect=AssertionError('legacy runtime regeneration forbidden')), \
                patch.object(M, 'binary_digest', return_value=M.EXE_MD5):
            self.assertEqual(M.verify_inputs(self.runs, self.manifest, self.pin, fresh=True)['base_N'], 16)
            self.assertTrue(self.load(0)[2]['bit_equal'])
            self.assertTrue(self.load(1)[2]['bit_equal'])
            self.assertEqual(M.baseline_reference(self.manifest, self.pin),
                             (self.baseline, self.old_manifest, self.old_pin))

    def test_runtime_root_reports_are_allowed_but_case_extra_dirs_are_not(self):
        (self.runs/'summary_mass.json').write_text('{}\n')
        with patch.object(M, 'binary_digest', return_value=M.EXE_MD5):
            M.verify_inputs(self.runs, self.manifest, self.pin)
            (self.runs/'extra_case').mkdir()
            try:
                with self.assertRaisesRegex(ValueError, 'matrix'):
                    M.verify_inputs(self.runs, self.manifest, self.pin)
            finally:
                (self.runs/'extra_case').rmdir()

    def test_external_pin_and_manifest_alias_are_rejected(self):
        for pin in (None, 'bad', '0'*64):
            with self.assertRaises(ValueError):
                M.read_reference_manifest(self.manifest, pin)
        alias = self.root/'manifest_alias'
        alias.symlink_to(self.manifest)
        with self.assertRaises(ValueError):
            M.read_reference_manifest(alias, self.pin)

    def test_full_baseline_output_change_or_addition_rejected(self):
        p = self.baseline/'budget.dat'
        p.write_bytes(p.read_bytes()+b'\n')
        with self.assertRaisesRegex(ValueError, 'baseline full-file'):
            self.load()
        p.write_bytes(self.original[p.relative_to(self.root).as_posix()])
        extra = self.baseline/'new_unpinned_result'
        extra.write_text('unbound output')
        with self.assertRaisesRegex(ValueError, 'baseline full-file'):
            M.baseline_reference(self.manifest, self.pin)

    def test_legacy_external_pin_and_frozen_array_remain_bound(self):
        d = M.read_reference_manifest(self.manifest, self.pin)
        d['baseline']['reference_sha256'] = '0'*64
        with self.assertRaises(ValueError):
            self.load(pin=self.reseal(d))
        self.manifest.write_bytes(self.original['mass_ref/manifest.json'])
        old = Q.read_reference_manifest(self.old_manifest, self.old_pin)
        file = self.old_ref/old['cases'][self.baseline.name]['reference']['filename']
        file.write_bytes(file.read_bytes()+b'changed')
        with self.assertRaisesRegex(ValueError, 'baseline old reference array'):
            self.load()

    def test_test_grid_not_production_existing_output_and_freshness(self):
        with patch.object(M, 'binary_digest', return_value=M.EXE_MD5):
            with self.assertRaises(ValueError):
                M.verify_inputs(self.runs, self.manifest, self.pin, production=True)
            with self.assertRaises(ValueError):
                M.generate(self.runs, self.root/'newref', baseline_run=self.baseline,
                           baseline_manifest=self.old_manifest, baseline_sha256=self.old_pin, base_N=16)
            (self.paths[0]/'postcheck_mass.json').write_text('{}')
            with self.assertRaisesRegex(ValueError, 'fresh'):
                M.verify_inputs(self.runs, self.manifest, self.pin, fresh=True)
        self.assertEqual(self.manifest.read_bytes(), self.original['mass_ref/manifest.json'])

    def test_coarse_reference_byte_change_even_with_resealed_input_rejected(self):
        d = M.read_reference_manifest(self.manifest, self.pin)
        name = M.case_names(16)[0]
        file = self.runs/name/'ic/lnD.dat'
        raw = np.frombuffer(file.read_bytes(), dtype='<c16').copy()
        raw[0] = complex(np.nextafter(raw[0].real, np.inf), raw[0].imag)
        file.write_bytes(raw.tobytes())
        d['input_snapshot'][name+'/ic/lnD.dat'] = M.md5(file)
        with self.assertRaisesRegex(ValueError, 'bytewise'):
            self.load(pin=self.reseal(d))

    def test_corrupt_reference_descriptors_and_case_scalars_reject(self):
        original = M.read_reference_manifest(self.manifest, self.pin)
        name = M.case_names(16)[1]
        for key, value in (('N', 128), ('dt', .123), ('role', 'baseline')):
            d = copy.deepcopy(original)
            d['cases'][name]['canonical'][key] = value
            with self.assertRaises(ValueError):
                M.read_reference_manifest(self.manifest, self.reseal(d))
        for key, value in (('shape', [7, 16, 2, 9]), ('dtype', '<c8'), ('filename', '../escape.npy')):
            d = copy.deepcopy(original)
            d['cases'][name]['reference'][key] = value
            with self.assertRaises(ValueError):
                M.read_reference_manifest(self.manifest, self.reseal(d))

    def test_fine_generation_independent_difference_rejects_before_output(self):
        real_setup, calls = M.setup, []
        def altered_second(N, eps):
            calls.append(N)
            g, m, u, initial = real_setup(N, eps)
            if len(calls) == 2:
                u = u.copy()
                u[0, 0, 0, 0] = complex(np.nextafter(u[0, 0, 0, 0].real, np.inf), u[0, 0, 0, 0].imag)
            return g, m, u, initial
        with patch.object(Q, 'binary_digest', return_value=Q.EXE_MD5), \
                patch.object(M, 'binary_digest', return_value=M.EXE_MD5), \
                patch.object(M, 'setup', side_effect=altered_second):
            with self.assertRaisesRegex(ValueError, 'independently'):
                self.generate_fresh('independent_bad')
        self.assertEqual(calls, [32, 32])
        self.assertFalse((self.root/'independent_bad_runs').exists())
        self.assertFalse((self.root/'independent_bad_ref').exists())

    def test_unfinished_baseline_and_changed_binary_reject_before_output(self):
        (self.baseline/'exit_status').write_text('exit 1\n')
        with patch.object(Q, 'binary_digest', return_value=Q.EXE_MD5), \
                patch.object(M, 'binary_digest', return_value=M.EXE_MD5):
            with self.assertRaisesRegex(ValueError, 'verified completed'):
                self.generate_fresh('unfinished')
        self.assertFalse((self.root/'unfinished_runs').exists())
        with patch.object(M, 'binary_digest', return_value=None):
            with self.assertRaisesRegex(ValueError, 'binary'):
                self.generate_fresh('no_binary')
        self.assertFalse((self.root/'no_binary_runs').exists())

    def test_baseline_alias_and_legacy_stage_destinations_rejected(self):
        alias = self.root/'baseline_alias'
        alias.symlink_to(self.baseline, target_is_directory=True)
        with self.assertRaises(ValueError):
            M.file_snapshot(alias)
        destinations = (Q.ROOT/'tests/SRMHD_COMP_ISOTH/runs/ot2d/early2b/new_forbidden',
                        Q.ROOT/'tests/SRMHD_COMP_ISOTH/runs/ot2d/pilot2c_20261208_reference/new_forbidden',
                        Q.ROOT/'check_ot2d_audit/new_forbidden',
                        self.old_runs/'new_forbidden', self.old_ref/'new_forbidden')
        for destination in destinations:
            for output, reference in ((destination, self.root/'unused_ref'),
                                      (self.root/'unused_runs', destination)):
                with self.subTest(destination=str(destination), reference=reference == destination), \
                        self.assertRaises(ValueError):
                    M.generate(output, reference, baseline_run=self.baseline,
                               baseline_manifest=self.old_manifest, baseline_sha256=self.old_pin, base_N=16)
                self.assertFalse(destination.exists())


if __name__ == '__main__':
    unittest.main(verbosity=2)
