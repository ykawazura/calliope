#!/usr/bin/env python3
"""Fixed driven cost-pilot input tests; scientific execution is TSUBAME-only."""
import copy
import hashlib
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import gen_driven_perf as Q  # noqa: E402

NAMES = ['cold_N64_n10', 'cold_N64_n110', 'hot_N64_n10', 'hot_N64_n110',
         'cold_N32_n10', 'cold_N32_n110', 'hot_N32_n10', 'hot_N32_n110']


class GeneratorTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory(dir=str(Path(tempfile.gettempdir()).resolve()))
        cls.root = Path(cls.tmp.name)
        cls.root_patch = patch.object(Q, 'ROOT', cls.root)
        cls.root_patch.start()
        cls.binary_patch = patch.object(Q, 'binary_digest', return_value=Q.EXE_MD5)
        cls.binary_patch.start()
        cls.legacy = cls.root/'tests/SRMHD_COMP_ISOTH/runs/legacy'
        cls.legacy.mkdir(parents=True)
        (cls.legacy/'unchanged').write_bytes(b'old-data-sentinel\n')
        cls.runs = cls.root/'pilot'
        cls.ref = cls.root/'reference'
        cls.report, cls.paths, cls.manifest, cls.pin = Q.generate(cls.runs, cls.ref)
        cls.original = {p.relative_to(cls.root).as_posix(): p.read_bytes()
                        for p in cls.root.rglob('*') if p.is_file()}

    @classmethod
    def tearDownClass(cls):
        cls.binary_patch.stop()
        cls.root_patch.stop()
        cls.tmp.cleanup()

    def tearDown(self):
        for p in sorted(self.root.rglob('*'), key=lambda a: len(a.parts), reverse=True):
            rel = p.relative_to(self.root).as_posix()
            if p.is_symlink() or (p.is_file() and rel not in self.original):
                p.unlink()
            elif p.is_dir() and not any(k.startswith(rel+'/') for k in self.original):
                p.rmdir()
        for rel, data in self.original.items():
            p = self.root/rel
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(data)

    def rewrite_manifest(self, transform):
        d = json.loads(self.manifest.read_text())
        transform(d)
        self.manifest.write_text(json.dumps(d, allow_nan=False))
        return Q.sha256(self.manifest)

    def repin_case(self, name, transform):
        p = self.runs/name/'case.json'
        cj = json.loads(p.read_text())
        transform(cj)
        p.write_text(json.dumps(cj, allow_nan=False))
        return self.rewrite_manifest(lambda d: d['input_snapshot'].update({name+'/case.json': Q.md5(p)}))

    def test_canonical_matrix_parameters_and_only_nstep_changes(self):
        self.assertEqual(Q.case_names(), NAMES)
        self.assertEqual(self.report['case_count'], 8)
        self.assertTrue(self.report['pass_'])
        for a, b in zip(NAMES[::2], NAMES[1::2]):
            ca, cb = Q.expected_case(a), Q.expected_case(b)
            na, nb = Q.namelist(ca), Q.namelist(cb)
            self.assertEqual(na['time_parameters'].pop('nstep'), 10)
            self.assertEqual(nb['time_parameters'].pop('nstep'), 110)
            self.assertEqual(na, nb)
            self.assertEqual(ca['budget_columns'], 27)
            self.assertEqual(ca['forcing']['stir_seed'], 314159)
            self.assertEqual(ca['forcing']['kmin'], [0., 0., 1.])
            self.assertEqual(ca['forcing']['kmax'], [2., 2., 1.])
            self.assertEqual(ca['forcing']['frequency'], [0., -.5*ca['v_A']])
            self.assertAlmostEqual(ca['forcing']['amplitude']*ca['T_A']/(ca['h']+ca['B0']**2), .03)
            self.assertEqual(ca['reg'], dict(reg_on=True, reg_C2=.5, cfl_reg=2., reg_stage_stats=True))
            self.assertEqual(ca['scientific_verdict'], 'not_assessed')
            self.assertLess(ca['dt'], min(ca['dt_adv'], ca['dt_reg']))
            self.assertEqual(na['diagnostics_parameters']['write_intvl_3D'], 0.)
        with self.assertRaises(ValueError):
            Q.expected_case('cold_N128_n10')

    def test_fixed_manifest_reference_and_actual_initial_physics(self):
        d = Q.verify_inputs(self.runs, self.manifest, self.pin, fresh=True)
        self.assertEqual(len(d['input_snapshot']), 98)
        self.assertEqual(len(d['references']), 4)
        self.assertEqual(len(list(self.ref.iterdir())), 5)
        for name in NAMES:
            cj = json.loads((self.runs/name/'case.json').read_text())
            u = Q.load_reference(self.runs/name, cj, self.manifest, self.pin)
            self.assertEqual(u.dtype, np.dtype('complex128'))
            self.assertTrue(all(cj['initial']['gates'].values()))
            self.assertAlmostEqual(cj['initial']['A_actual'], .1, places=13)
            self.assertAlmostEqual(cj['initial']['sigma_b_ratio'], 10.1, places=11)
            self.assertEqual(cj['initial']['nu_ratio'], 0.)
            self.assertEqual(cj['initial']['forcing_initial']['raw_independent_modes'], 25)
            self.assertEqual(cj['initial']['forcing_initial']['transverse_projectors'], 24)

    def test_existing_a6_regeneration_and_pair_ic_bytes(self):
        for name in NAMES[::2]:
            cj = Q.expected_case(name)
            g, _, u, _ = Q.G6.setup(cj['N'], cj['theta'], .1, Q.G6.base_field(), 10.)
            self.assertEqual(u.tobytes(), Q.read_state(self.runs/name, cj).tobytes())
            long = name.replace('_n10', '_n110')
            for file in Q.G.NAMES+('time',):
                self.assertEqual((self.runs/name/'ic'/(file+'.dat')).read_bytes(),
                                 (self.runs/long/'ic'/(file+'.dat')).read_bytes())
            self.assertEqual(g.nlx, cj['N'])

    def test_projected_initial_force_report_is_not_raw_amplitude(self):
        for name in NAMES[::2]:
            cj = Q.expected_case(name)
            report = Q.initial_force_report(Q.G.Grid(cj['N'], cj['N'], cj['N']), cj)
            self.assertAlmostEqual(report['projected_rms']/cj['forcing']['amplitude'], np.sqrt(48.), places=12)
            self.assertAlmostEqual(report['projected_rms_TA_over_inertia'], np.sqrt(48.)*.03, places=13)
            self.assertAlmostEqual(report['tau_over_TA'], 1/np.pi, places=14)

    def test_original_data_and_existing_output_rejected(self):
        sentinel = (self.legacy/'unchanged').read_bytes()
        for out in (self.runs, self.legacy/'new', self.root/'src'/'new'):
            with self.assertRaises(ValueError):
                Q.generate(out)
        self.assertEqual((self.legacy/'unchanged').read_bytes(), sentinel)

    def test_reference_nesting_and_symbolic_parent_alias_rejected_before_writing(self):
        new = self.root/'unwritten'
        with self.assertRaises(ValueError):
            Q.generate(new, new/'inside')
        self.assertFalse(new.exists())
        alias = self.root/'alias'
        alias.symlink_to(self.runs, target_is_directory=True)
        with self.assertRaises(ValueError):
            Q.generate(alias/'new')
        with self.assertRaises(ValueError):
            Q.verify_inputs(alias, self.manifest, self.pin)
        with self.assertRaises(ValueError):
            Q.safe(self.runs, '../legacy/unchanged')

    def test_wrong_external_pin_binary_and_source_rejected(self):
        with self.assertRaises(ValueError):
            Q.read_manifest(self.manifest, '0'*64)
        with patch.object(Q, 'binary_digest', return_value='0'*32):
            with self.assertRaises(ValueError):
                Q.read_manifest(self.manifest, self.pin)
            with self.assertRaises(ValueError):
                Q.generate(self.root/'bad_binary')
        with patch.object(Q, '_sources', return_value={}):
            with self.assertRaises(ValueError):
                Q.read_manifest(self.manifest, self.pin)

    def test_changed_input_and_batch_order_rejected(self):
        p = self.runs/NAMES[0]/'calliope.in'
        p.write_text(p.read_text().replace('reg_C2 = 0.5d0', 'reg_C2 = 0.25d0'))
        with self.assertRaises(ValueError):
            Q.verify_inputs(self.runs, self.manifest, self.pin)
        p.write_bytes(self.original[p.relative_to(self.root).as_posix()])
        p = self.runs/Q.CASEFILE
        p.write_text(''.join(reversed(p.read_text().splitlines(keepends=True))))
        pin = self.rewrite_manifest(lambda d: d['input_snapshot'].update({Q.CASEFILE: Q.md5(p)}))
        with self.assertRaisesRegex(ValueError, 'order'):
            Q.verify_inputs(self.runs, self.manifest, pin)

    def test_repinning_changed_canonical_metadata_does_not_allow_it(self):
        pin = self.repin_case(NAMES[0], lambda cj: cj['forcing'].update(amplitude=0.))
        with self.assertRaisesRegex(ValueError, 'canonical'):
            Q.verify_inputs(self.runs, self.manifest, pin)

    def test_ic_byte_change_clock_and_truncation_rejected(self):
        name = NAMES[0]
        p = self.runs/name/'ic/bx.dat'
        data = p.read_bytes()
        p.write_bytes(data[:-16])
        with self.assertRaises(ValueError):
            Q.read_state(self.runs/name, Q.expected_case(name))
        p.write_bytes(data)
        p = self.runs/name/'ic/time.dat'
        p.write_text('tt tsc\n0 1e-10\n')
        with self.assertRaises(ValueError):
            Q.read_state(self.runs/name, Q.expected_case(name))

    def test_reference_npy_corruption_extra_file_and_bad_dtype_rejected(self):
        d = Q.read_manifest(self.manifest, self.pin)
        desc = d['references']['cold_N64']
        p = self.ref/desc['filename']
        original = p.read_bytes()
        p.write_bytes(original[:-1]+bytes([original[-1]^1]))
        with self.assertRaises(ValueError):
            Q.read_manifest(self.manifest, self.pin)
        p.write_bytes(original)
        extra = self.ref/'unexpected'
        extra.write_text('extra')
        with self.assertRaises(ValueError):
            Q.read_manifest(self.manifest, self.pin)
        extra.unlink()
        array = np.load(p, allow_pickle=False).astype(np.complex64)
        digest = hashlib.sha256(array.tobytes()).hexdigest()
        new = self.ref/('array_'+digest+'.npy')
        with new.open('xb') as f:
            np.save(f, array, allow_pickle=False)
        p.unlink()
        def changed(d):
            d['references']['cold_N64'].update(filename=new.name, dtype=array.dtype.str,
                                                array_sha256=digest, file_sha256=Q.sha256(new))
        pin = self.rewrite_manifest(changed)
        cj = json.loads((self.runs/NAMES[0]/'case.json').read_text())
        with self.assertRaisesRegex(ValueError, 'NPY array'):
            Q.load_reference(self.runs/NAMES[0], cj, self.manifest, pin)

    def test_false_frozen_initial_diagnostics_rejected_but_roundoff_annotation_allowed(self):
        cj = json.loads((self.runs/NAMES[0]/'case.json').read_text())
        actual = cj['initial']
        rounded = copy.deepcopy(actual)
        rounded['E0'] += 1e-13
        self.assertTrue(Q._initial_agrees(actual, rounded))
        bad = copy.deepcopy(actual)
        bad['A_actual'] *= 1.01
        self.assertFalse(Q._initial_agrees(actual, bad))
        pin = self.repin_case(NAMES[0], lambda cj: cj['initial'].update(A_actual=.2))
        with self.assertRaisesRegex(ValueError, 'initial physical'):
            Q.verify_inputs(self.runs, self.manifest, pin)

    def test_no_ou_or_time_evolution_and_fresh_gate(self):
        with patch.object(Q.S3.Map, 'rhs', side_effect=AssertionError('no evolution permitted')):
            Q.verify_inputs(self.runs, self.manifest, self.pin, fresh=True)
        (self.runs/NAMES[0]/'exit_status').write_text('exit 0\n')
        with self.assertRaisesRegex(ValueError, 'not fresh'):
            Q.verify_inputs(self.runs, self.manifest, self.pin, fresh=True)
        Q.verify_inputs(self.runs, self.manifest, self.pin, fresh=False)

    def test_cli_generation_and_verification_delegate_without_solver(self):
        with patch.object(Q, 'generate', return_value=(None, [], self.manifest, self.pin)) as generate:
            self.assertEqual(Q.main(['gen', '--out', str(self.root/'new'), '--reference-out', str(self.root/'newref')]), 0)
            generate.assert_called_once()
        with patch.object(Q, 'verify_inputs') as verify:
            self.assertEqual(Q.main(['verify', '--out', str(self.runs), '--manifest', str(self.manifest),
                                     '--sha256', self.pin, '--fresh']), 0)
            verify.assert_called_once_with(self.runs, self.manifest, self.pin, fresh=True)


if __name__ == '__main__':
    unittest.main()
