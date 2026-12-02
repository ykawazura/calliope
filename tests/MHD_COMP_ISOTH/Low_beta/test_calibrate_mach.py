#!/usr/bin/env python3
"""Calibration-record tests; solver-prefix validation is isolated by a stub.

These fixtures exercise real CFL files, metadata, SHA matching and immutable
dispatch. Physical-prefix checks themselves are tested by the Mach analyzer.
"""
import hashlib
import json
import math
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import calibrate_mach as cm


def make_calibrations(root):
    cases = {}
    for beta, ms, N in sorted(cm.EXPECTED):
        name = 'b%s_M%s_N%d' % (('%g' % beta).replace('.', 'p'), ('%g' % ms).replace('.', 'p'), N)
        case = root / 'calib' / name
        case.mkdir(parents=True)
        adv, visc = 0.01/ms*64/N, 0.004/ms*64/N
        info = dict(study='lowbeta_mach', batch='calib', beta0=beta, Ms=ms, N=N, nl=[N]*3,
                    dt=0.25*adv, tau0=math.pi/(ms*math.sqrt(beta/2)), t_end=None)
        (case / 'case.json').write_text(json.dumps(info))
        # The manifest is an opaque identity here: no FFT/IC read is needed.
        (case / 'generated.md5').write_text(hashlib.md5(name.encode()).hexdigest() + '  ic/bx.dat\n')
        table = np.zeros((50, 17))
        table[:, 0] = np.arange(50)*info['dt']
        table[:, 1] = info['dt']
        table[:, 2:4] = [adv, visc]
        np.savetxt(case / 'cfl.dat', table, fmt='%.17e')
        cases[(beta, ms, N)] = case
    return cases


def healthy_measurement(case):
    info = json.loads((case / 'case.json').read_text())
    return dict(outcome='measured', prefix_ok=True, status='exit 0', info=info,
                timing=dict(wall_per_step=0.04, completed_steps=50,
                            chunks=[dict(chunk=case.name, completed_steps=50, wall_seconds=2.0)]))


def make_turbulence(root, calibration):
    destination = root / 'turb' / calibration.name
    destination.mkdir(parents=True)
    info = json.loads((calibration / 'case.json').read_text())
    info.update(batch='turb', t_end=2*info['tau0'])
    (destination / 'case.json').write_text(json.dumps(info))
    shutil.copyfile(calibration / 'generated.md5', destination / 'generated.md5')
    return destination


class CalibrationDispatchTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name) / 'study'
        self.cases = make_calibrations(self.root)
        self.stub = patch.object(cm.mach_analysis, 'analyze_case', side_effect=healthy_measurement)
        self.stub.start()

    def tearDown(self):
        self.stub.stop()
        self.temp.cleanup()

    def test_normal_dispatch_and_later_case_are_repeatable(self):
        first = make_turbulence(self.root, self.cases[(0.1, 1.5, 64)])
        second = make_turbulence(self.root, self.cases[(0.01, 1.5, 64)])
        records = cm.calibrate(self.root)
        self.assertEqual(len(records), 8)
        registry = self.root / 'calibrations.json'
        original = registry.read_bytes()
        for case in (first, second):
            record = json.loads((case / 'calibration.json').read_text())
            self.assertEqual(record, records[case.name])
            self.assertEqual(record['source_case'], 'calib/' + case.name)
            self.assertEqual(record['ic_manifest_sha256'], cm.manifest_hash(case))
            self.assertEqual(record['initial_limit'], min(record['initial_adv'], record['initial_visc']))
            self.assertLessEqual(record['adv_prediction_relative_error'], 1e-12)
            expected_seconds = record['cost_extrapolation']['target_time']/(0.8*record['initial_limit'])*0.04
            self.assertAlmostEqual(record['cost_extrapolation']['wall_seconds'], expected_seconds)
        cm.calibrate(self.root)
        self.assertEqual(registry.read_bytes(), original)
        later = make_turbulence(self.root, self.cases[(0.01, 2.0, 128)])
        cm.calibrate(self.root)
        self.assertEqual(json.loads((later / 'calibration.json').read_text()), records[later.name])
        self.assertEqual(registry.read_bytes(), original)

    def test_wrong_turbulence_metadata_prevents_all_writes(self):
        case = make_turbulence(self.root, self.cases[(0.1, 1.5, 64)])
        path = case / 'case.json'
        info = json.loads(path.read_text())
        info['Ms'] = 2.0
        path.write_text(json.dumps(info))
        with self.assertRaisesRegex(ValueError, 'metadata differ'):
            cm.calibrate(self.root)
        self.assertFalse((self.root / 'calibrations.json').exists())
        self.assertFalse((case / 'calibration.json').exists())

    def test_wrong_manifest_prevents_all_writes(self):
        case = make_turbulence(self.root, self.cases[(0.1, 1.5, 64)])
        path = case / 'generated.md5'
        path.write_text(path.read_text() + '\n')
        with self.assertRaisesRegex(ValueError, 'IC manifests differ'):
            cm.calibrate(self.root)
        self.assertFalse((self.root / 'calibrations.json').exists())
        self.assertFalse((case / 'calibration.json').exists())

    def test_invalid_initial_cfl_values_are_rejected(self):
        case = self.cases[(0.1, 1.5, 64)]
        path = case / 'cfl.dat'
        good = np.loadtxt(path)
        for column, value in ((0, 0.01), (2, 0.0), (3, -1.0), (2, np.nan), (3, np.inf)):
            with self.subTest(column=column, value=value):
                changed = good.copy()
                changed[0, column] = value
                np.savetxt(path, changed, fmt='%.17e')
                with self.assertRaises(ValueError):
                    cm.calibrate(self.root)
                self.assertFalse((self.root / 'calibrations.json').exists())
        np.savetxt(path, good, fmt='%.17e')

    def test_sound_speed_prediction_mismatch_is_rejected(self):
        case = self.cases[(0.01, 2.0, 128)]
        path = case / 'cfl.dat'
        a = np.loadtxt(path)
        a[0, 2] *= 1.01
        np.savetxt(path, a, fmt='%.17e')
        with self.assertRaisesRegex(ValueError, 'physical prediction'):
            cm.calibrate(self.root)
        self.assertFalse((self.root / 'calibrations.json').exists())

    def test_incomplete_calibration_matrix_is_rejected(self):
        shutil.rmtree(self.cases[(0.01, 2.0, 128)])
        with self.assertRaisesRegex(ValueError, 'eight calibration'):
            cm.calibrate(self.root)

    def test_bad_prefix_is_not_promoted_to_measurement(self):
        self.stub.stop()
        with patch.object(cm.mach_analysis, 'analyze_case', return_value=dict(outcome='measured', prefix_ok=False)):
            with self.assertRaisesRegex(ValueError, 'healthy measured prefix'):
                cm.calibrate(self.root)
        self.stub.start()
        self.assertFalse((self.root / 'calibrations.json').exists())

    def test_conflicting_record_is_preserved_and_blocks_new_dispatch(self):
        case = make_turbulence(self.root, self.cases[(0.1, 1.5, 64)])
        cm.calibrate(self.root)
        registry_before = (self.root / 'calibrations.json').read_bytes()
        path = case / 'calibration.json'
        bad = json.loads(path.read_text())
        bad['initial_limit'] *= 0.5
        path.write_text(json.dumps(bad))
        bad_bytes = path.read_bytes()
        later = make_turbulence(self.root, self.cases[(0.01, 2.0, 128)])
        with self.assertRaisesRegex(ValueError, 'conflicting JSON'):
            cm.calibrate(self.root)
        self.assertEqual(path.read_bytes(), bad_bytes)
        self.assertEqual((self.root / 'calibrations.json').read_bytes(), registry_before)
        self.assertFalse((later / 'calibration.json').exists())


if __name__ == '__main__':
    unittest.main()
