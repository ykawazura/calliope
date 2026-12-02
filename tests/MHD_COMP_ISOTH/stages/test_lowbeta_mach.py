#!/usr/bin/env python3
"""Physical IC tests for the fixed-B low-beta Mach scan; no solver required."""
import json
import math
import tempfile
import unittest
from pathlib import Path

import numpy as np

import gen_ic
import gen_lowbeta as gl
import gen_lowbeta_mach as gm
import gen_stage4 as g4
from analyze_stage1 import num, read_nml


class LowBetaMachGenerationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name) / 'study'

    def tearDown(self):
        self.temp.cleanup()

    def test_mach_one_onepointfive_two_physical_parameters(self):
        cases = gm.generate_cases(self.root, (0.1, 0.01), (1.0, 1.5, 2.0), (16,))
        self.assertEqual(gm.check(self.root), 6)
        self.assertFalse((self.root / 'criteria.json').exists())
        for case in cases:
            info = json.loads((case / 'case.json').read_text())
            beta, mach, cs = info['beta0'], info['Ms'], info['cs']
            self.assertEqual(info['study'], 'lowbeta_mach')
            self.assertAlmostEqual(info['urms'], mach*cs, places=14)
            self.assertAlmostEqual(info['dB_rms'], cs, places=14)
            self.assertAlmostEqual(info['initial']['MA'], mach*cs, places=14)
            self.assertAlmostEqual(info['initial']['beta_eff'], beta/(1+beta/2), places=14)
            self.assertAlmostEqual(info['initial']['E_K']/info['initial']['E_dB'], mach*mach, places=13)
            self.assertAlmostEqual(info['tau0'], math.pi/(mach*cs), places=13)
            self.assertAlmostEqual(info['t_end'], 2*info['tau0'], places=13)
            nml = read_nml(case / 'calliope.in')
            self.assertEqual(nml['reset_method'], "'track'")
            self.assertEqual(int(nml['nstep']), 10000000)
            self.assertAlmostEqual(num(nml['write_intvl_cons']), info['tau0']/100, places=14)
            self.assertEqual(num(nml['C_eta'.lower()]), 0)
            self.assertEqual((case / 'ngpu').read_text(), '1\n')

    def test_magnetic_coefficients_identical_and_momentum_proportional(self):
        for N in (16, 32):
            cases = gm.generate_cases(self.root, (0.01,), (1.0, 1.5, 2.0), (N,))
            g = gen_ic.Grid(N, N, N)
            reference = gen_ic.read_restart(cases[0] / 'ic', g)
            for case, mach in zip(cases[1:], (1.5, 2.0)):
                state = gen_ic.read_restart(case / 'ic', g)
                for q in ('bx', 'by', 'bz'):
                    self.assertEqual((case / 'ic' / (q+'.dat')).read_bytes(),
                                     (cases[0] / 'ic' / (q+'.dat')).read_bytes())
                for m, mref in zip(state[1], reference[1]):
                    scale = np.max(np.abs(mref))
                    self.assertLess(np.max(np.abs(m/mach-mref))/scale, 1e-13)
        self.assertEqual(gm.check(self.root), 6)

    def test_calibration_uses_same_ic_and_correct_sound_speed(self):
        calib = gm.generate_cases(self.root, (0.01,), (1.5,), (16,), calibration=True)[0]
        turb = gm.generate_cases(self.root, (0.01,), (1.5,), (16,))[0]
        for name in list(gen_ic.NAMES) + ['time']:
            self.assertEqual((calib / 'ic' / (name+'.dat')).read_bytes(),
                             (turb / 'ic' / (name+'.dat')).read_bytes())
        info = json.loads((calib / 'case.json').read_text())
        self.assertIsNone(info['t_end'])
        self.assertEqual(info['nrun'], 50)
        nml = read_nml(calib / 'calliope.in')
        self.assertEqual(nml['reset_method'], "'decrement'")
        self.assertEqual(num(nml['write_intvl_cons']), 0.0)
        g = gen_ic.Grid(16, 16, 16)
        state = gen_ic.read_restart(calib / 'ic', g)
        rho, u, b = gen_ic.real_from_state(g, *state[:3])
        correct = 0.25*g4.cfl_dt(g, np.log(rho), u, b, cs2=0.01/2)
        wrong = 0.25*g4.cfl_dt(g, np.log(rho), u, b, cs2=1.0)
        self.assertAlmostEqual(num(nml['dt']), correct, places=14)
        self.assertGreater(abs(correct-wrong)/correct, 0.05)
        self.assertEqual(gm.check(self.root), 2)

    def test_existing_case_refuses_entire_request(self):
        existing = gm.generate_cases(self.root, (0.1,), (1.5,), (16,))[0]
        before = (existing / 'case.json').read_bytes()
        with self.assertRaises(FileExistsError):
            gm.generate_cases(self.root, (0.1,), (2.0, 1.5), (16,))
        self.assertEqual((existing / 'case.json').read_bytes(), before)
        self.assertFalse((self.root / 'turb' / gm.case_name(0.1, 2.0, 16)).exists())

    def test_invalid_inputs_do_not_create_cases(self):
        for values in (((0.0,), (1.5,), (16,)), ((0.1,), (float('nan'),), (16,)),
                       ((0.1,), (1.5, 1.5), (16,)), ((0.1,), (1.5,), (8,))):
            with self.assertRaises(ValueError):
                gm.generate_cases(self.root, *values)
        self.assertFalse(self.root.exists())

    def test_corrupt_hash_manifest_is_rejected(self):
        case = gm.generate_cases(self.root, (0.1,), (1.5,), (16,))[0]
        path = case / 'generated.md5'
        lines = path.read_text().splitlines()
        lines[0] = '0'*32 + '  ' + lines[0].split()[1]
        path.write_text('\n'.join(lines)+'\n')
        with self.assertRaisesRegex(ValueError, 'IC hash mismatch'):
            gm.check(self.root)

    def test_changed_energy_ratio_metadata_is_rejected(self):
        case = gm.generate_cases(self.root, (0.1,), (2.0,), (16,))[0]
        path = case / 'case.json'
        info = json.loads(path.read_text())
        info['kinetic_to_fluctuation_magnetic_energy_ratio'] = 1.0
        path.write_text(json.dumps(info))
        with self.assertRaisesRegex(ValueError, 'wrong energy-ratio metadata'):
            gm.check(self.root)

    def test_phase_changed_B_fails_even_with_valid_physics_and_hashes(self):
        reference, changed = gm.generate_cases(self.root, (0.1,), (1.0, 2.0), (16,))
        g = gen_ic.Grid(16, 16, 16)
        lk, mk, bk, tt = gen_ic.read_restart(changed / 'ic', g)
        flipped = tuple(-x.copy() for x in bk)
        for x, old in zip(flipped, bk):
            x[0, 0, 0] = old[0, 0, 0]
        gen_ic.write_restart(changed / 'ic', g, lk, mk, flipped, tt=tt)
        info_path = changed / 'case.json'
        info = json.loads(info_path.read_text())
        info['initial'] = gl.initial_metrics(g, (lk, mk, flipped), info['cs'])
        rho, u, b = gen_ic.real_from_state(g, lk, mk, flipped)
        info['dt'] = 0.25*g4.cfl_dt(g, np.log(rho), u, b, cs2=info['cs']**2)
        info_path.write_text(json.dumps(info))
        gl.checksums(changed)
        with self.assertRaisesRegex(ValueError, 'magnetic IC changed with Mach number'):
            gm.check(self.root)


if __name__ == '__main__':
    unittest.main()
