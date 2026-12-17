#!/usr/bin/env python3
"""Analytic tests of the pure 2c diagnostic core; run on TSUBAME only."""
import json
import math
import sys
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ot2d_2c_diagnostics as D  # noqa: E402


def frame(n=16):
    shape = (n, 2, n)
    return dict(rho=np.ones(shape), W=np.ones(shape), lnrho=np.zeros(shape),
                velocity=np.zeros((3,)+shape), magnetic=np.zeros((3,)+shape))


def xy(n):
    return (2*math.pi*np.arange(n)/n).reshape(n, 1, 1), (2*math.pi*np.arange(n)/n).reshape(1, 1, n)


class FrameDiagnostics(unittest.TestCase):
    def close(self, actual, expected, rel=2e-13):
        self.assertTrue(math.isclose(actual, expected, rel_tol=rel, abs_tol=0.), (actual, expected))

    def test_mean_vector_components_volume_and_no_mutation(self):
        f = frame()
        f['rho'].fill(4.)
        f['lnrho'].fill(math.log(4.))
        f['velocity'][:] = np.array([1., 2., 2.]).reshape(3, 1, 1, 1)
        f['magnetic'][:] = np.array([3., 0., 4.]).reshape(3, 1, 1, 1)
        before = {k: v.copy() for k, v in f.items()}
        r, a = D.diagnose_frame(f)
        self.close(r['E_Khat'], D.VOLUME*18)
        self.close(r['E_Bhat'], D.VOLUME*12.5)
        self.close(a['E_Khat_shell'][0], D.VOLUME*18)
        self.close(a['E_Bhat_shell'][0], D.VOLUME*12.5)
        np.testing.assert_array_equal(a['E_Khat_shell'][1:], 0.)
        self.assertEqual(r['rho_min'], 4.)
        self.assertEqual(r['field_norms']['velocity']['Linf'], 3.)
        self.assertEqual(r['k_eff']['status'], 'not_available')
        self.assertEqual(r['classification'], 'reported_only')
        self.assertEqual(r['scientific_verdict'], 'not_assessed')
        self.assertNotIn('pass_', r)
        json.dumps(r, allow_nan=False)
        for key in f:
            np.testing.assert_array_equal(f[key], before[key])

    def test_single_isolated_mode_and_compact_arrays(self):
        n = 16
        x, y = xy(n)
        f = frame(n)
        f['velocity'][2] = 3*np.cos(2*x+3*y)
        f['magnetic'][0] = 2*np.sin(2*x+3*y)
        r, a = D.diagnose_frame(f)
        self.close(a['E_Khat_shell'][4], D.VOLUME*9/4)
        self.close(a['E_Bhat_shell'][4], D.VOLUME)
        self.close(r['E_Khat'], D.VOLUME*9/4)
        self.close(r['E_Bhat'], D.VOLUME)
        expected_nshell = math.ceil(math.sqrt(2)*n/2)+1
        for key, value in a.items():
            self.assertEqual(value.shape, (expected_nshell,))
            self.assertEqual(value.dtype, np.dtype('int64' if key == 'shell_k' else 'float64'))
            self.assertTrue(np.isfinite(value).all())
        self.assertLess(float(np.sum(np.delete(a['E_Khat_shell'], 4))), 1e-24*r['E_Khat'])
        self.assertTrue(r['parseval']['kinetic']['pass_'])

    def test_nyquist_corner_is_retained_beyond_n_over_two(self):
        n = 16
        f = frame(n)
        checkerboard = (-1.)**(np.arange(n)[:, None, None]+np.arange(n)[None, None, :])
        f['velocity'][0] = checkerboard
        r, a = D.diagnose_frame(f)
        corner_shell = math.floor(math.sqrt(2)*n/2+.5)
        self.assertGreater(corner_shell, n//2)
        self.close(a['E_Khat_shell'][corner_shell], D.VOLUME/2)
        self.close(r['E_Khat'], D.VOLUME/2)
        self.close(float(np.sum(a['E_Khat_shell'])), D.VOLUME/2)

    def test_opposite_z_planes_preserve_power_instead_of_cancelling(self):
        n = 16
        x, _ = xy(n)
        f = frame(n)
        f['velocity'][0, :, 0, :] = np.cos(x[:, 0, :])
        f['velocity'][0, :, 1, :] = -np.cos(x[:, 0, :])
        f['magnetic'][1, :, 0, :] = 1.
        f['magnetic'][1, :, 1, :] = -3.
        r, a = D.diagnose_frame(f)
        self.close(a['E_Khat_shell'][1], D.VOLUME/4)
        self.close(a['E_Bhat_shell'][0], D.VOLUME*2.5)
        self.close(r['z_nonuniform_norms']['velocity']['L2'], math.sqrt(.5))
        self.close(r['z_nonuniform_norms']['magnetic']['L2'], 2/math.sqrt(.6))

    def test_actual_density_weighting_and_product_not_refiltered(self):
        n = 16
        x, _ = xy(n)
        f = frame(n)
        density = (1+.2*np.cos(5*x))**2
        f['rho'][:] = density
        f['lnrho'][:] = np.log(f['rho'])
        f['velocity'][0] = np.cos(5*x)
        r, a = D.diagnose_frame(f)
        # sqrt(rho)*u = cos(5x)+.1+.1*cos(10x). On this grid
        # cos(10x) aliases to cos(6x); that product is not re-filtered.
        self.close(a['E_Khat_shell'][0], D.VOLUME*.005)
        self.close(a['E_Khat_shell'][5], D.VOLUME*.25)
        self.close(a['E_Khat_shell'][6], D.VOLUME*.0025)
        self.close(r['E_Khat'], D.VOLUME*.2575)
        self.assertGreater(a['E_Khat_shell'][6], 0.)

    def test_zero_fields_and_scaled_velocity_not_causal_velocity(self):
        f = frame()
        r, a = D.diagnose_frame(f)
        self.assertEqual(r['E_Khat'], 0.)
        self.assertEqual(r['parseval']['kinetic']['relative_error'], 0.)
        np.testing.assert_array_equal(a['E_Bhat_shell'], 0.)
        f['velocity'][0].fill(2.)
        r, _ = D.diagnose_frame(f)
        self.close(r['E_Khat'], D.VOLUME*2)

    def test_parseval_is_an_operational_integrity_check(self):
        f = frame()
        f['velocity'][0].fill(1.)
        fft = np.fft.fft2
        with mock.patch.object(D.np.fft, 'fft2', side_effect=lambda *args, **kwargs: 2*fft(*args, **kwargs)):
            with self.assertRaisesRegex(ValueError, 'Parseval'):
                D.diagnose_frame(f)

    def test_invalid_shapes_types_density_lorentz_and_nonfinite(self):
        bad = []
        f = frame(); del f['rho']; bad.append(f)
        f = frame(); f['extra'] = f['rho']; bad.append(f)
        f = frame(); f['rho'] = f['rho'].astype(np.float32); bad.append(f)
        f = frame(); f['velocity'] = f['velocity'].astype(complex); bad.append(f)
        f = frame(); f['velocity'] = f['velocity'][0]; bad.append(f)
        f = frame(); f['W'] = f['W'][:, :1, :]; bad.append(f)
        f = frame(); f['rho'][0, 0, 0] = 0.; bad.append(f)
        f = frame(); f['rho'][0, 0, 0] = -1.; bad.append(f)
        f = frame(); f['W'][0, 0, 0] = .9; bad.append(f)
        f = frame(); f['lnrho'][0, 0, 0] = np.nan; bad.append(f)
        f = frame(); f['magnetic'][0, 0, 0, 0] = np.inf; bad.append(f)
        bad.append(frame(3))
        for f in bad:
            with self.subTest(keys=list(f)):
                with self.assertRaises(ValueError):
                    D.diagnose_frame(f)
        f = frame(); f['velocity'].fill(1e308)
        with self.assertRaises(ValueError):
            D.diagnose_frame(f)


def tables():
    b = np.zeros((2, 22))
    c = np.zeros((3, 27))
    b[:, :2] = [[0., .1], [.1, .2]]
    c[:, 0] = [0., .1, .3]
    c[:, 1] = [.1, .2, .2]
    c[:, 2] = 2.
    c[:, 7] = [10., 9.9, 9.7]
    b[:, 6] = -1.
    b[:, 8] = [3., -4.]
    b[:, 9] = [7., -5.]
    b[:, 10] = [1., 2.]
    b[:, 20] = [2., -3.]
    b[:, 21] = [.5, -.25]
    return b, c


class BudgetDiagnostics(unittest.TestCase):
    def test_signed_rates_subset_no_double_count_and_actual_identity(self):
        b, c = tables()
        r = D.budget_diagnostics(b, c)
        s = r['weighted_sums']
        self.assertTrue(math.isclose(s['energy_reg'], -.4, rel_tol=1e-14))
        self.assertTrue(math.isclose(s['res_N_including_reg'], -.3, rel_tol=1e-14))
        self.assertTrue(math.isclose(s['res_N_minus_reg'], .1, rel_tol=1e-14))
        self.assertTrue(math.isclose(s['heat_bath'], -.5, rel_tol=1e-14))
        self.assertTrue(math.isclose(s['energy_hyper'], .5, rel_tol=1e-14))
        self.assertTrue(math.isclose(s['energy_reg']+s['res_N_minus_reg'], s['res_N_including_reg'], rel_tol=1e-14))
        self.assertEqual(r['rates']['energy_reg']['minimum'], -3.)
        self.assertEqual(r['rates']['energy_reg']['maximum'], 2.)
        self.assertEqual(r['rates']['mass_reg']['column'], 22)
        self.assertAlmostEqual(r['mass_and_energy_changes']['sum_actual_energy_minus_delta_E'], 0., delta=2e-15)
        self.assertEqual(r['mass_and_energy_changes']['relative_delta_M'], 0.)
        self.assertIn('reg counted once', r['definitions']['energy_decomposition'])
        self.assertIn('no independent RK closure proof', r['definitions']['quadrature'])
        self.assertEqual(r['scientific_verdict'], 'not_assessed')
        self.assertNotIn('pass_', r)
        json.dumps(r, allow_nan=False)

    def test_positive_regularization_and_energy_growth_are_reported(self):
        b, c = tables()
        b[:, 20] = 5.
        c[:, 7] = [10., 11., 12.]
        r = D.budget_diagnostics(b, c)
        self.assertEqual(r['rates']['energy_reg']['minimum'], 5.)
        self.assertGreater(r['weighted_sums']['energy_reg'], 0.)
        self.assertEqual(r['mass_and_energy_changes']['delta_E'], 2.)
        self.assertNotEqual(r['mass_and_energy_changes']['sum_actual_energy_minus_delta_E'], 0.)

    def test_shape_nonfinite_dtype_and_invalid_dt(self):
        b, c = tables()
        cases = [(b[:, :20], c), (b, c[:-1]), (b, c[:, :26]), (b[:0], c[:1]),
                 (b.astype(np.float32), c), (b, c.astype(complex))]
        bad = b.copy(); bad[0, 1] = 0.; cases.append((bad, c))
        bad = b.copy(); bad[0, 1] = -1.; cases.append((bad, c))
        bad = b.copy(); bad[0, 20] = np.nan; cases.append((bad, c))
        bad = c.copy(); bad[0, 2] = np.inf; cases.append((b, bad))
        for b1, c1 in cases:
            with self.subTest(bshape=b1.shape, cshape=c1.shape):
                with self.assertRaises(ValueError):
                    D.budget_diagnostics(b1, c1)


if __name__ == '__main__':
    unittest.main(verbosity=2)
