#!/usr/bin/env python3
"""Analytic checks of the pure OT2D comparison core. Run on TSUBAME only.

    python -I test_ot2d_compare.py
No physical trajectory, recovery, files of runs, or scientific pass gates.
"""
import math
import sys
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ot2d_compare as C  # noqa: E402


def field(N, scalar=None, vector=None):
    shape = (N, 2, N)
    s = np.zeros(shape) if scalar is None else np.broadcast_to(scalar, shape).copy()
    v = np.zeros((3,)+shape) if vector is None else np.broadcast_to(vector, (3,)+shape).copy()
    return dict(lnrho=s, velocity=v, magnetic=math.sqrt(0.6)*v)


def coordinates(N):
    x = (2*math.pi*np.arange(N)/N).reshape(N, 1, 1)
    y = (2*math.pi*np.arange(N)/N).reshape(1, 1, N)
    return x, y


class NormTests(unittest.TestCase):
    def test_scalar_vector_and_component_scales(self):
        v = np.array([3., 4., 12.]).reshape(3, 1, 1, 1)
        q = field(16, -2., v)
        norms = C.field_norms(q)
        self.assertEqual(norms['lnrho']['L2'], 2.)
        self.assertEqual(norms['lnrho']['Linf'], 2.)
        self.assertEqual(norms['lnrho']['components']['scalar']['L2'], 2.)
        for key in ('velocity', 'magnetic'):
            self.assertAlmostEqual(norms[key]['L2'], 13., delta=1e-13)
            self.assertAlmostEqual(norms[key]['Linf'], 13., delta=1e-13)
            for axis, value in zip(('x', 'y', 'z'), (3., 4., 12.)):
                self.assertAlmostEqual(norms[key]['components'][axis]['L2'], value, delta=1e-13)
        self.assertEqual(norms['magnetic']['normalization'], math.sqrt(0.6))

    def test_spatial_l2_averages_cells_not_components(self):
        N = 16
        q = field(N)
        q['lnrho'][0, 0, 0] = 2.
        q['velocity'][0, 0, 0, 0] = 3.
        q['velocity'][1, 0, 0, 0] = 4.
        norms = C.field_norms(q)
        self.assertAlmostEqual(norms['lnrho']['L2'], 2/math.sqrt(2*N*N), delta=1e-15)
        self.assertAlmostEqual(norms['velocity']['L2'], 5/math.sqrt(2*N*N), delta=1e-15)
        self.assertEqual(norms['velocity']['Linf'], 5.)

    def test_difference_does_not_mutate_or_rescale(self):
        q = field(16, 2., np.ones((3, 1, 1, 1)))
        p = field(16, 1.)
        delta = C.field_difference(q, p)
        np.testing.assert_array_equal(delta['lnrho'], 1.)
        np.testing.assert_array_equal(delta['magnetic'], q['magnetic'])
        delta['lnrho'][0, 0, 0] = 9
        self.assertEqual(q['lnrho'][0, 0, 0], 2.)

    def test_tiny_and_large_norms(self):
        for amplitude in (1e-200, 1e200):
            q = field(16, amplitude, np.full((3, 1, 1, 1), amplitude))
            norms = C.field_norms(q)
            self.assertGreater(norms['lnrho']['L2'], 0.)
            self.assertTrue(math.isfinite(norms['velocity']['L2']))
            self.assertAlmostEqual(norms['lnrho']['L2']/amplitude, 1., delta=1e-14)
            self.assertAlmostEqual(norms['velocity']['L2']/amplitude, math.sqrt(3), delta=1e-14)


class EpsilonTests(unittest.TestCase):
    def test_finite_extreme_opposite_sign_residual(self):
        # hi/4-lo would be 2e308 even though the requested residual is 1.25.
        v = np.array([1.6e308, 0., 0.]).reshape(3, 1, 1, 1)
        high, low = field(16, 1.6e308, v), field(16, -1.6e308, -v)
        with np.errstate(over='raise', invalid='raise', divide='raise'):
            report = C.epsilon_report(high, low)
        for rec in report['fields'].values():
            for norm in ('L2', 'Linf'):
                self.assertEqual(rec['by_norm'][norm]['R'], 1.)
                self.assertEqual(rec['by_norm'][norm]['p'], 0.)
                self.assertAlmostEqual(rec['by_norm'][norm]['scaled_residual'], 1.25, delta=1e-14)

    def test_unrepresentable_metrics_raise_instead_of_nan(self):
        with self.assertRaisesRegex(ValueError, 'representable'):
            C.epsilon_report(field(16, 1e300), field(16, 1e-300))
        q = field(16, vector=np.full((3, 1, 1, 1), 1.6e308))
        with self.assertRaisesRegex(ValueError, 'representable'):
            C.field_norms(q)

    def test_exact_epsilon_squared(self):
        x, y = coordinates(16)
        lo = field(16, np.cos(x+y), np.broadcast_to(np.sin(x-y), (3, 16, 2, 16)))
        for amplitude in (1., 1e-200):
            low = {key: value*amplitude for key, value in lo.items()}
            high = {key: 4*value for key, value in low.items()}
            report = C.epsilon_report(high, low)
            self.assertEqual(report['classification'], 'reported_only')
            self.assertNotIn('pass_', report)
            for rec in report['fields'].values():
                for norm in ('L2', 'Linf'):
                    self.assertAlmostEqual(rec['by_norm'][norm]['R'], 4., delta=1e-13)
                    self.assertAlmostEqual(rec['by_norm'][norm]['p'], 2., delta=1e-12)
                    self.assertEqual(rec['by_norm'][norm]['scaled_residual'], 0.)

    def test_norm_ratio_four_does_not_establish_field_scaling(self):
        low = field(16, 1., np.array([1., 0., 0.]).reshape(3, 1, 1, 1))
        high = field(16, -4., np.array([0., 4., 0.]).reshape(3, 1, 1, 1))
        r = C.epsilon_report(high, low)['fields']
        self.assertEqual(r['lnrho']['R'], 4.)
        self.assertEqual(r['lnrho']['scaled_residual'], 2.)
        self.assertEqual(r['velocity']['R'], 4.)
        self.assertAlmostEqual(r['velocity']['scaled_residual'], math.sqrt(2), delta=1e-14)
        self.assertIsNone(r['velocity']['components']['y']['R'])

    def test_zero_denominators_and_zero_numerator(self):
        zero, one = field(16), field(16, 1., np.ones((3, 1, 1, 1)))
        for hi in (zero, one):
            report = C.epsilon_report(hi, zero)
            for rec in report['fields'].values():
                self.assertIsNone(rec['R'])
                self.assertIsNone(rec['p'])
                self.assertIsNone(rec['scaled_residual'])
        report = C.epsilon_report(zero, one)
        for rec in report['fields'].values():
            self.assertEqual(rec['R'], 0.)
            self.assertIsNone(rec['p'])
            self.assertEqual(rec['scaled_residual'], 1.)


class ProjectionTests(unittest.TestCase):
    def test_common_modes_low_high_and_parseval(self):
        projected = []
        for N in (16, 32):
            x, y = coordinates(N)
            low = np.cos(3*x-2*y)+0.3*np.sin(5*x+5*y)
            high = 0.7*np.cos(6*x-y)
            q = field(N, low+high, np.broadcast_to(low+high, (3, N, 2, N)))
            p, detail = C.common_projection(q, coarse_N=16, target_N=32)
            xt, yt = coordinates(32)
            expected = np.broadcast_to(np.cos(3*xt-2*yt)+0.3*np.sin(5*xt+5*yt), (32, 2, 32))
            np.testing.assert_allclose(p['lnrho'], expected, atol=2e-14, rtol=0)
            np.testing.assert_array_equal(detail['modes_x'], np.arange(-5, 6))
            self.assertEqual(detail['classification'], 'reported_only')
            self.assertEqual(detail['fields']['lnrho']['coefficients'].shape, (11, 11))
            for rec in detail['fields'].values():
                self.assertAlmostEqual(rec['parseval_L2'], rec['projected_norms']['L2'], delta=1e-13)
                self.assertAlmostEqual(rec['removed_tail_parseval_L2'], rec['removed_tail_norms']['L2'], delta=1e-13)
                self.assertLess(rec['imaginary_Linf'], 1e-13)
            self.assertAlmostEqual(detail['fields']['lnrho']['removed_tail_parseval_L2'], 0.7/math.sqrt(2), delta=1e-13)
            # The same mode restriction is applied to unfiltered lnrho.
            np.testing.assert_allclose(p['velocity'][0], p['lnrho'], atol=1e-14)
            projected.append(p)
        for key in C.FIELDS:
            np.testing.assert_allclose(projected[0][key], projected[1][key], atol=3e-14)

    def test_phase_and_shared_grid_linf(self):
        x, _ = coordinates(16)
        q = field(16, np.cos(x-math.pi/16))
        p, detail = C.common_projection(q, coarse_N=16, target_N=32)
        norms = detail['fields']['lnrho']
        self.assertAlmostEqual(norms['full_norms']['Linf'], math.cos(math.pi/16), delta=1e-14)
        self.assertAlmostEqual(norms['projected_norms']['Linf'], 1., delta=1e-14)
        self.assertGreater(norms['projected_norms']['Linf'], norms['full_norms']['Linf'])
        self.assertAlmostEqual(norms['full_norms']['L2'], norms['parseval_L2'], delta=1e-14)
        self.assertEqual(p['lnrho'].shape, (32, 2, 32))

    def test_nonuniform_z_is_reported_and_removed(self):
        x, y = coordinates(16)
        base = np.broadcast_to(np.cos(2*x-y), (16, 2, 16)).copy()
        base[:, 0, :] += 0.25
        base[:, 1, :] -= 0.25
        q = field(16, base, np.broadcast_to(base, (3, 16, 2, 16)))
        p, detail = C.common_projection(q, coarse_N=16, target_N=32)
        np.testing.assert_array_equal(p['lnrho'][:, 0, :], p['lnrho'][:, 1, :])
        rec = detail['fields']['lnrho']
        self.assertAlmostEqual(rec['z_nonuniform_norms']['L2'], 0.25, delta=1e-14)
        self.assertAlmostEqual(rec['z_nonuniform_norms']['Linf'], 0.25, delta=1e-14)
        self.assertAlmostEqual(rec['removed_tail_parseval_L2'], 0.25, delta=1e-14)
        self.assertAlmostEqual(rec['full_norms']['L2']**2, rec['parseval_L2']**2+rec['removed_tail_parseval_L2']**2, delta=1e-13)

    def test_integer_mapping_and_endpoint_rule(self):
        # N=30 does not have exact binary floating-point fftfreq multiples;
        # integer indexing must still keep the k=5 mode and reject k=6.
        x, y = coordinates(30)
        q = field(30, np.sin(5*x+4*y)+np.cos(6*x))
        p, _ = C.common_projection(q, coarse_N=16, target_N=32)
        xt, yt = coordinates(32)
        np.testing.assert_allclose(p['lnrho'], np.broadcast_to(np.sin(5*xt+4*yt), (32, 2, 32)), atol=2e-14)
        p, detail = C.common_projection(field(32), coarse_N=32, target_N=32)
        np.testing.assert_array_equal(detail['modes_x'], np.arange(-10, 11))
        self.assertEqual(C.field_norms(p)['lnrho']['L2'], 0.)

    def test_tiny_projection_survives(self):
        x, _ = coordinates(16)
        q = field(16, 1e-200*np.sin(x))
        p, detail = C.common_projection(q, coarse_N=16, target_N=32)
        n = C.field_norms(p)['lnrho']['L2']
        self.assertGreater(n, 0.)
        self.assertAlmostEqual(n/1e-200, 1/math.sqrt(2), delta=1e-14)
        self.assertAlmostEqual(detail['fields']['lnrho']['parseval_L2']/n, 1., delta=1e-14)


class InvalidInputTests(unittest.TestCase):
    def test_shapes_types_and_finiteness(self):
        q = field(16)
        bad = [dict(q, lnrho=np.zeros((16, 1, 16))), dict(q, lnrho=np.zeros((16, 2, 32))),
               dict(q, velocity=np.zeros((2, 16, 2, 16))), dict(q, magnetic=np.zeros((3, 32, 2, 32))),
               dict(q, lnrho=np.zeros((16, 2, 16), dtype=complex)),
               dict(q, lnrho=np.full((16, 2, 16), np.nan)), dict(q, lnrho=np.full((16, 2, 16), np.inf)),
               dict(q, extra=np.zeros(1)), {k: v for k, v in q.items() if k != 'lnrho'}]
        for invalid in bad:
            for func in (C.field_norms, C.common_projection):
                with self.assertRaises(ValueError):
                    func(invalid)
        with self.assertRaises(ValueError):
            C.field_difference(q, field(32))
        with self.assertRaises(ValueError):
            C.epsilon_report(q, field(32))

    def test_invalid_common_grid_spec(self):
        q = field(16)
        for coarse, target in ((32, 32), (16, 8), (0, 32), (16, -1), (16.0, 32), (16, True)):
            with self.assertRaises(ValueError):
                C.common_projection(q, coarse_N=coarse, target_N=target)


if __name__ == '__main__':
    unittest.main(verbosity=2)
