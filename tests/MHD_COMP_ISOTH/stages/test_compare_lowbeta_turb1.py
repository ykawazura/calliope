#!/usr/bin/env python3
"""Synthetic fixtures for compare_lowbeta_turb1.py (no Fortran and no run data required)."""
import tempfile
import unittest
from pathlib import Path

import numpy as np

import compare_lowbeta_turb1 as cl

V = cl.VOLUME


def cons_table(t, e, rho_min):
    """conservation.dat rows whose E gives the normalized energy e (20 columns)."""
    a = np.zeros((len(t), 20))
    a[:, 0] = t
    a[:, 1] = 1e-3
    a[:, 2] = V
    a[:, 9] = -cl.CS**2 * V
    a[:, 10] = V * (cl.B0**2 / 2 - cl.CS**2) + cl.CS**2 * V * np.asarray(e)
    a[:, 11] = rho_min
    return a


def cfl_table(t, dt):
    a = np.zeros((len(t), 17))
    a[:, 0] = t
    a[:, 1] = dt
    return a


def write(path, a):
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(path, a, header='synthetic')


class CompareTurb1Tests(unittest.TestCase):
    def test_normalized_energy_starts_at_one(self):
        t = np.linspace(0, 1, 11)
        e = cl.normalized_energy(cons_table(t, 1 - 0.3 * t, 1.0))
        self.assertAlmostEqual(e[0], 1.0, places=14)
        self.assertAlmostEqual(e[-1], 0.7, places=12)

    def test_normalized_energy_rejects_wrong_reference(self):
        a = cons_table(np.linspace(0, 1, 5), np.ones(5), 1.0)
        a[0, 10] += 0.01 * V
        with self.assertRaises(ValueError):
            cl.normalized_energy(a)

    def test_pair_differences(self):
        tc = np.linspace(0, 2 * np.pi, 6001)
        tg = np.linspace(0, 2 * np.pi, 201)
        ec = 1 - 0.1 * tc
        eg = 1 - 0.1 * tg + 0.01 * tg
        rc, rg = 1 - 0.05 * tc, (1 - 0.05 * tg) * (1 + 0.002 * tg)
        r = cl.compare_pair(cons_table(tc, ec, rc), cons_table(tg, eg, rg),
                            cfl_table(tc, 1e-3), cfl_table(tg, 2e-3))
        self.assertEqual(r['samples'], 201)
        self.assertAlmostEqual(r['max_abs_de'], 0.02 * np.pi, places=10)
        self.assertAlmostEqual(r['t_max_abs_de_over_tau0'], 2.0, places=12)
        self.assertAlmostEqual(r['abs_de_last_common'], 0.02 * np.pi, places=10)
        self.assertAlmostEqual(r['max_rel_drho_min'], 0.004 * np.pi, places=10)
        self.assertLess(r['interp_error_bound_e'], 1e-14)
        self.assertEqual(r['dt']['cpu']['steps'], 6001)
        self.assertEqual(r['dt']['gpu']['dt_initial'], 2e-3)

    def test_common_window_stops_at_earlier_end(self):
        tc = np.linspace(0, 1.0, 101)
        tg = np.linspace(0, 1.2, 13)
        r = cl.compare_pair(cons_table(tc, np.ones(101), 1.0), cons_table(tg, np.ones(13), 1.0),
                            cfl_table(tc, 1e-2), cfl_table(tg, 1e-1))
        self.assertEqual(r['samples'], 11)
        self.assertAlmostEqual(r['t_last_common_over_tau0'], 1.0 / cl.TAU0, places=12)
        self.assertEqual(r['max_abs_de'], 0.0)

    def test_interp_error_bound_quadratic(self):
        h = 0.01
        t = np.arange(0, 1 + h / 2, h)
        self.assertAlmostEqual(cl.interp_error_bound(t, t**2), h * h / 4, places=12)

    def test_table_drops_repeated_time_and_rejects_decrease(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / 'cfl.dat'
            write(p, cfl_table(np.array([0.0, 0.1, 0.1, 0.2]), np.array([1, 2, 3, 4.0])))
            a = cl.table(p, 17)
            self.assertEqual(a[:, 0].tolist(), [0.0, 0.1, 0.2])
            self.assertEqual(a[1, 1], 3.0)
            write(p, cfl_table(np.array([0.0, 0.2, 0.1]), np.ones(3)))
            with self.assertRaises(ValueError):
                cl.table(p, 17)

    def test_compare_ic(self):
        with tempfile.TemporaryDirectory() as d:
            a, b = Path(d) / 'a', Path(d) / 'b'
            a.mkdir()
            b.mkdir()
            x = np.array([1 + 1j, 2 - 1j, 0.5j])
            x.tofile(a / 'mx.dat')
            y = x.copy()
            y[1] = np.nextafter(2.0, 3.0) - 1j  # one ulp at 2
            y.tofile(b / 'mx.dat')
            x.tofile(a / 'bx.dat')
            x.tofile(b / 'bx.dat')
            (a / 'time.dat').write_text('t\n0\n')
            r = cl.compare_ic(a, b)
            self.assertTrue(r['bx']['bitwise'])
            self.assertFalse(r['mx']['bitwise'])
            self.assertLess(r['mx']['max_abs_diff'], 1e-15)
            self.assertNotIn('time', r)

    def test_compare_end_to_end(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            tc = np.linspace(0, 2 * np.pi, 2001)
            tg = np.linspace(0, 2 * np.pi, 201)
            for n, slope, drift in ((64, 0.1, 0.001), (128, 0.08, 0.0)):
                write(root / 'cpu' / ('N%d' % n) / 'conservation.dat', cons_table(tc, 1 - slope * tc, 1.0))
                write(root / 'gpu' / ('N%d' % n) / 'conservation.dat',
                      cons_table(tg, 1 - slope * tg + drift * tg, 1.0))
                write(root / 'cpu' / ('N%d' % n) / 'cfl.dat', cfl_table(tc, 1e-3))
                write(root / 'gpu' / ('N%d' % n) / 'cfl.dat', cfl_table(tg, 1e-3))
            r = cl.compare(root)
            self.assertAlmostEqual(r['cases']['N64']['max_abs_de'], 0.002 * np.pi, places=10)
            self.assertAlmostEqual(r['cases']['N128']['max_abs_de'], 0.0, places=12)
            self.assertAlmostEqual(r['resolution_cpu']['abs_diff'], 0.04 * np.pi, places=10)
            self.assertAlmostEqual(r['resolution_gpu']['abs_diff'], 0.038 * np.pi, places=10)
            self.assertAlmostEqual(r['cases']['N64']['ratio_max_abs_de_to_gpu_resolution_diff'], 1 / 19, places=10)
            # A wrong reference energy is refused.
            a = cons_table(tc, 1 - 0.1 * tc, 1.0)
            a[:, 10] += 0.03 * V
            write(root / 'cpu' / 'N64' / 'conservation.dat', a)
            with self.assertRaises(ValueError):
                cl.compare(root)


if __name__ == '__main__':
    unittest.main()
