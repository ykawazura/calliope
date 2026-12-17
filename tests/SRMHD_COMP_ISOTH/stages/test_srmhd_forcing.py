#!/usr/bin/env python3
"""Scientific tests of the independent forced map (run on TSUBAME)."""
import unittest
from unittest import mock
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gen_ic as G
import srmhd_rhs3d as S3
from check_stop_a6 import Stop
from srmhd_reg import RegMap
from srmhd_forcing import ForcedMap, project_transverse


class ForcingTests(unittest.TestCase):
    def setUp(self):
        self.g = G.Grid(8, 8, 8)
        self.theta = 0.3
        g = self.g
        rho = 1.0 + 0.05*np.cos(g.X+g.Y)
        v = (0.07*np.sin(g.Y), 0.06*np.cos(g.X), 0.02*np.sin(g.Z))
        B = (0.03*np.cos(g.Y), 0.02*np.sin(g.X), 0.7+0*g.X)
        lk, sk, bk = G.state_from_prim(g, self.theta, rho, v, B)
        self.u = np.array([lk, *sk, *bk])
        self.raw = np.array([g.fft(0.02*np.cos(g.X+g.Y+g.Z)),
                             g.fft(0.03*np.sin(g.X+g.Y+g.Z)),
                             g.fft(0.04*np.cos(g.Y))])

    def forced(self, **kw):
        kw.setdefault('forcing_k', lambda t: self.raw)
        return ForcedMap(self.g, self.theta, **kw)

    def test_projection_transverse_solenoidal_and_idempotent(self):
        g = self.g
        f = project_transverse(g, self.raw)
        np.testing.assert_allclose(g.kx*f[0]+g.ky*f[1]+g.kz*f[2], 0, atol=1e-17)
        np.testing.assert_array_equal(f[2], 0)
        np.testing.assert_allclose(project_transverse(g, f), f, atol=1e-17)
        self.assertGreater(float(np.max(np.abs(f))), 1e-4)

    def test_projection_hermitian_and_no_input_mutation(self):
        rng = np.random.default_rng(41)
        raw = np.array([self.g.fft(rng.normal(size=(8, 8, 8))) for _ in range(3)])
        before = raw.copy()
        f = project_transverse(self.g, raw)
        np.testing.assert_array_equal(raw, before)
        for c in f:
            np.testing.assert_allclose(self.g.fft(self.g.ifft(c)), c, atol=2e-17, rtol=1e-13)

    def test_projection_axis_and_nyquist_are_zero(self):
        g = self.g
        raw = np.ones((3, g.nkx, g.nkz, g.nky), dtype=complex)
        f = project_transverse(g, raw)
        np.testing.assert_array_equal(f[:, 0, :, 0], 0)
        np.testing.assert_array_equal(f[:, g.nlx//2, :, :], 0)
        np.testing.assert_array_equal(f[:, :, g.nlz//2, :], 0)
        np.testing.assert_array_equal(f[:, :, :, g.nly//2], 0)

    def test_projection_rejects_invalid_and_callback_contract(self):
        with self.assertRaises(ValueError):
            project_transverse(self.g, self.raw[0])
        bad = self.raw.copy()
        bad[0, 0, 0, 0] = np.nan
        with self.assertRaises(ValueError):
            project_transverse(self.g, bad)
        bad = np.zeros_like(self.raw)
        bad[1, 1, 0, 0] = 1j
        m = self.forced(forcing_k=lambda t: bad)
        with self.assertRaisesRegex(ValueError, 'Hermitian'):
            m.set_force_time(0)
        with self.assertRaises(ValueError):
            self.forced(forcing_k=3)
        with self.assertRaises(ValueError):
            self.forced().set_force_time(float('inf'))
        m = self.forced()
        with self.assertRaisesRegex(ValueError, 'set_force_time'):
            m.rhs(m.prim(self.u))

    def test_default_rjd_and_explicit_reg_off(self):
        m = self.forced()
        self.assertTrue(m.reg_on)
        self.assertEqual((m.sensor, m.form, m.C2), ('RJ', 'D', 0.5))
        self.assertFalse(self.forced(reg_on=False).reg_on)
        with self.assertRaises(ValueError):
            self.forced(reg_on=False, sensor='RJ')
        with self.assertRaises(ValueError):
            self.forced(reg_on=True, sensor=None)

    def test_force_off_exact_base_rhs_and_step(self):
        for reg in (False, True):
            base = RegMap(self.g, self.theta, sensor='RJ' if reg else None, form='D')
            m = self.forced(forcing_k=None, reg_on=reg)
            p = m.prim(self.u)
            a, b = base.rhs(p), m.rhs(p)
            for key in a:
                np.testing.assert_array_equal(a[key], b[key])
            ua, ba = base.step(p, 0, 1e-3)
            ub, bb = m.step(p, 0, 1e-3)
            np.testing.assert_array_equal(ua, ub)
            np.testing.assert_array_equal(ba, bb[:10])
            np.testing.assert_array_equal(bb[10:], 0)

    def test_force_off_run_preserves_old_columns(self):
        for reg in (False, True):
            base = RegMap(self.g, self.theta, sensor='RJ' if reg else None, form='D')
            m = self.forced(forcing_k=None, reg_on=reg)
            a, b = base.run(self.u, 1e-3, 2), m.run(self.u, 1e-3, 2)
            np.testing.assert_array_equal(a['u'], b['u'])
            np.testing.assert_array_equal(a['cons'], b['cons'])
            np.testing.assert_array_equal(a['budget'], b['budget'][:, :-5])
            np.testing.assert_array_equal(b['budget'][:, -5:], 0)

    def test_pointwise_heatbath_and_work_identity(self):
        m = self.forced(reg_on=False)
        p = m.prim(self.u)
        m.set_force_time(0)
        r = m.rhs(p)
        _, rS, _ = S3.drho_dU(m.h, p['rho'], p['v'], p['B'], p['W'])
        eS = S3.dE_dU(m.theta, p['rho'], p['v'], p['B'], p['W'])[1]
        vf = np.sum(p['v']*r['force'], axis=0)
        direct = np.sum(eS*r['force'], axis=0)
        den = 1+m.theta*p['W']**2*np.sum(p['v']*rS, axis=0)
        np.testing.assert_allclose(1-np.sum(p['v']*eS, axis=0), den/p['W']**2,
                                   rtol=3e-15, atol=3e-16)
        qW = r['q_force']*p['W']
        # Independent chain rule: forcing plus bath momentum, minus bath energy.
        lhs = direct + qW*np.sum(eS*p['v'], axis=0) - qW
        np.testing.assert_allclose(lhs, vf, atol=2e-18, rtol=3e-13)
        np.testing.assert_allclose(r['q_force'],
                                   -m.theta*p['W']*np.sum(rS*r['force'], axis=0)/den,
                                   rtol=2e-15, atol=1e-20)
        self.assertGreater(float(np.max(np.abs(direct-vf))), 1e-6)

    def test_rhs_increment_and_filtered_force(self):
        g = self.g
        # Retain a non-Nyquist high mode in the public projector; only the
        # equation's momentum mask removes it from closure and diagnostics.
        raw = self.raw + np.array([g.fft(np.cos(3*g.Y)), g.fft(0*g.X), g.fft(0*g.X)])
        m = self.forced(reg_on=False, forcing_k=lambda t: raw)
        p = m.prim(self.u)
        base = RegMap(g, self.theta).rhs(p)
        m.set_force_time(0)
        r = m.rhs(p)
        self.assertGreater(abs(r['force_k'][0, 0, 0, 3]), 0.4)
        np.testing.assert_allclose(g.fft(r['force'][0])[0, 0, 3], 0, atol=1e-17)
        for i in range(3):
            want = r['force_k'][i] + g.fft(r['q_force']*p['W']*p['v'][i])
            np.testing.assert_allclose(r['exp'][i+1]-base['exp'][i+1], want, atol=2e-17)
        np.testing.assert_array_equal(r['exp'][0], base['exp'][0])
        np.testing.assert_array_equal(r['exp'][4:], base['exp'][4:])
        np.testing.assert_allclose(r['q']-base['q'], r['q_force'], atol=1e-18)
        self.assertAlmostEqual(r['qW']-base['qW'], float(np.sum(r['q_force']*p['W']))*g.dV)

    def test_unfiltered_momentum_uses_unfiltered_force(self):
        g = self.g
        raw = np.array([g.fft(np.cos(3*g.Y)), g.fft(0*g.X), g.fft(0*g.X)])
        m = self.forced(reg_on=False, forcing_k=lambda t: raw, filters=(False, False, True))
        m.set_force_time(0)
        r = m.rhs(m.prim(self.u))
        np.testing.assert_allclose(r['force'][0], np.cos(3*g.Y), atol=1e-14)

    def test_active_rjd_is_not_used_in_force_closure(self):
        g = self.g
        lk, sk, bk = G.state_from_prim(g, self.theta, np.exp(1.2*np.cos(g.X)),
                                     (0.03*np.sin(g.Y), 0*g.X, 0*g.X), (0*g.X, 0*g.X, 0.7+0*g.X))
        m = self.forced()
        p = m.prim(np.array([lk, *sk, *bk]))
        m.set_force_time(0)
        r = m.rhs(p)
        base = RegMap(g, self.theta, sensor='RJ', form='D').rhs(p)
        self.assertGreater(float(np.max(m.viscosity(p))), 0)
        np.testing.assert_array_equal(r['reg'], base['reg'])
        np.testing.assert_allclose(r['q']-base['q'], r['q_force'], atol=1e-18)
        np.testing.assert_allclose(m.stage_budget(p, r)[8:10], m.reg_budget(p, base['reg']),
                                   atol=1e-17)

    def test_direct_energy_gradient_by_independent_finite_difference(self):
        m = self.forced(reg_on=False)
        p = m.prim(self.u)
        m.set_force_time(0)
        r = m.rhs(p)
        f = r['force']
        def energy_of_momentum(S):
            rho, v, W, _, ok = S3.recover(m.h, p['D'], S, p['B'])
            self.assertTrue(ok.all())
            B2 = np.sum(p['B']**2, axis=0)
            vB = np.sum(v*p['B'], axis=0)
            # Primitive lab energy, independently of dE_dU/energy functions.
            return m.h*rho*W**2 - m.theta*rho + 0.5*(B2 + B2*np.sum(v*v, axis=0)-vB*vB)
        delta = 1e-4
        fd = (energy_of_momentum(p['S']+delta*f)-energy_of_momentum(p['S']-delta*f))/(2*delta)
        eS = S3.dE_dU(m.theta, p['rho'], p['v'], p['B'], p['W'])[1]
        np.testing.assert_allclose(fd, np.sum(eS*f, axis=0), rtol=1e-6, atol=6e-12)

    def test_callback_timing_cache_and_no_state_argument(self):
        calls = []
        def force(time):
            calls.append(time)
            return self.raw*(1+time)
        m = self.forced(forcing_k=force)
        # Physical tt is independent of integrating-factor tsc at restart.
        out = m.run(self.u, 0.003, 2, tt=1.0, tsc=0.0)
        np.testing.assert_allclose(calls, [1.0, 1.002, 1.003, 1.005], atol=1e-15, rtol=0)
        self.assertEqual(out['cons'].shape, (3, 27))
        self.assertEqual(out['budget'].shape, (2, 27))
        self.assertTrue(np.isfinite(out['u']).all())
        calls.clear()
        m.run(self.u, 0.003, 1, tt=1.0, tsc=7.0, tstate=4.0)
        np.testing.assert_allclose(calls, [4.0, 4.002], atol=1e-15, rtol=0)

    def test_budget_schema_and_signed_work(self):
        for reg in (False, True):
            m = self.forced(reg_on=reg)
            p = m.prim(self.u)
            m.set_force_time(0)
            r = m.rhs(p)
            b = m.stage_budget(p, r)
            self.assertEqual(b.shape, (15,))
            f, v = r['force'], p['v']
            self.assertAlmostEqual(b[11], float(np.sum(v*f))*m.dV)
            np.testing.assert_allclose(b[12:], np.sum(f, axis=(1, 2, 3))*m.dV, atol=1e-17)
            mo = m.monitors(p)
            row = m.budget_row(0, 0.1, mo, mo, b)
            self.assertEqual(len(row), 27 if reg else 25)
            np.testing.assert_array_equal(row[-5:], b[10:])
            self.assertEqual(row[9], b[2]-b[3])  # old res_N retained
            reversed_m = self.forced(reg_on=reg, forcing_k=lambda t: -self.raw)
            reversed_m.set_force_time(0)
            br = reversed_m.stage_budget(p, reversed_m.rhs(p))
            np.testing.assert_allclose(br[10:], -b[10:], atol=1e-17)

    def test_checked_stop_propagates_without_consuming_force(self):
        calls = []
        m = self.forced(forcing_k=lambda t: calls.append(t) or self.raw)
        bad = self.u.copy()
        bad[0, 0, 0, 0] = 101
        with self.assertRaises(Stop):
            m.run(bad, 1e-3, 1)
        self.assertEqual(calls, [])
        with mock.patch.object(m, 'prim', side_effect=Stop('stage failure')):
            with self.assertRaises(Stop):
                m.step(ForcedMap(self.g, self.theta).prim(self.u), 0, 1e-3)
        self.assertEqual(m.stage, 1)


if __name__ == '__main__':
    unittest.main()
