#!/usr/bin/env python3
"""Checks of srmhd_ref.py against independent formulas (python3 -m unittest test_srmhd_ref)."""
import math
import unittest

import mpmath as mp
import numpy as np

import srmhd_ref as R


def rest_state(theta, sigma, angle, rho=1.0):
    """Uniform state at rest with B in the x-y plane at the given angle to x."""
    Bm = math.sqrt(sigma*rho*R.enthalpy(theta))
    return rho, (0.0, 0.0, 0.0), (Bm*math.cos(angle), Bm*math.sin(angle), 0.0)


def sorted_real(lam):
    return np.sort(lam.real)


class EOSTests(unittest.TestCase):
    def test_enthalpy_and_sound_speed(self):
        for th in (0.01, 1.0, 100.0):
            h = R.enthalpy(th)
            self.assertEqual(h, 1 + 4*th)
            # eps = 3 Theta, p = Theta rho: h = 1 + eps + p/rho
            self.assertAlmostEqual(h, 1 + 3*th + th, places=14)
            self.assertAlmostEqual(R.sound_speed2(th), th/(1 + 4*th), places=15)
        self.assertAlmostEqual(math.sqrt(R.sound_speed2(1.0)), 1/math.sqrt(5), places=15)

    def test_hot_and_cold_cases(self):
        # hot: Theta = 1, sigma0 = 10 -> h0 = w0 = 5, B0^2 = 50, beta0 = 2 p/B^2 = 0.04
        th, sig = 1.0, 10.0
        h = R.enthalpy(th)
        self.assertEqual((h, sig*h, 2*th/(sig*h)), (5.0, 50.0, 0.04))
        self.assertAlmostEqual(math.sqrt(R.alfven_speed2(sig)), math.sqrt(10/11), places=15)
        # cold: Theta = 0.01, sigma0 = 10 -> B0^2 = 10.4, beta0 = 0.02/10.4
        th = 0.01
        self.assertAlmostEqual(sig*R.enthalpy(th), 10.4, places=13)
        self.assertAlmostEqual(2*th/(sig*R.enthalpy(th)), 1.923076923076923e-3, places=15)


class ConversionTests(unittest.TestCase):
    def test_momentum_is_wW2v_plus_ExB(self):
        th, rho, v, B = 1.0, 0.7, (0.3, -0.5, 0.2), (2.0, -1.0, 3.0)
        D, S, En = R.prim_to_cons(th, rho, v, B)
        W2 = 1/(1 - R.dot(v, v))
        w = rho*R.enthalpy(th)
        E = tuple(-c for c in R.cross(v, B))
        ExB = R.cross(E, B)
        for i in range(3):
            self.assertAlmostEqual(S[i], w*W2*v[i] + ExB[i], places=13)
        self.assertAlmostEqual(D, rho*math.sqrt(W2), places=15)
        self.assertAlmostEqual(En, w*W2 - th*rho + (R.dot(E, E) + R.dot(B, B))/2, places=12)

    def test_flux_is_rotation_covariant(self):
        """F_x of a state equals the rotated F_y of the rotated state (x -> y, y -> -x)."""
        th, rho, v, B = 0.3, 1.2, (0.4, 0.1, -0.3), (1.5, 0.5, -2.0)
        fx = R.flux_x(th, rho, v, B)
        rot = lambda a: (-a[1], a[0], a[2])  # rotate by +90 deg about z: x -> y
        vr, Br = rot(v), rot(B)
        # F_y of the rotated state, from the definition
        h = R.enthalpy(th)
        W2 = 1/(1 - R.dot(vr, vr))
        E = tuple(-c for c in R.cross(vr, Br))
        pt = th*rho + (R.dot(E, E) + R.dot(Br, Br))/2
        Ty = [h*rho*W2*vr[1]*vr[i] - E[1]*E[i] - Br[1]*Br[i] + (pt if i == 1 else 0) for i in range(3)]
        self.assertAlmostEqual(fx[1], Ty[1], places=12)       # T^xx -> T^yy
        self.assertAlmostEqual(fx[2], -Ty[0], places=12)      # T^xy -> -T^yx
        self.assertAlmostEqual(fx[3], Ty[2], places=12)       # T^xz -> T^yz


class LinearSpeedTests(unittest.TestCase):
    def test_rest_state_speeds_match_formula(self):
        for th in (0.01, 1.0, 100.0):
            for sig in (0.1, 1.0, 10.0, 100.0):
                for ang in (0.0, 0.3, math.pi/4, 1.2, math.pi/2):
                    rho, v, B = rest_state(th, sig, ang)
                    lam, _ = R.eigensystem(th, rho, v, B)
                    self.assertLess(np.max(np.abs(lam.imag)), 1e-12)
                    slow, fast = R.magnetosonic_speeds(th, sig, ang)
                    alf = math.sqrt(R.alfven_speed2(sig))*abs(math.cos(ang))
                    want = np.sort([-fast, -alf, -slow, slow, alf, fast])
                    np.testing.assert_allclose(sorted_real(lam), want, atol=2e-8, rtol=1e-10)

    def test_isothermal_sound_speed_not_theta_over_1p3theta(self):
        th = 1.0
        rho, v, B = 1.0, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)
        lam, _ = R.eigensystem(th, rho, v, B)
        self.assertAlmostEqual(np.max(lam.real), math.sqrt(th/(1 + 4*th)), places=12)
        self.assertGreater(abs(np.max(lam.real) - math.sqrt(th/(1 + 3*th))), 0.05)

    def test_comoving_bath_gives_relativistic_velocity_addition(self):
        for th in (0.01, 1.0, 100.0):
            a = math.sqrt(R.sound_speed2(th))
            for vx in (-0.9, 0.3, 0.99):
                lam, _ = R.eigensystem(th, 1.0, (vx, 0.0, 0.0), (0.0, 0.0, 0.0), 'comoving')
                want = sorted([(vx + a)/(1 + vx*a), (vx - a)/(1 - vx*a)])
                lr = sorted_real(lam)
                self.assertAlmostEqual(lr[0], want[0], places=10)
                self.assertAlmostEqual(lr[-1], want[1], places=10)

    def test_lab_bath_breaks_velocity_addition(self):
        th, vx = 1.0, 0.9
        a = math.sqrt(R.sound_speed2(th))
        lam, _ = R.eigensystem(th, 1.0, (vx, 0.0, 0.0), (0.0, 0.0, 0.0), 'lab')
        self.assertGreater(abs(np.max(lam.real) - (vx + a)/(1 + vx*a)), 1e-3)

    def test_alfven_speed_in_moving_frame(self):
        """Boosted uniform state along B: Alfven speeds are (vx +- vA)/(1 +- vx vA) (both baths agree, q = 0)."""
        th, sig, vx = 1.0, 10.0, 0.6
        rho, _, B = rest_state(th, sig, 0.0)
        # boost along x leaves B_x unchanged and gives the comoving sigma of the rest state
        lam, _ = R.eigensystem(th, rho, (vx, 0.0, 0.0), B, 'comoving')
        vA = math.sqrt(R.alfven_speed2(sig))
        lr = sorted_real(lam)
        for s in (+1, -1):
            want = (vx + s*vA)/(1 + s*vx*vA)
            self.assertLess(np.min(np.abs(lr - want)), 1e-9)


class HyperbolicityTests(unittest.TestCase):
    def test_comoving_bath_real_and_subluminal(self):
        out = R.scan_hyperbolicity(3000, seed=7)['comoving']
        self.assertEqual(out['n_complex'], 0)
        self.assertLess(out['max_abs'], 1.0)


class RecoveryTests(unittest.TestCase):
    def check(self, th, rho, v, B, rtol):
        D, S, Bf = R.cons_rounded(th, rho, v, B)
        r = R.recover(th, D, S, Bf)
        self.assertTrue(r['ok'])
        rr, vr, yr = R.recover_mp(th, D, S, Bf)
        W = float(mp.sqrt(1 + yr))
        u_ref = np.array([W*float(c) for c in vr])
        u = np.array([r['W']*c for c in r['v']])
        scale = max(np.linalg.norm(u_ref), 1e-300)
        self.assertLessEqual(abs(r['rho'] - float(rr))/float(rr), rtol, (th, rho, v, B))
        self.assertLessEqual(np.linalg.norm(u - u_ref)/scale, rtol, (th, rho, v, B))
        self.assertLess(R.dot(r['v'], r['v']), 1.0)
        return r['nit']

    def test_special_states(self):
        nits = [self.check(*s, rtol=1e-12) for s in R.special_states()]
        self.assertLessEqual(max(nits), 30)

    def test_random_states(self):
        th, rho, v, B = R.random_states(400, seed=11)
        nits = [self.check(float(th[i]), float(rho[i]), tuple(v[:, i]), tuple(B[:, i]), rtol=1e-11)
                for i in range(400)]
        self.assertLessEqual(max(nits), 30)

    def test_rejects_bad_input(self):
        self.assertFalse(R.recover(1.0, -1.0, (0, 0, 0), (0, 0, 0))['ok'])
        self.assertFalse(R.recover(1.0, 1.0, (float('nan'), 0, 0), (0, 0, 0))['ok'])

    def test_drho_dU_three_ways(self):
        """Analytic d rho/dU equals the inverse complex-step Jacobian and the mpmath differences of the recovery."""
        states = [(1.0, 1.3, (0.2, -0.4, 0.1), (3.0, 1.0, -2.0)), (0.01, 0.5, (0.9, 0.1, 0.0), (10.0, 0.0, 0.0)),
                  (100.0, 2.0, (0.0, 0.0, 0.99), (0.0, 0.0, 300.0)), (1.0, 1.0, (0.3, 0.0, 0.0), (0.0, 0.0, 0.0))]
        th, r, v, B = R.random_states(20, seed=5)
        states += [(float(th[i]), float(r[i]), tuple(v[:, i]), tuple(B[:, i])) for i in range(20)]
        for st in states:
            a, b = R.drho_dU(*st), R.drho_dU_cs(*st)
            fa = np.array([a[0], *a[1], *a[2]])
            fb = np.array([b[0], *b[1], *b[2]])
            self.assertLess(np.max(np.abs(fa - fb))/np.max(np.abs(fb)), 1e-12, st)
        for st in states[:4]:
            D, S, Bf = R.cons_rounded(*st)
            a = R.drho_dU(*st)
            fa = np.array([a[0], *a[1], *a[2]])
            fc = np.array(R.drho_dU_mp(st[0], D, S, Bf))
            self.assertLess(np.max(np.abs(fa - fc))/np.max(np.abs(fc)), 1e-12, st)

    def test_hydro_limit_of_drho_dS(self):
        """B = 0: d rho/dS = -v/(h W^2), so the bath factor is 1 - Theta v^2/h in (1 - Theta/h, 1]."""
        th, rho, v = 1.0, 0.8, (0.5, -0.2, 0.3)
        _, dS, _ = R.drho_dU(th, rho, v, (0.0, 0.0, 0.0))
        W2 = 1/(1 - R.dot(v, v))
        for i in range(3):
            self.assertAlmostEqual(dS[i], -v[i]/(R.enthalpy(th)*W2), places=15)
        self.assertAlmostEqual(R.bath_coefficient(th, rho, v, (0, 0, 0)), 1 - th*R.dot(v, v)/R.enthalpy(th),
                               places=15)

    def test_bath_coefficient_range(self):
        th, r, v, B = R.random_states(3000, seed=13)
        c = np.array([R.bath_coefficient(float(th[i]), float(r[i]), tuple(v[:, i]), tuple(B[:, i]))
                      for i in range(3000)])
        self.assertGreater(c.min(), 0.75)
        self.assertLessEqual(c.max(), 1.0 + 1e-15)


class CPAlfvenTests(unittest.TestCase):
    def test_exact_solution(self):
        """F(phi) - V U(phi) is constant along the wave, so U(x - V t) solves d_t U + d_x F = 0 with q = 0."""
        for th, sig, eta in ((1.0, 10.0, 0.1), (1.0, 10.0, 1.0), (0.01, 10.0, 3.0), (1.0, 100.0, 0.3)):
            rho = 1.0
            B0 = math.sqrt(sig*rho*R.enthalpy(th))
            V = R.cp_alfven_speed(th, rho, B0, eta)
            phi = np.linspace(0, 2*np.pi, 17)
            rr, v, B = R.cp_alfven_fields(th, rho, B0, eta, phi)
            D, S, _ = R.prim_to_cons(th, rr, v, B)
            U = np.array([D, *S, B[0], B[1], B[2]])
            F = np.array(R.flux_x(th, rr, v, B))
            G = F - V*U
            scale = np.max(np.abs(F)) + np.max(np.abs(U))
            self.assertLess(np.max(np.ptp(G, axis=1))/scale, 1e-14, (th, sig, eta))
            self.assertLess(np.max(v[1]**2 + v[2]**2), 1.0)
            # small amplitude: V -> vA
            if eta == 0.1:
                self.assertAlmostEqual(V, math.sqrt(R.alfven_speed2(sig)), places=2)


if __name__ == '__main__':
    unittest.main()
