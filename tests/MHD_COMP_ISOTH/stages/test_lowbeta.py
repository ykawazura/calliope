#!/usr/bin/env python3
"""Synthetic physical fixtures for the low-beta analyzer (no Fortran required)."""
import json
import math
import tempfile
import unittest
from pathlib import Path

import numpy as np

import analyze_lowbeta as al
import gen_ic
from gen_stage4 import cp_basis, cp_fields
from isoth_case import write_case


def fixture(path, beta=0.01, n_p=400, N=16, batch='cp', t_fraction=1.0):
    path = Path(path)
    cs = math.sqrt(beta/2)
    g = gen_ic.Grid(N, 2, N)
    kvec = [1, 0, 1]
    basis = cp_basis(kvec)
    amp = 0.1*cs
    T = 2*np.pi/np.linalg.norm(kvec)
    dt = T/n_p
    t = T*t_fraction
    info = dict(batch=batch, beta0=beta, cs=cs, Ms=0.1, urms=amp, dB_rms=amp,
                B0=1.0, nl=list(g.nl), N=N, kvec=kvec, basis=[v.tolist() for v in basis],
                amp=amp, T=T, n_p=n_p, nper=1, setting='default', t_end=T,
                nrun=n_p, nproc=1)
    write_case(path, nproc=1, box=dict(nlx=N, nly=2, nlz=N),
               phys=dict(beta0=beta), time=dict(dt=dt, nstep=n_p))
    (path / 'case.json').write_text(json.dumps(info))
    initial = cp_fields(g, kvec, amp, basis)
    gen_ic.write_restart(path / 'ic', g, *gen_ic.state_from_real(g, *initial))
    z = -1j*np.linalg.norm(kvec)*dt
    Rn = (1 + z + z*z/2 + z*z*z/6)**round(t/dt)
    _, u, b = cp_fields(g, kvec, amp, basis, t=-np.angle(Rn)/np.linalg.norm(kvec))
    u = tuple(abs(Rn)*v for v in u)
    b = tuple(basis[0][d] + abs(Rn)*(b[d]-basis[0][d]) for d in range(3))
    final = gen_ic.state_from_real(g, g.zeros(), u, b)
    gen_ic.write_restart(path / 'restart', g, *final, tt=t)
    steps = round(t/dt)
    volume = g.Lx*g.Ly*g.Lz
    cons = np.zeros((steps+1, 20))
    cons[:, 0] = np.arange(steps+1)*dt
    cons[:, 1] = dt
    cons[:, 2] = volume
    cons[:, 7] = volume*0.5*amp*amp
    cons[:, 8] = volume*(0.5+0.5*amp*amp)
    cons[:, 10] = cons[:, 7] + cons[:, 8]
    cons[:, 11:13] = 1.0
    # advance.F90: stage 1 writes one CFL row per step; its final stage-0
    # monitor adds conservation/budget output without adding a CFL row.
    cfl = np.zeros((steps, 17))
    cfl[:, 0] = np.arange(steps)*dt
    cfl[:, 1] = dt
    cfl[:, 2:4] = 2*dt
    cfl[:, 15] = 1
    budget = np.zeros((steps, 30))
    budget[:, 0] = np.arange(steps)*dt
    budget[:, 1] = dt
    budget[:, 18:20] = cons[0, 10]
    for name, tab in (('conservation.dat', cons), ('cfl.dat', cfl), ('budget.dat', budget)):
        np.savetxt(path / name, tab, fmt='%.17e')
    (path / 'exit_status').write_text('exit 0\n')
    (path / 'calliope.out.err').write_text('wall 20.0 s\n')
    return path, info


class LowBetaAnalysisTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)

    def tearDown(self):
        self.temp.cleanup()

    def test_exact_rk3_lowbeta_fixture_passes(self):
        path, _ = fixture(self.root / 'cp')
        r = al.analyze_case(path)
        self.assertTrue(r['ok'], r)
        self.assertLess(r['cp']['rk3_prediction_error'], 1e-12)
        self.assertGreater(r['cp']['exact_error'], 1e-8)
        self.assertLess(r['cp']['amplitude_error'], 0)
        self.assertEqual(r['timing']['completed_steps'], 400)
        self.assertAlmostEqual(r['timing']['wall_per_step'], 0.05)

    def test_physical_metadata_detects_unscaled_velocity(self):
        path, info = fixture(self.root / 'wrong')
        info['Ms'] = 1.0
        (path / 'case.json').write_text(json.dumps(info))
        r = al.selfcheck_initial(path)
        self.assertFalse(r['ok'])
        self.assertFalse(r['checks']['Ms'])

    def test_exit_zero_does_not_make_short_run_complete(self):
        path, _ = fixture(self.root / 'short', t_fraction=0.5)
        r = al.analyze_case(path)
        self.assertFalse(r['complete'])
        self.assertFalse(r['ok'])
        self.assertEqual(r['outcome'], 'incomplete')

    def test_failed_read_of_absent_optional_group_is_ignored(self):
        path, _ = fixture(self.root / 'optional_group')
        (path / 'calliope.out.std').write_text('Reading force_parameters failed\n')
        r = al.analyze_case(path)
        self.assertEqual(r['namelist_errors'], [])
        self.assertTrue(r['complete'])
        self.assertTrue(r['ok'])

    def test_failed_read_of_explicit_group_prevents_completion(self):
        path, _ = fixture(self.root / 'bad_group')
        (path / 'calliope.out.std').write_text('Reading physical_parameters failed\n')
        r = al.analyze_case(path)
        self.assertEqual(r['namelist_errors'], ['physical_parameters'])
        self.assertFalse(r['complete'])
        self.assertFalse(r['ok'])

    def test_nan_diagnostics_fail_without_json_nan(self):
        path, _ = fixture(self.root / 'nan')
        a = np.loadtxt(path / 'cfl.dat')
        a[3, 2] = np.nan
        np.savetxt(path / 'cfl.dat', a)
        r = al.analyze_case(path)
        self.assertFalse(r['finite_tables'])
        self.assertEqual(r['outcome'], 'fail')
        json.dumps(r, allow_nan=False)

    def test_underflow_density_is_not_a_valid_restart(self):
        path, _ = fixture(self.root / 'rho')
        g = al.grid_of(path)
        lk, mk, bk, t = gen_ic.read_restart(path / 'restart', g)
        lk = g.fft(g.zeros() - 1000)
        gen_ic.write_restart(path / 'restart', g, lk, mk, bk, tt=t)
        r = al.analyze_case(path)
        self.assertEqual(r['outcome'], 'fail')
        self.assertFalse(r['final']['positive_density'])

    def test_chunks_are_accumulated_and_gaps_detected(self):
        path, _ = fixture(self.root / 'chunks', batch='turb')
        chunk = path / 'chunk_1'
        chunk.mkdir()
        for name in ('conservation.dat', 'cfl.dat', 'budget.dat'):
            a = np.loadtxt(path / name)
            split = 200
            np.savetxt(chunk / name, a[:split], fmt='%.17e')
            np.savetxt(path / name, a[split:], fmt='%.17e')
        r = al.analyze_case(path)
        self.assertTrue(r['complete'], r)
        self.assertTrue(r['ok'], r)
        self.assertEqual(r['budget']['completed_steps'], 400)
        a = np.loadtxt(path / 'budget.dat')
        np.savetxt(path / 'budget.dat', a[1:])
        r = al.analyze_case(path)
        self.assertFalse(r['complete'])
        self.assertFalse(r['budget']['contiguous'])

    def test_mass_drift_is_reported_not_a_turbulence_failure(self):
        path, _ = fixture(self.root / 'mass', batch='turb')
        a = np.loadtxt(path / 'conservation.dat')
        a[:, 2] *= np.linspace(1, 1.00001, len(a))
        np.savetxt(path / 'conservation.dat', a)
        r = al.analyze_case(path)
        self.assertTrue(r['ok'], r)
        self.assertGreater(r['conservation']['mass_relative_drift'], 1e-6)

    def test_budget_identity_failure_is_detected(self):
        path, _ = fixture(self.root / 'residual', batch='turb')
        a = np.loadtxt(path / 'budget.dat')
        a[20, 25] = 1e-7
        np.savetxt(path / 'budget.dat', a)
        r = al.analyze_case(path)
        self.assertTrue(r['complete'])
        self.assertFalse(r['ok'])
        self.assertFalse(r['checks']['budget_identity'])

    def test_missing_or_truncated_cfl_is_incomplete(self):
        path, _ = fixture(self.root / 'missing_cfl')
        a = np.loadtxt(path / 'cfl.dat')
        # Keep the final sample: coverage must detect a missing interior row.
        np.savetxt(path / 'cfl.dat', np.delete(a, 10, axis=0))
        r = al.analyze_case(path)
        self.assertFalse(r['complete'])
        self.assertFalse(r['cfl_coverage'])
        (path / 'cfl.dat').unlink()
        r = al.analyze_case(path)
        self.assertFalse(r['complete'])
        self.assertEqual(r['missing_diagnostics'], ['cfl'])

    def test_cfl_ends_at_last_step_start_as_in_fortran(self):
        path, info = fixture(self.root / 'fortran_cfl')
        cfl = np.loadtxt(path / 'cfl.dat')
        budget = np.loadtxt(path / 'budget.dat')
        self.assertEqual(len(cfl), len(budget))
        self.assertLess(cfl[-1, 0], info['t_end'])
        self.assertAlmostEqual(cfl[-1, 0]+cfl[-1, 1], info['t_end'])
        self.assertTrue(al.analyze_case(path)['complete'])
        # A missing last-step CFL row must still invalidate coverage.
        np.savetxt(path / 'cfl.dat', cfl[:-1])
        self.assertFalse(al.analyze_case(path)['complete'])

    def test_turbulence_divergence_and_dt_checks(self):
        path, _ = fixture(self.root / 'divB', batch='turb')
        a = np.loadtxt(path / 'conservation.dat')
        a[10, 19] = 1e-8
        np.savetxt(path / 'conservation.dat', a)
        b = np.loadtxt(path / 'cfl.dat')
        b[10, 2:4] = b[10, 1]/1.1
        np.savetxt(path / 'cfl.dat', b)
        r = al.analyze_case(path)
        self.assertTrue(r['complete'])
        self.assertFalse(r['checks']['divB'])
        self.assertFalse(r['checks']['cfl'])

    def test_calibration_dt_changed_is_measurement_not_pass(self):
        path, info = fixture(self.root / 'calib', batch='calib', t_fraction=0.5)
        info['t_end'] = None
        (path / 'case.json').write_text(json.dumps(info))
        (path / 'exit_status').write_text('dt_changed\n')
        r = al.analyze_case(path)
        self.assertEqual(r['outcome'], 'measured')
        self.assertFalse(r['complete'])
        self.assertFalse(r['ok'])

    def test_cp_time_order_and_resolution_checks(self):
        for setting in ('ideal', 'default'):
            for N, np_ in ((16, 400), (16, 800), (16, 1600), (32, 400)):
                path, info = fixture(self.root / ('N%d_%s_p%d' % (N, setting, np_)), N=N, n_p=np_)
                info['setting'] = setting
                (path / 'case.json').write_text(json.dumps(info))
        r = al.analyze_root(self.root)
        self.assertTrue(r['ok'], r['cp_comparisons'])
        for c in r['cp_comparisons'].values():
            self.assertTrue(c['ok'])
        ratios = r['cp_comparisons']['dt3 beta=0.01 ideal']['ratios']
        self.assertTrue(all(7 <= q <= 9 for q in ratios))


if __name__ == '__main__':
    unittest.main()
