#!/usr/bin/env python3
"""Static/physical checks of the OT2D performance inputs; run on TSUBAME only.

No trajectory is evolved. Tests distinguish the analytic primitives from
the primitives recovered after filtering their conserved variables. Tiny
test grids do not establish spatial accuracy for the physical experiment.
    python -I test_gen_ot2d.py
NP4 2x2 is checked analytically here. MPI runtime calibration is verified
separately, as recorded in the README.
"""
import contextlib
import io
import json
import math
import sys
import tempfile
import unittest
from unittest import mock
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gen_ot2d as O       # noqa: E402
import gen_v2 as V         # noqa: E402


class PhysicsTests(unittest.TestCase):
    def test_sound_speed_and_eos(self):
        for eps in O.EPS + (0.1, 0.2):
            p = O.parameters(eps)
            self.assertAlmostEqual(p['h'], 1 + 4*p['theta'], delta=1e-14*p['h'])
            self.assertAlmostEqual(p['theta']/p['h'], eps**2, delta=1e-14*eps**2)
        for eps in (0, -0.1, 0.5, 0.6, float('nan'), float('inf')):
            with self.assertRaises(ValueError):
                O.parameters(eps)

    def test_quiet_analytic_identities(self):
        g = O.G.Grid(32, 32, 2)
        for eps in O.EPS:
            p = O.parameters(eps)
            rho, v, B = O.primitive_fields(g, eps)
            s = O.primitive_summary(p['theta'], rho, v, B)
            self.assertAlmostEqual(s['beta_lab'], 10/3, delta=1e-12)
            self.assertAlmostEqual(s['sigma_lab'], 0.6*eps**2, delta=1e-13)
            self.assertAlmostEqual(s['sigma_com'], 0.6*eps**2 - 0.3*eps**4, delta=1e-13)
            self.assertAlmostEqual(s['v_max'], math.sqrt(2)*eps, delta=1e-13)
            self.assertAlmostEqual(s['W_max'], 1/math.sqrt(1 - 2*eps**2), delta=1e-13)
            self.assertEqual(s['rho_min'], 1)
            self.assertGreater(s['lnD_absmax'], 0)
            self.assertEqual(s['vz_absmax'], 0)
            self.assertEqual(s['Bz_absmax'], 0)

    def test_plane_orientation_and_curl_sign(self):
        g = O.G.Grid(32, 32, 2)
        eps = 0.1
        p = O.parameters(eps)
        rho, v, B = O.primitive_fields(g, eps)
        b = eps*math.sqrt(0.6*p['h'])
        np.testing.assert_allclose(v[0], -eps*np.sin(g.Y), atol=0, rtol=0)
        np.testing.assert_allclose(v[1], eps*np.sin(g.X), atol=0, rtol=0)
        bk = [g.fft(x) for x in B]
        div = g.ifft(1j*(g.kx*bk[0] + g.ky*bk[1] + g.kz*bk[2]))
        curl_z = g.ifft(1j*(g.kx*bk[1] - g.ky*bk[0]))
        np.testing.assert_allclose(div, 0, atol=1e-14)
        np.testing.assert_allclose(curl_z, b*(2*np.cos(2*g.X) + np.cos(g.Y)), atol=1e-14)
        # Faraday: Bdot = curl(v x B), not minus that curl.
        m = O.S3.Map(g, p['theta'])
        u = m.state(*O.G.state_from_prim(g, p['theta'], rho, v, B))
        rec = m.prim(u)
        r = m.rhs(rec)
        cross_z = rec['v'][0]*rec['B'][1] - rec['v'][1]*rec['B'][0]
        ck = g.fft(cross_z)
        np.testing.assert_allclose(r['exp'][4], 1j*m.kyd*ck, atol=1e-15)
        np.testing.assert_allclose(r['exp'][5], -1j*m.kxd*ck, atol=1e-15)
        np.testing.assert_allclose(r['exp'][6], 0, atol=1e-15)

    def test_active_cylinder_and_static_sensor(self):
        for N in (16, 32):
            for eps in O.EPS:
                for branch in O.BRANCHES:
                    g, m, u, analytic, _ = O.setup(N, eps, branch)
                    s = O.inspect_state(g, m, u, analytic, branch)
                    self.assertTrue(s['recovery'])
                    self.assertEqual(s['fails'], [], (N, eps, branch, s['fails']))
                    self.assertTrue(all(q <= O.TOL_GEOMETRY for q in s['geometry'].values()))
                    if branch == 'quiet':
                        self.assertEqual(s['initial_sensor']['nu_max'], 0)
                        self.assertIn('analytic_quiet', s)
                    else:
                        self.assertGreater(s['initial_sensor']['nu_max'], 0)
                        self.assertNotIn('analytic_quiet', s)
                        rho = analytic[0]
                        np.testing.assert_array_equal(rho[:, 0, :], rho[:, 1, :])
                        self.assertGreater(np.count_nonzero(rho > 1), 0)
                        self.assertLess(np.count_nonzero(rho > 1), rho.size)
                        np.testing.assert_allclose(np.unique(np.log(rho)), [0, O.JUMP], atol=1e-15)

    def test_two_dimensional_time_limits(self):
        for N in (16, 32, 128, 256, 512):
            meta = O.expected_case(N, O.EPS[0], 'quiet', 10)
            b = meta['bounds']
            self.assertAlmostEqual(b['dt_adv'], math.pi/(2*N), delta=1e-15)
            expected_k2 = 2*(N//2 - 1)**2
            self.assertAlmostEqual(b['K2max'], expected_k2, delta=1e-13*expected_k2)
            self.assertAlmostEqual(b['dt_reg'], 2/(0.5*(2*math.pi/N)*2*(N//2 - 1)**2), delta=1e-15)
            self.assertEqual(meta['dt'], O.DT_FACTOR*b['dt_adv'])
            self.assertLess(meta['dt'], min(b['dt_adv'], b['dt_reg']))
            self.assertEqual(meta['hyper'], O.S3.hyper(meta['eps']*O.K.hyper_coeff(O.G.Grid(N, N, 2))))
            self.assertEqual(meta['nproc'], 4)
            self.assertEqual(meta['mpi'], dict(dim_decomp=2, dim1=2, iproc=2, jproc=2))
            self.assertEqual(meta['layout'], O.layout_guard(N, N, 2))

    def test_geometry_gate_rejects_out_of_plane_field(self):
        g, m, u, analytic, _ = O.setup(32, 0.05, 'quiet')
        bad = u.copy()
        bad[6, 0, 0, 0] = 1e-3
        s = O.inspect_state(g, m, bad, analytic, 'quiet')
        self.assertTrue(any('Bz_relative' in x for x in s['fails']))


class LayoutTests(unittest.TestCase):
    def test_map_data_to_proc_small_chunks_first(self):
        self.assertEqual(O.partition_axis(9, 2), [(0, 4), (4, 5)])
        self.assertEqual(O.partition_axis(10, 4), [(0, 2), (2, 2), (4, 3), (7, 3)])
        self.assertEqual(O.partition_axis(2, 4), [(0, 0), (0, 0), (0, 1), (1, 1)])

    def test_thin_z_layouts(self):
        for dims in ((1, 1), (1, 2), (2, 1), (2, 2)):
            layout = O.layout_guard(16, 16, 2, nproc=math.prod(dims), dims=dims)
            self.assertTrue(layout['pass_'])
            self.assertEqual(layout['setup_axes'], ['y', 'z', 'x'])
            self.assertEqual(layout['setup_sizes'], [16, 2, 16])
            self.assertTrue(layout['stride1'])
            self.assertEqual(layout['starts_base'], 0)
            self.assertEqual(layout['real']['sizes'], [16, 2, 16])
            self.assertEqual(layout['fourier']['sizes'], [16, 2, 9])
            for pencil in (layout['real'], layout['fourier']):
                self.assertEqual(len(pencil['subarrays']), math.prod(dims))
                # Every global cell occurs once; bounds and non-overlap are
                # checked independently of the generator's volume check.
                cover = np.zeros(pencil['sizes'], dtype=int)
                for block in pencil['subarrays']:
                    self.assertTrue(all(size > 0 for size in block['subsizes']))
                    sl = tuple(slice(start, start+size) for start, size
                               in zip(block['starts'], block['subsizes']))
                    cover[sl] += 1
                np.testing.assert_array_equal(cover, 1)
        layout = O.layout_guard(16, 16, 2)
        self.assertEqual(layout['dims'], [2, 2])
        self.assertEqual(layout['real']['axes'], ['x', 'z', 'y'])
        self.assertEqual(layout['fourier']['axes'], ['x', 'z', 'ky'])
        self.assertEqual(layout['real']['subarrays'], [
            dict(coords=[0, 0], starts=[0, 0, 0], subsizes=[8, 1, 16]),
            dict(coords=[0, 1], starts=[8, 0, 0], subsizes=[8, 1, 16]),
            dict(coords=[1, 0], starts=[0, 1, 0], subsizes=[8, 1, 16]),
            dict(coords=[1, 1], starts=[8, 1, 0], subsizes=[8, 1, 16])])
        self.assertEqual(layout['fourier']['subarrays'], [
            dict(coords=[0, 0], starts=[0, 0, 0], subsizes=[16, 1, 4]),
            dict(coords=[0, 1], starts=[0, 1, 0], subsizes=[16, 1, 4]),
            dict(coords=[1, 0], starts=[0, 0, 4], subsizes=[16, 1, 5]),
            dict(coords=[1, 1], starts=[0, 1, 4], subsizes=[16, 1, 5])])

    def test_empty_pencils_and_inconsistent_process_count_rejected(self):
        for dims in ((1, 16), (4, 4), (16, 1)):
            with self.assertRaisesRegex(ValueError, 'empty or out-of-bounds subarray'):
                O.layout_guard(128, 128, 2, nproc=16, dims=dims)
        with self.assertRaisesRegex(ValueError, 'product must equal nproc'):
            O.layout_guard(16, 16, 2, nproc=16, dims=(2, 2))
        for dims in ((0, 4), (2,), (2, 2, 1)):
            with self.assertRaises(ValueError):
                O.layout_guard(16, 16, 2, nproc=4, dims=dims)


class GenerationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory(prefix='ot2d_inputs_')
        cls.out = Path(cls.tmp.name) / 'calib'
        cls.gates, cls.paths = O.generate_calib(cls.out, grids=(16, 32), eps_values=O.EPS)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_case_matrix_and_order(self):
        self.assertTrue(self.gates['pass_'], self.gates['failed_cases'])
        self.assertEqual(self.gates['case_count'], 16)
        matrix = [(N, e, branch, n) for N in (32, 16) for e in O.EPS
                  for branch in ('quiet', 'active') for n in (10, 110)]
        got = []
        for p in self.paths:
            m = json.loads((p / 'case.json').read_text())
            got.append((m['N'], m['eps'], m['branch'], m['nstep']))
        self.assertEqual(got, matrix)
        listed = (self.out / 'cases_calib.txt').read_text().splitlines()
        self.assertEqual([(O.ROOT / x).resolve() for x in listed], self.paths)
        manifest = json.loads((self.out / 'gates_calib.json').read_text())
        self.assertEqual(manifest, self.gates)
        self.assertEqual(manifest['nproc'], 4)
        self.assertTrue(all(case['mpi_layout'] for case in manifest['cases']))

    def test_all_inputs_and_readback_hashes(self):
        for p in self.paths:
            meta = json.loads((p / 'case.json').read_text())
            text = (p / 'calliope.in').read_text()
            self.assertEqual((p / 'nproc').read_text().strip(), '4')
            self.assertEqual((p / 'exe').read_text().strip(), O.EXE)
            self.assertEqual(V.get_value(text, 'mpi_settings', 'dim_decomp'), 2)
            self.assertEqual(V.get_value(text, 'mpi_settings', 'dim1'), 2)
            self.assertEqual(meta['mpi'], dict(dim_decomp=2, dim1=2, iproc=2, jproc=2))
            self.assertEqual(meta['layout'], O.layout_guard(meta['N'], meta['N'], 2))
            self.assertEqual(V.get_value(text, 'box_parameters', 'nlz'), 2)
            self.assertFalse(V.get_value(text, 'box_parameters', 'pruned'))
            self.assertFalse(V.get_value(text, 'numerics_parameters', 'filter_lnD'))
            self.assertTrue(V.get_value(text, 'numerics_parameters', 'filter_mom'))
            self.assertTrue(V.get_value(text, 'numerics_parameters', 'filter_mag'))
            self.assertTrue(V.get_value(text, 'srmhd_diagnostics', 'budget'))
            self.assertTrue(V.get_value(text, 'reg_parameters', 'reg_on'))
            self.assertEqual(V.get_value(text, 'reg_parameters', 'reg_C2'), 0.5)
            self.assertEqual(V.get_value(text, 'reg_parameters', 'cfl_reg'), 2)
            self.assertEqual(V.get_value(text, 'diagnostics_parameters', 'write_intvl_3D'), 0)
            self.assertEqual(V.get_value(text, 'time_parameters', 'dt'), meta['dt'])
            self.assertEqual(V.get_value(text, 'time_parameters', 'nstep'), meta['nstep'])
            self.assertEqual(V.get_value(text, 'physical_parameters', 'theta'), meta['theta'])
            for name in ('nu_h', 'eta_h', 'lmd_h'):
                self.assertEqual(V.get_value(text, 'physical_parameters', name), meta['c_h'])
                self.assertEqual(V.get_value(text, 'physical_parameters', name + '_exp'), 4)
            self.assertEqual(meta['ic_md5'], O.hashes(p / 'ic'))
            self.assertEqual(meta['calliope_in_md5'], O.md5(p / 'calliope.in'))
            self.assertTrue(meta['gates']['readback_equal'])
            self.assertTrue(meta['gates']['mpi_layout'])
            self.assertTrue(meta['gates']['pass_'])
            self.assertIn('expected', meta)
            self.assertIn('actual', meta)
            self.assertIn('primitive_errors', meta)
            self.assertTrue(meta['calibration_only'])

    def test_pair_changes_only_step_count_and_comment(self):
        for a, b in zip(self.paths[::2], self.paths[1::2]):
            ma, mb = (json.loads((p / 'case.json').read_text()) for p in (a, b))
            self.assertEqual((ma['nstep'], mb['nstep']), (10, 110))
            self.assertEqual(ma['ic_md5'], mb['ic_md5'])
            diff = V.changed_keys((a / 'calliope.in').read_text(), (b / 'calliope.in').read_text())
            self.assertEqual(diff, {('!', ''), ('time_parameters', 'nstep')})

    def test_output_protection(self):
        sentinel = (self.paths[0] / 'calliope.in').read_bytes()
        with self.assertRaises(ValueError):
            O.generate_calib(self.out, grids=(16,))
        self.assertEqual((self.paths[0] / 'calliope.in').read_bytes(), sentinel)
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            self.assertEqual(O.main(['--out', str(self.out), '--grids', '16']), 1)
        self.assertIn('not empty', stderr.getvalue())

    def test_bad_spec_does_not_create_output(self):
        for grids, eps in (((17,), O.EPS), ((16, 16), O.EPS), ((16,), (0.5,)), ((), O.EPS)):
            out = Path(self.tmp.name) / 'invalid'
            with self.assertRaises(ValueError):
                O.generate_calib(out, grids=grids, eps_values=eps)
            self.assertFalse(out.exists())

    def test_failed_np16_path_is_reserved_even_if_empty(self):
        reserved = Path(self.tmp.name) / 'old_calib'
        with mock.patch.object(O, 'FAILED_OUT', reserved):
            for exists in (False, True):
                if exists:
                    reserved.mkdir()
                with self.assertRaisesRegex(ValueError, 'failed NP16 calibration directory is reserved'):
                    O.generate_calib(reserved, grids=(16,))
                self.assertEqual(reserved.exists(), exists)
                if exists:
                    self.assertEqual(list(reserved.iterdir()), [])

    def test_invalid_layout_does_not_create_output(self):
        out = Path(self.tmp.name) / 'invalid_layout'
        with mock.patch.object(O, 'NPROC', 16), mock.patch.object(O, 'MPI_DIMS', (1, 16)):
            with self.assertRaisesRegex(ValueError, 'empty or out-of-bounds subarray'):
                O.generate_calib(out, grids=(16,))
        self.assertFalse(out.exists())

    def test_cli_defaults_to_calib4(self):
        self.assertEqual(O.DEFAULT_OUT, O.HERE.parent / 'runs/ot2d/calib4')
        self.assertEqual(O.FAILED_OUT, O.HERE.parent / 'runs/ot2d/calib')
        with mock.patch.object(O, 'generate_calib', return_value=(dict(pass_=True), [])) as generate:
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(O.main([]), 0)
            generate.assert_called_once_with(O.DEFAULT_OUT, O.GRIDS)


if __name__ == '__main__':
    unittest.main(verbosity=2)
