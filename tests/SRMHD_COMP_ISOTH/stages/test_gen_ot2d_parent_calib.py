#!/usr/bin/env python3
"""Parent OT2D input checks; run on TSUBAME only, with no trajectory evolution.

    python -I test_gen_ot2d_parent_calib.py
Small grids test the map, restart format and protection rules; they do not
establish physical accuracy or performance of the intended N=128/256 runs.
"""
import contextlib
import io
import json
import math
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gen_ot2d_parent_calib as Q  # noqa: E402
import gen_v2 as V                # noqa: E402


class PhysicsTests(unittest.TestCase):
    def test_parent_grid_and_sr_grid_match(self):
        for N in (16, 32):
            gp, gs = Q.G.Grid(N, N, 2), Q.O.G.Grid(N, N, 2)
            for name in ('X', 'Y', 'Z', 'kx', 'ky', 'kz', 'mask'):
                np.testing.assert_array_equal(getattr(gp, name), getattr(gs, name))
            m = Q.P.ParentMap(gs, Q.CS2, None)
            for name in ('kxd', 'kyd', 'kzd'):
                np.testing.assert_array_equal(getattr(gp, name), getattr(m, name))
            sample = np.sin(gs.Y)+np.cos(2*gs.X)
            np.testing.assert_array_equal(gp.fft(sample), gs.fft(sample))
            np.testing.assert_array_equal(gp.ifft(gp.fft(sample)), gs.ifft(gs.fft(sample)))

    def test_ot_primitives_and_parent_conservation(self):
        for N in (16, 32):
            g, m, u, initial = Q.setup(N)
            self.assertTrue(initial['pass_'], initial['fails'])
            self.assertTrue(initial['finite'])
            self.assertTrue(initial['positive_density'])
            rho, v, B = Q.primitive_fields(g)
            b = math.sqrt(0.6)
            np.testing.assert_array_equal(rho, 1)
            np.testing.assert_array_equal(v[0], -np.sin(g.Y))
            np.testing.assert_array_equal(v[1], np.sin(g.X))
            np.testing.assert_array_equal(B[0], -b*np.sin(g.Y))
            np.testing.assert_array_equal(B[1], b*np.sin(2*g.X))
            np.testing.assert_array_equal(u[0], 0)  # ln rho, not SR ln D.
            volume = (2*math.pi)**3
            for label in ('expected', 'actual'):
                p = initial[label]
                self.assertAlmostEqual(p['rho_mean'], 1, delta=1e-13)
                self.assertAlmostEqual(p['u_max'], math.sqrt(2), delta=1e-13)
                self.assertGreater(p['u_max'], 1)  # No relativistic velocity gate.
                self.assertAlmostEqual(p['u_rms'], 1, delta=1e-13)
                self.assertAlmostEqual(p['B_rms'], b, delta=1e-13)
                self.assertAlmostEqual(p['beta_lab'], 10/3, delta=1e-12)
                self.assertAlmostEqual(p['mass'], volume, delta=1e-10)
                self.assertAlmostEqual(p['E_kin'], volume/2, delta=1e-10)
                self.assertAlmostEqual(p['E_mag'], 0.3*volume, delta=1e-10)
                self.assertAlmostEqual(p['E_int'], -volume, delta=1e-10)
                self.assertAlmostEqual(p['E_total'], -0.2*volume, delta=1e-10)
                np.testing.assert_allclose(p['momentum'], 0, atol=1e-12)
            self.assertTrue(all(v <= Q.TOL_GEOMETRY for v in initial['geometry'].values()))
            self.assertTrue(all(v <= Q.TOL_PHYSICAL for v in initial['primitive_errors'].values()))
            np.testing.assert_array_equal(m.prim(u)['rho'][:, 0, :], m.prim(u)['rho'][:, 1, :])

    def test_cfl_excludes_inactive_z(self):
        for N in (16, 32):
            g, m, u, initial = Q.setup(N)
            speeds = m.speeds(m.prim(u))
            adv = 0.5/(speeds[0]/(g.Lx/N)+speeds[1]/(g.Ly/N))
            all3 = 0.5/(speeds[0]/(g.Lx/N)+speeds[1]/(g.Ly/N)+speeds[2]/(g.Lz/2))
            self.assertGreater(speeds[2], 0)
            self.assertEqual(initial['dt_adv0'], adv)
            self.assertGreater(adv, all3)
            self.assertEqual(initial['dt'], Q.DT_FACTOR*adv)
            self.assertLess(initial['dt'], adv)
            with mock.patch.object(Q.P.ParentMap, 'dt_adv', side_effect=AssertionError('3D CFL forbidden')):
                checked = Q.inspect_state(g, m, u)
            self.assertEqual(checked['dt_adv0'], adv)

    def test_divergence_and_curl_orientation(self):
        g = Q.G.Grid(32, 32, 2)
        _, _, B = Q.primitive_fields(g)
        bk = [g.fft(x) for x in B]
        div = g.ifft(1j*(g.kxd*bk[0]+g.kyd*bk[1]+g.kzd*bk[2]))
        curl = g.ifft(1j*(g.kxd*bk[1]-g.kyd*bk[0]))
        np.testing.assert_allclose(div, 0, atol=1e-13)
        np.testing.assert_allclose(curl, math.sqrt(0.6)*(2*np.cos(2*g.X)+np.cos(g.Y)), atol=1e-13)

    def test_invalid_and_out_of_plane_state(self):
        g, m, u, _ = Q.setup(16)
        bad = u.copy()
        bad[6, 0, 0, 0] = 1e-3
        rec = Q.inspect_state(g, m, bad)
        self.assertFalse(rec['pass_'])
        self.assertTrue(any('Bz_relative' in s for s in rec['fails']))
        bad = u.copy()
        bad[0, 0, 0, 0] = np.nan
        self.assertFalse(Q.inspect_state(g, m, bad)['finite'])
        bad = u.copy()
        bad[0, 0, 0, 0] = -1000
        self.assertFalse(Q.inspect_state(g, m, bad)['positive_density'])
        bad = u.copy()
        bad[4, 1, 0, 0] = 1e-3
        self.assertGreater(Q.inspect_state(g, m, bad)['geometry']['divb_max'], Q.TOL_GEOMETRY)


class SpecificationTests(unittest.TestCase):
    def test_canonical_metadata_and_input(self):
        for N in (16, 32):
            for nstep in Q.NSTEPS:
                meta = Q.expected_case(N, nstep)
                self.assertEqual(meta['case'], 'parent_N%d_n%d' % (N, nstep))
                self.assertEqual(meta['grid'], [N, N, 2])
                self.assertEqual(meta['nproc'], 4)
                self.assertEqual(meta['mpi'], dict(dim_decomp=2, dim1=2, iproc=2, jproc=2))
                self.assertEqual(meta['layout'], Q.O.layout_guard(N, N, 2))
                self.assertEqual(meta['cs2'], 1)
                self.assertEqual(meta['beta0']/2, meta['cs2'])
                self.assertNotIn('dt', meta)
                self.assertNotIn('initial', meta)
                self.assertEqual(meta['exe'], 'bin/calliope_isoth_tsubame')
                self.assertEqual(meta['exe_md5'], '7211774cbc643347c031334c6ced5862')
                ch = Q.K.hyper_coeff(Q.O.G.Grid(N, N, 2))
                self.assertEqual(meta['hyper'], Q.S3.hyper(ch))
                kw = Q.input_parameters(N, nstep, 1e-6)
                nml = Q.C.make_nml(**kw)
                self.assertEqual(nml['physical_parameters']['beta0'], 2)
                for key, val in meta['hyper'].items():
                    self.assertEqual(nml['physical_parameters'][key], val)
                for key in ('C_shock', 'C_eta'):
                    self.assertEqual(nml['shock_parameters'][key], 0)
                self.assertEqual(nml['svv_parameters']['svv_eps0'], 0)
                for key, val in meta['numerics'].items():
                    got = nml['numerics_parameters'][key]
                    self.assertEqual(got.strip("'") if isinstance(got, str) else got, val)
                self.assertEqual(nml['diagnostics_parameters']['write_intvl_3D'], 0)
                self.assertEqual(nml['isoth_diagnostics']['write_intvl_planes'], 0)
                self.assertTrue(nml['isoth_diagnostics']['budget'])

    def test_invalid_specs_and_pencils(self):
        for N in (0, 15, 17, -16, 16.0, True):
            with self.assertRaises(ValueError):
                Q.expected_case(N, 10)
        for nstep in (0, 11, True):
            with self.assertRaises(ValueError):
                Q.expected_case(16, nstep)
        for dt in (0, -1, float('nan'), float('inf'), True):
            with self.assertRaises(ValueError):
                Q.input_parameters(16, 10, dt)
        with mock.patch.object(Q, 'NPROC', 16):
            with self.assertRaisesRegex(ValueError, 'product must equal nproc'):
                Q.expected_case(16, 10)
        for dims in ((1, 16), (4, 4), (16, 1)):
            with mock.patch.object(Q, 'NPROC', 16), mock.patch.object(Q, 'MPI_DIMS', dims):
                with self.assertRaisesRegex(ValueError, 'empty or out-of-bounds'):
                    Q.expected_case(16, 10)


class GenerationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory(prefix='ot2d_parent_')
        # A temporary basename calib is allowed; only the resolved old paths
        # (and their descendants) are reserved.
        cls.out = Path(cls.tmp.name)/'calib'
        cls.gates, cls.paths = Q.generate(cls.out, grids=(16, 32))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_matrix_metadata_hashes_and_byte_readback(self):
        self.assertTrue(self.gates['pass_'], self.gates['failed_cases'])
        self.assertEqual([p.name for p in self.paths], ['parent_N32_n10', 'parent_N32_n110',
                                                    'parent_N16_n10', 'parent_N16_n110'])
        listed = (self.out/'cases_parent_calib.txt').read_text().splitlines()
        self.assertEqual([(Q.ROOT/p).resolve() for p in listed], self.paths)
        self.assertEqual(json.loads((self.out/'gates_parent_calib.json').read_text()), self.gates)
        self.assertEqual(self.gates['case_count'], 4)
        for path in self.paths:
            cj = json.loads((path/'case.json').read_text())
            for key, value in Q.expected_case(cj['N'], cj['nstep']).items():
                self.assertEqual(cj[key], value)
            self.assertEqual((path/'nproc').read_text(), '4\n')
            self.assertEqual((path/'exe').read_text(), Q.EXE+'\n')
            self.assertEqual(cj['ic_md5'], Q.hashes(path/'ic'))
            self.assertEqual(set(cj['ic_md5']), {x+'.dat' for x in Q.G.NAMES}|{'time.dat'})
            self.assertEqual(cj['calliope_in_md5'], Q.md5(path/'calliope.in'))
            self.assertTrue(cj['gates']['readback_equal'])
            self.assertTrue(cj['gates']['initial_cfl'])
            g, m, u, initial = Q.setup(cj['N'])
            lk, mk, bk, tt = Q.G.read_restart(str(path/'ic'), g)
            self.assertEqual(tt, 0)
            self.assertEqual(m.state(lk, mk, bk).tobytes(), u.tobytes())
            self.assertEqual(cj['initial'], initial)
            self.assertEqual(cj['dt'], initial['dt'])
            self.assertEqual(cj['dt_adv0'], initial['dt_adv0'])
            self.assertEqual(cj['t_end'], cj['nstep']*cj['dt'])
            actual = (path/'calliope.in').read_text()
            wanted = Q.C.render(Q.C.make_nml(**Q.input_parameters(cj['N'], cj['nstep'], cj['dt'])))
            self.assertEqual('\n'.join(x for x in actual.splitlines() if not x.startswith('!'))+'\n', wanted)

    def test_pair_only_changes_nstep_and_comment(self):
        for short, long in zip(self.paths[::2], self.paths[1::2]):
            a, b = [json.loads((p/'case.json').read_text()) for p in (short, long)]
            self.assertEqual(a['dt'], b['dt'])
            self.assertEqual(a['ic_md5'], b['ic_md5'])
            self.assertEqual(a['initial'], b['initial'])
            self.assertEqual(V.changed_keys((short/'calliope.in').read_text(), (long/'calliope.in').read_text()),
                             {('!', ''), ('time_parameters', 'nstep')})

    def test_nonempty_and_reserved_output_protection(self):
        sentinel = (self.paths[0]/'calliope.in').read_bytes()
        with self.assertRaisesRegex(ValueError, 'not empty'):
            Q.generate(self.out, grids=(16,))
        self.assertEqual((self.paths[0]/'calliope.in').read_bytes(), sentinel)
        for old in Q.PROTECTED_OUT:
            for out in (old, old/'new_child'):
                with self.assertRaisesRegex(ValueError, 'reserved'):
                    Q.generate(out, grids=(16,))
        empty = Path(self.tmp.name)/'reserved_empty'
        empty.mkdir()
        with mock.patch.object(Q, 'PROTECTED_OUT', (empty,)):
            with self.assertRaisesRegex(ValueError, 'reserved'):
                Q.generate(empty, grids=(16,))
        self.assertEqual(list(empty.iterdir()), [])

    def test_bad_spec_rejected_before_output(self):
        for grids in ((), (17,), (16, 16)):
            out = Path(self.tmp.name)/'invalid'
            with self.assertRaises(ValueError):
                Q.generate(out, grids=grids)
            self.assertFalse(out.exists())
        out = Path(self.tmp.name)/'invalid_pencil'
        with mock.patch.object(Q, 'NPROC', 16), mock.patch.object(Q, 'MPI_DIMS', (1, 16)):
            with self.assertRaises(ValueError):
                Q.generate(out, grids=(16,))
        self.assertFalse(out.exists())

    def test_corrupt_roundtrip_blocks_case_list(self):
        out = Path(self.tmp.name)/'bad_readback'
        original = Q.G.read_restart

        def corrupt(path, g):
            lk, mk, bk, tt = original(path, g)
            lk = lk.copy()
            lk[0, 0, 0] += 1e-14
            return lk, mk, bk, tt

        with mock.patch.object(Q.G, 'read_restart', side_effect=corrupt):
            gates, paths = Q.generate(out, grids=(16,))
        self.assertFalse(gates['pass_'])
        self.assertFalse((out/'cases_parent_calib.txt').exists())
        for path in paths:
            cj = json.loads((path/'case.json').read_text())
            self.assertFalse(cj['gates']['readback_equal'])
            self.assertIn('restart roundtrip differs bytewise', cj['gates']['fails'])

    def test_cli_default_and_existing_output(self):
        self.assertEqual(Q.DEFAULT_OUT, Q.HERE.parent/'runs/ot2d/parent_calib4')
        with mock.patch.object(Q, 'generate', return_value=(dict(pass_=True), [])) as generate:
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(Q.main([]), 0)
            generate.assert_called_once_with(Q.DEFAULT_OUT, Q.GRIDS)
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(Q.main(['--out', str(self.out), '--grids', '16']), 1)


if __name__ == '__main__':
    unittest.main(verbosity=2)
