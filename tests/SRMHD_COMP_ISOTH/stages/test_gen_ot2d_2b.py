#!/usr/bin/env python3
"""Static/physical OT2D 2b generator tests. Run only on TSUBAME.

No trajectory, solver or job is run. Tiny grids exercise input/restart and
normalization contracts; they are labelled test_only, not production data.
"""
import contextlib
import hashlib
import io
import json
import math
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gen_ot2d_2b as B               # noqa: E402
import analyze_ot2d_parent_calib as U # noqa: E402


def binary_digest(path):
    return {B.SR_EXE: B.SR_EXE_MD5, B.PARENT_EXE: B.PARENT_EXE_MD5}.get(path)


class SpecificationTests(unittest.TestCase):
    def test_production_matrix_and_time_matching(self):
        expected_m = {(128, .05): 815, (128, .1): 408, (256, .05): 1630, (256, .1): 815}
        sums = dict(sr=0, parent=0)
        names = []
        for N in (256, 128):
            for eps in (.05, .1):
                for code in ('sr', 'parent'):
                    for refinement, factor in (('coarse', 1), ('half', 2)):
                        cj = B.expected_case(code, N, eps, refinement)
                        self.assertEqual(cj['m'], expected_m[N, eps])
                        self.assertEqual(cj['factor'], factor)
                        self.assertEqual(cj['nstep'], expected_m[N, eps]*factor)
                        self.assertEqual(cj['t_parent_end'], .25)
                        self.assertAlmostEqual(cj['dt']*cj['nstep'], cj['t_end'], delta=1e-14)
                        self.assertAlmostEqual(cj['dt']*(eps if code == 'sr' else 1.), cj['dt_parent'], delta=1e-18)
                        self.assertAlmostEqual(cj['sr_theta']/cj['sr_h'], eps**2, delta=1e-15*eps**2)
                        self.assertEqual(cj['nproc'], 4)
                        self.assertEqual(cj['mpi'], dict(dim_decomp=2, dim1=2, iproc=2, jproc=2))
                        self.assertEqual(cj['layout'], B.O.layout_guard(N, N, 2))
                        self.assertNotIn('initial', cj)
                        self.assertNotIn('ic_md5', cj)
                        self.assertNotIn('dt_factor', cj)
                        names.append(cj['case'])
                        sums[code] += cj['nstep']
        self.assertEqual(names, B.case_names())
        self.assertEqual(len(names), 16)
        self.assertEqual(sums, dict(sr=11004, parent=11004))

    def test_protocol_identity_and_test_grid_binding(self):
        self.assertEqual(B.protocol_definition(), B.PROTOCOL)
        raw = json.dumps(B.PROTOCOL, sort_keys=True, separators=(',', ':'), allow_nan=False).encode()
        self.assertEqual(B.protocol_hash(), hashlib.sha256(raw).hexdigest())
        self.assertEqual(B.protocol_hash(), B.protocol_sha256())
        self.assertEqual(B.PROTOCOL['classification'], 'reported_only')
        self.assertEqual(B.PROTOCOL['scientific_verdict'], 'not_assessed')
        self.assertEqual(B.PROTOCOL['spatial']['coarse_N'], 128)
        self.assertEqual(B.PROTOCOL['spatial']['target_N'], 256)
        small = B.protocol_definition((32, 16))
        self.assertTrue(small['test_only'])
        self.assertEqual(small['actual_grids'], [16, 32])
        self.assertEqual(small['spatial']['coarse_N'], 16)
        self.assertEqual(small['spatial']['target_N'], 32)
        self.assertNotEqual(B.protocol_hash((16, 32)), B.protocol_hash())
        self.assertEqual(B.protocol_hash((16, 32)), B.protocol_hash((32, 16)))
        small['normalization']['magnetic'] = 1
        self.assertEqual(B.PROTOCOL['normalization']['magnetic'], math.sqrt(.6))

    def test_full_input_physics_and_binary(self):
        for code in B.CODES:
            cj = B.expected_case(code, 16, .1, 'half')
            nml = B.namelist(cj)
            parsed = U.parse_namelist(B.C.render(nml))
            self.assertEqual(parsed['time_parameters']['nstep'], cj['nstep'])
            self.assertEqual(parsed['time_parameters']['dt'], cj['dt'])
            self.assertEqual(parsed['time_parameters']['reset_method'], 'stop')
            self.assertFalse(parsed['force']['driven'])
            self.assertEqual(parsed['diagnostics_parameters']['write_intvl_3d'], 0)
            self.assertEqual(parsed['box_parameters']['nlz'], 2)
            self.assertFalse(parsed['box_parameters']['pruned'])
            expected_ch = B.K.hyper_coeff(B.G.Grid(16, 16, 2))*(.1 if code == 'sr' else 1.)
            self.assertEqual(cj['hyper'], B.S3.hyper(expected_ch))
            for key, val in cj['hyper'].items():
                self.assertEqual(parsed['physical_parameters'][key], val)
            if code == 'sr':
                self.assertEqual(cj['exe'], B.SR_EXE)
                self.assertEqual(cj['exe_md5'], 'dd5db79236d635ae39363a69367cd8e0')
                self.assertEqual(parsed['reg_parameters'], dict(reg_on=True, reg_c2=.5, cfl_reg=2., reg_stage_stats=True))
                self.assertEqual(parsed['physical_parameters']['theta'], cj['sr_theta'])
                self.assertFalse(parsed['numerics_parameters']['filter_lnd'])
                self.assertTrue(parsed['srmhd_diagnostics']['budget'])
            else:
                self.assertEqual(cj['exe'], B.PARENT_EXE)
                self.assertEqual(cj['exe_md5'], '7211774cbc643347c031334c6ced5862')
                self.assertEqual(parsed['physical_parameters']['beta0'], 2.)
                self.assertEqual(parsed['numerics_parameters']['formulation'], 'C')
                self.assertFalse(parsed['numerics_parameters']['mass_correction'])
                self.assertFalse(parsed['numerics_parameters']['filter_lnrho'])
                self.assertEqual(parsed['shock_parameters']['c_shock'], 0.)
                self.assertEqual(parsed['shock_parameters']['c_eta'], 0.)
                self.assertEqual(parsed['svv_parameters']['svv_eps0'], 0.)
                self.assertTrue(parsed['isoth_diagnostics']['budget'])
                self.assertEqual(parsed['isoth_diagnostics']['write_intvl_cons'], 0.)

    def test_invalid_specs_and_pencil(self):
        for args in (('bad', 16, .05, 'coarse'), ('sr', 17, .05, 'coarse'), ('sr', 48, .05, 'coarse'),
                     ('sr', 16, .2, 'coarse'), ('sr', 16, .05, 'fine'), ('sr', True, .05, 'coarse')):
            with self.assertRaises(ValueError):
                B.expected_case(*args)
        for grids in ((), (16,), (16,16), (16,48), (16,32,64)):
            with self.assertRaises(ValueError):
                B.protocol_definition(grids)
        with mock.patch.object(B, 'NPROC', 16):
            with self.assertRaisesRegex(ValueError, 'product must equal nproc'):
                B.expected_case('sr', 16, .05, 'coarse')
        for dims in ((1, 16), (4, 4), (16, 1)):
            with mock.patch.object(B, 'NPROC', 16), mock.patch.object(B, 'MPI_DIMS', dims):
                with self.assertRaisesRegex(ValueError, 'empty or out-of-bounds'):
                    B.expected_case('sr', 16, .05, 'coarse')


class InitialTests(unittest.TestCase):
    def test_physical_map_and_real_time_step(self):
        for code in B.CODES:
            for eps in B.EPS:
                g, m, u, initial = B.setup(code, 16, eps, 'coarse')
                cj = B.expected_case(code, 16, eps, 'coarse')
                self.assertTrue(initial['pass_'], initial['fails'])
                self.assertTrue(initial['initial_cfl'])
                self.assertEqual(initial['dt'], cj['dt'])
                self.assertNotIn('dt_adv0', initial)
                p = m.prim(u)
                if code == 'sr':
                    self.assertGreater(np.abs(u[0]).max(), 0.)
                    analytic = B.O.primitive_fields(g, eps, 'quiet')
                    np.testing.assert_allclose(analytic[1][0]/eps, -np.sin(g.Y), atol=1e-14)
                    np.testing.assert_allclose(analytic[2][1]/(eps*math.sqrt(cj['sr_h'])), math.sqrt(.6)*np.sin(2*g.X), atol=1e-14)
                    self.assertAlmostEqual(initial['dt_adv'], math.pi/(2*16), delta=1e-15)
                    self.assertLessEqual(cj['dt'], initial['dt_reg'])
                    self.assertEqual(initial['initial_sensor']['nu_max'], 0.)
                    self.assertEqual(initial['initial_cons'][1], cj['dt'])
                    self.assertEqual(len(initial['initial_cons']), 27)
                    self.assertEqual(m.rec_maxit, B.namelist(cj)['numerics_parameters']['rec_maxit'])
                else:
                    np.testing.assert_array_equal(u[0], 0.)
                    self.assertGreater(initial['actual']['u_max'], 1.)
                    self.assertAlmostEqual(initial['actual']['beta_lab'], 10/3, delta=1e-12)
                    sx, sy, sz = initial['speeds']
                    self.assertGreater(sz, 0.)
                    adv = .5/(sx/(g.Lx/16)+sy/(g.Ly/16))
                    self.assertEqual(initial['dt_adv'], adv)
                    self.assertNotEqual(initial['dt'], B.Q.DT_FACTOR*adv)
                _, _, v, half = B.setup(code, 16, eps, 'half')
                self.assertEqual(half['dt'], initial['dt']/2)
                self.assertEqual(v.tobytes(), u.tobytes())

    def test_actual_cfl_and_geometry_failures(self):
        for code in B.CODES:
            g, m, u, _ = B.setup(code, 16, .05, 'coarse')
            cj = B.expected_case(code, 16, .05, 'coarse')
            cj['dt'] = 100.
            initial = B.inspect_state(code, g, m, u, cj)
            self.assertFalse(initial['initial_cfl'])
            self.assertFalse(initial['pass_'])
            cj = B.expected_case(code, 16, .05, 'coarse')
            bad = u.copy()
            bad[6, 0, 0, 0] = .1
            self.assertFalse(B.inspect_state(code, g, m, bad, cj)['pass_'])


class GenerationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory(prefix='ot2d_2b_')
        cls.out = Path(cls.tmp.name)/'calib'
        with mock.patch.object(B, 'binary_digest', side_effect=binary_digest):
            cls.report, cls.paths = B.generate(cls.out, grids=(16, 32))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_manifest_and_case_canonical_records(self):
        self.assertTrue(self.report['pass_'], self.report['failed_cases'])
        self.assertTrue(self.report['test_only'])
        self.assertEqual(self.report['grids'], [16, 32])
        self.assertEqual(self.report['actual_grids'], [16, 32])
        self.assertEqual(self.report['case_count'], 16)
        self.assertEqual([p.name for p in self.paths], B.case_names((16, 32)))
        self.assertEqual(json.loads((self.out/'gates_2b.json').read_text()), self.report)
        listed = (self.out/'cases_2b.txt').read_text().splitlines()
        self.assertEqual([(B.ROOT/p).resolve() for p in listed], self.paths)
        for path in self.paths:
            cj = json.loads((path/'case.json').read_text())
            self.assertEqual(cj['protocol_sha256'], self.report['protocol_sha256'])
            self.assertTrue(cj['test_only'])
            for key, value in B.expected_case(cj['code'], cj['N'], cj['eps'], cj['refinement']).items():
                self.assertEqual(cj[key], value)
            self.assertEqual(cj['calliope_in_md5'], B.md5(path/'calliope.in'))
            self.assertEqual(cj['ic_md5'], B.hashes(path/'ic'))
            self.assertEqual((path/'nproc').read_text(), '4\n')
            self.assertEqual((path/'exe').read_text(), cj['exe']+'\n')
            expected = U.parse_namelist(B.C.render(B.namelist(cj)))
            self.assertEqual(U.parse_namelist((path/'calliope.in').read_text()), expected)
            g, m, u, initial = B.setup(cj['code'], cj['N'], cj['eps'], cj['refinement'])
            reader = B.G if cj['code'] == 'sr' else B.PG
            lk, sk, bk, tt = reader.read_restart(str(path/'ic'), g)
            self.assertEqual(tt, 0.)
            self.assertEqual(m.state(lk, sk, bk).tobytes(), u.tobytes())
            self.assertEqual(cj['initial'], initial)
            self.assertTrue(cj['gates']['readback_equal'])
            self.assertTrue(cj['gates']['pair_ic_equal'])

    def test_coarse_half_and_parent_epsilon_ic_identity(self):
        parent_hashes = {}
        for coarse, half in zip(self.paths[::2], self.paths[1::2]):
            a, b = [json.loads((p/'case.json').read_text()) for p in (coarse, half)]
            self.assertEqual(a['ic_md5'], b['ic_md5'])
            self.assertEqual(a['nstep']*2, b['nstep'])
            self.assertEqual(a['dt']/2, b['dt'])
            na, nb = [U.parse_namelist((p/'calliope.in').read_text()) for p in (coarse, half)]
            self.assertEqual(U.input_changes(na, nb, {('time_parameters', 'dt'), ('time_parameters', 'nstep')}), [])
            if a['code'] == 'parent':
                N = a['N']
                if N in parent_hashes:
                    self.assertEqual(parent_hashes[N], a['ic_md5'])
                parent_hashes[N] = a['ic_md5']

    def test_nonempty_and_protected_paths(self):
        sentinel = (self.paths[0]/'calliope.in').read_bytes()
        with self.assertRaisesRegex(ValueError, 'not empty'):
            B.generate(self.out, (16,32))
        self.assertEqual((self.paths[0]/'calliope.in').read_bytes(), sentinel)
        for protected in B.PROTECTED:
            for path in (protected, protected/'new_child'):
                with self.assertRaisesRegex(ValueError, 'reserved'):
                    B.generate(path, (16,32))

    def test_binary_and_grid_failure_do_not_create_output(self):
        for grids in ((), (16,), (16, 16), (17,)):
            out = Path(self.tmp.name)/'bad_spec'
            with self.assertRaises(ValueError):
                B.generate(out, grids)
            self.assertFalse(out.exists())
        out = Path(self.tmp.name)/'bad_binary'
        with mock.patch.object(B, 'binary_digest', return_value=None):
            with self.assertRaisesRegex(ValueError, 'binary MD5'):
                B.generate(out, (16,32))
        self.assertFalse(out.exists())

    def test_corrupt_roundtrip_prevents_case_list(self):
        out = Path(self.tmp.name)/'bad_readback'
        read = B.G.read_restart

        def corrupt(path, g):
            lk, sk, bk, tt = read(path, g)
            lk = lk.copy()
            lk[0, 0, 0] += 1e-14
            return lk, sk, bk, tt

        with mock.patch.object(B, 'binary_digest', side_effect=binary_digest), \
                mock.patch.object(B.G, 'read_restart', side_effect=corrupt):
            report, paths = B.generate(out, (16,32))
        self.assertFalse(report['pass_'])
        self.assertFalse((out/'cases_2b.txt').exists())
        self.assertEqual(len(paths), 16)
        self.assertTrue(any('IC byte roundtrip differs' in r['fails'] for r in report['cases']))

    def test_executable_attribute_hash_and_cli(self):
        with tempfile.TemporaryDirectory(prefix='binary_attrs_') as td:
            root = Path(td)
            file = root/'candidate'
            file.write_bytes(b'candidate')
            file.chmod(0o600)
            with mock.patch.object(B, 'ROOT', root):
                self.assertIsNone(B.binary_digest('candidate'))
                file.chmod(0o700)
                self.assertEqual(B.binary_digest('candidate'), B.md5(file))
        with mock.patch.object(B, 'generate', return_value=(dict(test_only=False, pass_=True), [])) as generate:
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(B.main([]), 0)
            generate.assert_called_once_with(B.DEFAULT_OUT, B.GRIDS)
        with mock.patch.object(B, 'generate', return_value=(dict(test_only=True, pass_=True), [])) as generate:
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(B.main(['--test-grids', '16,32']), 0)
            generate.assert_called_once_with(B.DEFAULT_OUT, (16, 32))


if __name__ == '__main__':
    unittest.main(verbosity=2)
