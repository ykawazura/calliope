#!/usr/bin/env python3
"""Fabricated-output and real small-grid IC tests; execute on TSUBAME only.

No Fortran, MPI, job or physical evolution is run. The fixture generates
canonical NP4 inputs, then creates consistent tables and dedicated timers.
The actual initial-state reader/check is exercised, without mocking it.
Only the executable digest is mocked because fabricated cases have no
binary. Independent tests reject the wrong digest and proc0-only timers.
"""
import copy
import json
import math
import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_ot2d_parent_calib as A  # noqa: E402

Q = A.Q


def write_table(path, a):
    np.savetxt(path, a, fmt='%.17e', header='fabricated timing probe')


def timer(nstep, total, header=A.RANK_HEADER):
    return (' ' + header + '\n   step (solve) %.17e %.17e 100.00 %%\n # of steps advanced %d\n'
            % (0.9*total, total, nstep))


def outputs(run, rate=0.02):
    cj = json.loads((run / 'case.json').read_text())
    n, dt, ini = cj['nstep'], cj['dt'], cj['initial']
    c = np.zeros((n+1, 20))
    c[:, 0], c[:, 1] = np.arange(n+1)*dt, dt
    a = ini['actual']
    c[:, 2] = a['mass']
    c[:, 4:7] = a['momentum']
    for col, name in ((7, 'E_kin'), (8, 'E_mag'), (9, 'E_int'), (10, 'E_total'), (11, 'rho_min'), (12, 'rho_max')):
        c[:, col] = a[name]
    c[:, 14] = -0.25  # D_min is div u, not a viscosity coefficient.
    f = np.zeros((n, 17))
    f[:, 0], f[:, 1] = np.arange(n)*dt, dt
    f[:, 2], f[:, 3], f[:, 4:7] = cj['dt_adv0'], np.finfo(float).max, ini['speeds']
    b = np.zeros((n, 30))
    b[:, 0], b[:, 1] = np.arange(n)*dt, dt
    b[:, 15:18] = [-0.01, -0.02, -0.03]  # hyper terms may be nonzero.
    for name, arr in (('conservation.dat', c), ('cfl.dat', f), ('budget.dat', b)):
        write_table(run / name, arr)
    shutil.copyfile(run / 'calliope.in', run / 'calliope_run.in')
    (run / 'exit_status').write_text('exit 0\n')
    (run / 'calliope.out.std').write_text(timer(n, 1+rate*n))


class FullCaseTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.base_tmp = tempfile.TemporaryDirectory(prefix='parentcalib_base_')
        cls.base = Path(cls.base_tmp.name) / 'runs'
        gates, paths = Q.generate(cls.base, grids=(16, 32))
        if not gates['pass_']:
            raise AssertionError(gates)
        for path in paths:
            outputs(path)

    @classmethod
    def tearDownClass(cls):
        cls.base_tmp.cleanup()

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='parentcalib_check_')
        self.root = Path(self.tmp.name) / 'runs'
        shutil.copytree(self.base, self.root)
        names = [Q.case_name(N, n) for N in (32, 16) for n in Q.NSTEPS]
        (self.root / 'cases_parent_calib.txt').write_text(''.join(str(self.root/name)+'\n' for name in names))
        self.run = self.root / Q.case_name(16, 10)
        self.cj = json.loads((self.run / 'case.json').read_text())
        self.mock = patch.object(A, 'binary_digest', return_value=Q.EXE_MD5)
        self.mock.start()

    def tearDown(self):
        self.mock.stop()
        self.tmp.cleanup()

    def check(self):
        return A.check_run(self.run)

    def metadata(self, change):
        cj = json.loads((self.run / 'case.json').read_text())
        change(cj)
        (self.run / 'case.json').write_text(json.dumps(cj))

    def alter_input(self, old, new, executed=False, rehash=True):
        p = self.run / ('calliope_run.in' if executed else 'calliope.in')
        text = p.read_text()
        self.assertIn(old, text)
        p.write_text(text.replace(old, new, 1))
        if not executed and rehash:
            self.metadata(lambda cj: cj.update(calliope_in_md5=Q.md5(p)))

    def alter_table(self, name, change):
        p = self.run / name
        a = np.atleast_2d(np.loadtxt(p))
        result = change(a)
        write_table(p, a if result is None else result)

    def test_valid_actual_ic_and_tables(self):
        rec = self.check()
        self.assertTrue(rec['pass_'], rec['notes'])
        self.assertTrue(rec['initial']['pass_'])
        self.assertEqual(rec['timer']['aggregation'], 'rank_max')
        self.assertEqual(rec['tables']['checks']['budget_zero_columns'], list(range(11,16))+list(range(21,31)))
        self.assertEqual(rec['tables']['checks']['hyper_terms_not_forced_zero'], [16,17,18])
        self.assertLess(self.cj['initial']['actual']['E_int'], 0)

    def test_input_physics_even_when_hash_is_updated(self):
        self.alter_input('  C_shock = 0.0d0', '  C_shock = 1.0d0')
        self.assertFalse(self.check()['pass_'])

    def test_canonical_zero_rejects_tiny_nonzero(self):
        self.alter_input('  nu = 0.0d0', '  nu = 1.0d-15')
        self.assertFalse(self.check()['pass_'])

    def test_dt_prescription_rejects_small_self_consistent_change(self):
        cj = json.loads((self.run / 'case.json').read_text())
        cj['dt'] *= 1 + 1e-9
        cj['t_end'] = cj['dt']*cj['nstep']
        cj['initial']['dt'] = cj['dt']
        cj['initial']['dt_over_adv'] = cj['dt']/cj['dt_adv0']
        text = Q.C.render(Q.C.make_nml(**Q.input_parameters(cj['N'],cj['nstep'],cj['dt'])))
        for filename in ('calliope.in','calliope_run.in'):
            (self.run / filename).write_text(text)
        cj['calliope_in_md5'] = Q.md5(self.run / 'calliope.in')
        (self.run / 'case.json').write_text(json.dumps(cj))
        self.assertTrue(A.input_check(self.run,cj)['pass_'])
        self.assertFalse(A.initial_check(self.run,cj)['pass_'])

    def test_executed_input_only_wall_limit_may_change(self):
        text = (self.run / 'calliope_run.in').read_text()
        old = next(s for s in text.splitlines() if 'max_wall_time' in s)
        self.alter_input(old, '  max_wall_time = 0.01d0', executed=True)
        self.assertTrue(self.check()['pass_'])
        self.alter_input('  beta0 = 2.0d0', '  beta0 = 3.0d0', executed=True)
        self.assertFalse(self.check()['pass_'])

    def test_duplicate_and_unknown_namelist_assignment(self):
        self.alter_input('  beta0 = 2.0d0', '  beta0 = 2.0d0\n  beta0 = 3.0d0')
        self.assertFalse(self.check()['pass_'])

    def test_metadata_canonical_nested_values(self):
        self.metadata(lambda c: c['mpi'].update(dim1=4))
        self.assertFalse(self.check()['pass_'])

    def test_initial_metadata_or_timestep_tamper(self):
        self.metadata(lambda c: c['initial']['actual'].update(beta_lab=2.0))
        self.assertFalse(self.check()['pass_'])

    def test_ic_corruption_with_updated_hash(self):
        p = self.run / 'ic/mx.dat'
        data = np.fromfile(p, dtype=np.complex128)
        data[1] += 1e-5
        data.tofile(p)
        self.metadata(lambda c: c.update(ic_md5=Q.hashes(self.run / 'ic')))
        self.assertFalse(self.check()['pass_'])

    def test_ic_hash_or_file_set(self):
        (self.run / 'ic/extra').write_text('extra')
        self.assertFalse(self.check()['pass_'])

    def test_nonzero_integrating_factor_time(self):
        p = self.run / 'ic/time.dat'
        header = p.read_text().splitlines()[0]
        p.write_text(header+'\n0.0 1.0\n')
        self.metadata(lambda c: c.update(ic_md5=Q.hashes(self.run / 'ic')))
        self.assertFalse(self.check()['pass_'])

    def test_status_ranks_executable_and_binary(self):
        for path, bad in (('exit_status', 'exit 1'), ('nproc', '16'), ('exe', 'bin/other')):
            p = self.run / path
            old = p.read_text()
            p.write_text(bad)
            self.assertFalse(self.check()['pass_'])
            p.write_text(old)
        with patch.object(A, 'binary_digest', return_value='different'):
            self.assertFalse(self.check()['pass_'])

    def test_all_table_shapes_and_finite_values(self):
        for name in A.TABLES:
            p, old = self.run / name, (self.run / name).read_text()
            self.alter_table(name, lambda a: a[:, :-1])
            self.assertFalse(self.check()['pass_'], name)
            p.write_text(old)
            self.alter_table(name, lambda a: a.__setitem__((0, 2), np.nan))
            self.assertFalse(self.check()['pass_'], name)
            p.write_text(old)

    def test_fixed_dt_and_exact_time_sequence(self):
        for name in A.TABLES:
            p, old = self.run / name, (self.run / name).read_text()
            self.alter_table(name, lambda a: a.__setitem__((1, 1), 2*a[1,1]))
            self.assertFalse(self.check()['pass_'])
            p.write_text(old)
            self.alter_table(name, lambda a: a.__setitem__((1, 0), a[1,0]+self.cj['dt']/10))
            self.assertFalse(self.check()['pass_'])
            p.write_text(old)

    def test_only_xy_enters_cfl_and_each_row_is_recomputed(self):
        self.alter_table('cfl.dat', lambda a: a.__setitem__((slice(1,None), 6), 100.))
        self.assertTrue(self.check()['pass_'])  # z recorded, excluded from active sum.
        def wrong(a):
            dl = 2*math.pi/self.cj['N']
            a[:, 2] = .5/(a[:, 4]/dl+a[:, 5]/dl+a[:, 6]/math.pi)
        self.alter_table('cfl.dat', wrong)
        self.assertFalse(self.check()['pass_'])

    def test_cfl_runtime_change_can_be_valid(self):
        def changed(a):
            a[1:,4] *= 1.01
            dl = 2*math.pi/self.cj['N']
            a[:,2] = .5/(a[:,4]/dl+a[:,5]/dl)
        self.alter_table('cfl.dat', changed)
        self.assertTrue(self.check()['pass_'])

    def test_explicit_viscous_bound_and_dt_exceedance(self):
        self.alter_table('cfl.dat', lambda a: a.__setitem__((0,3), self.cj['dt']/2))
        self.assertFalse(self.check()['pass_'])

    def test_zero_indicators_but_not_divu_or_hyper(self):
        for name, columns in (('cfl.dat', range(7,17)), ('conservation.dat', [13,15,16,17]),
                              ('budget.dat', list(range(10,15))+list(range(20,30)))):
            p, old = self.run / name, (self.run / name).read_text()
            for column in columns:
                self.alter_table(name, lambda a, k=column: a.__setitem__((0,k), 1e-4))
                self.assertFalse(self.check()['pass_'], '%s column %d' % (name,column+1))
                p.write_text(old)

    def test_initial_conservation_corruption_and_wrong_internal_energy(self):
        for col in (2,4,7,8,9,10,11,12):
            p, old = self.run / 'conservation.dat', (self.run / 'conservation.dat').read_text()
            self.alter_table('conservation.dat', lambda a, k=col: a.__setitem__((0,k), a[0,k]+0.1))
            self.assertFalse(self.check()['pass_'])
            p.write_text(old)

    def test_chunks_and_missing_tables(self):
        (self.run / 'chunk_1').mkdir()
        self.assertFalse(self.check()['pass_'])
        (self.run / 'chunk_1').rmdir()
        (self.run / 'budget.dat').unlink()
        self.assertFalse(self.check()['pass_'])

    def test_valid_and_invalid_pairs(self):
        short = self.check()
        long = A.check_run(self.root / Q.case_name(16,110))
        p = A.check_pair(short,long,self.root)
        self.assertTrue(p['pass_'], p['notes'])
        self.assertAlmostEqual(p['seconds_per_step'], .02)
        for change in (dict(pass_=False), dict(dt=2*long['dt']), dict(nstep=10)):
            self.assertFalse(A.check_pair(short,dict(long,**change),self.root)['pass_'])
        bad = copy.deepcopy(long)
        bad['input']['ic_md5']['mx.dat'] = 'different'
        self.assertFalse(A.check_pair(short,bad,self.root)['pass_'])
        bad = copy.deepcopy(long)
        bad['timer']['solve_seconds'] = short['timer']['solve_seconds']
        self.assertFalse(A.check_pair(short,bad,self.root)['pass_'])
        bad['timer']['aggregation'] = 'proc0'
        self.assertFalse(A.check_pair(short,bad,self.root)['pass_'])

    def test_matrix_and_full_path_order_gate_cost(self):
        with patch.object(Q, 'GRIDS', (16,32)):
            result = A.analyze(self.root)
            self.assertTrue(result['pass_'], result['notes'])
            p = self.root / 'cases_parent_calib.txt'
            lines = p.read_text().splitlines()
            p.write_text('\n'.join(lines[::-1])+'\n')
            result = A.analyze(self.root)
            self.assertFalse(result['pass_'])
            self.assertTrue(all(not r['usable_for_cost'] for r in result['pairs']))
            p.write_text('\n'.join(str(Path(s).name) for s in lines)+'\n')
            self.assertFalse(A.analyze(self.root)['pass_'])
            p.write_text('\n'.join(lines)+'\n')
            (self.root / 'extra').mkdir()
            self.assertFalse(A.analyze(self.root)['pass_'])


class PureTests(unittest.TestCase):
    def test_parser_rejects_hidden_overrides(self):
        self.assertEqual(A.parse_namelist("! hi\n&g\nx = 'foo!bar' ! tail\ny = T\n/\n"),
                         dict(g=dict(x='foo!bar',y=True)))
        for text in ('&g\nx=1\nx=2\n/', '&g\nx=1\n/\n&g\nx=2\n/', '&g\nx=1,y=2\n/', '&g\nx=1'):
            with self.assertRaises(ValueError):
                A.parse_namelist(text)
        self.assertFalse(A.same({'a':1,'extra':2},{'a':1}))
        self.assertFalse(A.same(True,1))
        self.assertFalse(A.same(1e-15,0.0))
        self.assertFalse(A.same(1e-6*(1+1e-9),1e-6))

    def test_timer_rank_max_only(self):
        with tempfile.TemporaryDirectory(prefix='parentcalib_timer_') as td:
            root = Path(td)
            path = root / 'calliope.out.std'
            path.write_text(' Advance steps 999 minutes\n'+timer(10,2.0))
            self.assertEqual(A.timer_check(root,10)['solve_seconds'],2.0)
            for text in (timer(10,2.,'MHD_COMP_ISOTH timers [s] (proc0)'),
                         timer(10,2.)+timer(10,2.), timer(11,2.), timer(10,float('nan')),
                         timer(10,-1.), timer(10,2.).replace('1.80000000000000004e+00','3.0')):
                path.write_text(text)
                self.assertFalse(A.timer_check(root,10)['pass_'],text)

    def test_cost_excludes_every_invalid_pair_and_keeps_sr_separate(self):
        pairs = [dict(N=N,pass_=True,usable_for_cost=True,seconds_per_step=.02) for N in (128,256)]
        c = A.future_costs(pairs)
        self.assertTrue(c['complete'])
        self.assertEqual(c['total_steps'],11004)
        self.assertAlmostEqual(c['total_parent_core_h'],4*.02*11004/3600)
        self.assertTrue(c['parent_only'])
        self.assertFalse(c['sr_cost_included'])
        for bad in (dict(pass_=False),dict(usable_for_cost=False),dict(seconds_per_step=0),
                    dict(seconds_per_step=float('nan')),dict(seconds_per_step=None)):
            changed = [dict(pairs[0],**bad),pairs[1]]
            result = A.future_costs(changed)
            self.assertFalse(result['complete'])
            self.assertIsNone(result['total_parent_core_h'])
            self.assertIsNone(result['runs'][0]['core_h'])
        self.assertFalse(A.future_costs(pairs+[pairs[0]])['complete'])


if __name__ == '__main__':
    unittest.main(verbosity=2)
