#!/usr/bin/env python3
"""Fabricated-output tests of the OT2D timing gates; execute on TSUBAME only.

No Fortran run is made. The full 24-case matrix has small fabricated IC
bytes and a mocked initial-state recheck. A separate small-grid test checks
the actual IC/recovery/sensor path. Corruptions exercise the distinctions
between recorded timings and timings usable for later cost estimates.
"""
import copy
import json
import math
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_ot2d_calib as A   # noqa: E402

O, G = A.O, A.G


def table_file(path, arr):
    np.savetxt(path, arr, fmt='%.17e', header='fabricated table')


def timer(solve, nstep, aggregation='rank_max'):
    if aggregation == 'rank_max':
        head = ' SRMHD_COMP_ISOTH ' + A.RANK_HEADER
        line = '   step (solve) %.17e %.17e 100.00 %%' % (0.9*solve, solve)
    else:
        head = ' SRMHD_COMP_ISOTH timers [s] (proc0)'
        line = '   step (solve) %.17e 100.00 %%' % solve
    return head + '\n' + line + '\n # of steps advanced %d\n' % nstep


def fixture(root, N=128, eps=0.05, branch='quiet', nstep=10, rate=0.02):
    cj = O.expected_case(N, eps, branch, nstep)
    run = Path(root) / cj['case']
    run.mkdir(parents=True)
    A.SC.write_case(str(run), nproc=O.NPROC, header='fixture ' + cj['case'], **O.input_parameters(N, eps, nstep))
    p = run / 'calliope.in'
    p.write_text(p.read_text() + A.SC.render({'reg_parameters':
                  dict(reg_on=True, reg_C2=O.REG_C2, cfl_reg=O.CFL_REG)}))
    (run / 'calliope_run.in').write_text(p.read_text())
    (run / 'ic').mkdir()
    for name in G.NAMES:
        (run / 'ic' / (name + '.dat')).write_bytes(('same IC ' + name).encode())
    (run / 'ic/time.dat').write_text('tt tst\n0 0\n')
    (run / 'exe').write_text(O.EXE + '\n')
    cj.update(ic_md5=O.hashes(run / 'ic'), calliope_in_md5=O.md5(p),
              gates=dict(pass_=True, fails=[]), initial_sensor={}, expected={}, actual={}, primitive_errors={})
    (run / 'case.json').write_text(json.dumps(cj))
    (run / 'exit_status').write_text('exit 0\n')
    for name, cols in A.TABLES.items():
        rows = nstep + (name == 'conservation.dat')
        a = np.ones((rows, cols))
        a[:, 0], a[:, 1] = np.arange(rows)*cj['dt'], cj['dt']
        if name == 'cfl.dat':
            a[:, 2] = cj['dt_adv']
        if name == 'reg.dat':
            a[:, 2] = cj['dt_reg']
            a[:, 3:] = [0, 0, 0] if branch == 'quiet' else [0.75, 0.25, 0.03]
        table_file(run / name, a)
    (run / 'calliope.out.std').write_text(timer(2.0 + rate*nstep, nstep))
    return run, cj


def init_pass(*args):
    return dict(pass_=True, notes=[], diagnostics={})


class GateTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='otcalib_test_')
        self.root = Path(self.tmp.name)
        self.run, self.cj = fixture(self.root)
        self.mock = patch.object(A, 'initial_check', side_effect=init_pass)
        self.mock.start()

    def tearDown(self):
        self.mock.stop()
        self.tmp.cleanup()

    def test_valid_run_and_column_counts(self):
        r = A.check_run(self.run)
        self.assertTrue(r['pass_'], r['notes'])
        self.assertEqual(r['timer']['aggregation'], 'rank_max')
        self.assertEqual(r['tables']['checks']['conservation.dat']['rows'], 11)
        self.assertEqual(r['tables']['checks']['budget.dat']['rows'], 10)
        self.assertEqual(r['tables']['checks']['cfl.dat']['columns'], 7)

    def test_status_and_missing(self):
        (self.run / 'exit_status').write_text('incomplete')
        self.assertFalse(A.check_run(self.run)['pass_'])
        (self.run / 'exit_status').unlink()
        self.assertFalse(A.check_run(self.run)['pass_'])
        (self.run / 'case.json').unlink()
        self.assertFalse(A.check_run(self.run)['pass_'])

    def test_metadata_and_input_hashes(self):
        for key, val in (('dt', self.cj['dt']*2), ('dt_adv', self.cj['dt_adv']*1.01), ('nproc', 8)):
            cj = dict(self.cj, **{key: val})
            self.assertFalse(A.input_check(self.run, cj)['pass_'])
        p = self.run / 'ic/lnD.dat'
        p.write_bytes(p.read_bytes() + b'changed')
        self.assertFalse(A.input_check(self.run, self.cj)['pass_'])

    def test_executed_input(self):
        p = self.run / 'calliope_run.in'
        text = p.read_text()
        p.write_text(A.GV.set_value(text, 'terminate', 'max_wall_time', 0.01))
        self.assertTrue(A.input_check(self.run, self.cj)['pass_'])
        p.write_text(A.GV.set_value(text, 'reg_parameters', 'reg_C2', 0.6))
        self.assertFalse(A.input_check(self.run, self.cj)['pass_'])

    def test_table_missing_wrong_count_nonfinite(self):
        p = self.run / 'budget.dat'
        original = np.loadtxt(p)
        for bad in (original[:-1], original[:, :-1], np.vstack([original, original[-1]])):
            table_file(p, bad)
            self.assertFalse(A.table_checks(self.run, self.cj)['pass_'])
        bad = original.copy()
        bad[3, 7] = np.nan
        table_file(p, bad)
        self.assertFalse(A.table_checks(self.run, self.cj)['pass_'])
        p.unlink()
        self.assertFalse(A.table_checks(self.run, self.cj)['pass_'])

    def test_time_sequence_and_fixed_dt(self):
        p = self.run / 'cfl.dat'
        a = np.loadtxt(p)
        for col, change in ((0, 1e-5*self.cj['dt']), (1, self.cj['dt']*0.01), (2, self.cj['dt_adv']*0.01)):
            b = a.copy()
            b[5, col] += change
            table_file(p, b)
            self.assertFalse(A.table_checks(self.run, self.cj)['pass_'])

    def test_reg_bound_and_branch(self):
        p = self.run / 'reg.dat'
        a = np.loadtxt(p)
        b = a.copy()
        b[4, 2] *= 1.01
        table_file(p, b)
        self.assertFalse(A.table_checks(self.run, self.cj)['pass_'])
        b = a.copy()
        b[4, 3] = 1e-30
        table_file(p, b)
        self.assertFalse(A.table_checks(self.run, self.cj)['pass_'])
        run, cj = fixture(self.root, branch='active')
        self.assertTrue(A.table_checks(run, cj)['pass_'])
        b = np.loadtxt(run / 'reg.dat')
        b[9, 3] = 0
        table_file(run / 'reg.dat', b)
        self.assertFalse(A.table_checks(run, cj)['pass_'])

    def test_chunks_not_accepted(self):
        (self.run / 'chunk_1').mkdir()
        self.assertFalse(A.table_checks(self.run, self.cj)['pass_'])

    def test_timer_header_steps_and_numbers(self):
        p = self.run / 'calliope.out.std'
        p.write_text(timer(3., 10, 'proc0'))
        r = A.timer_check(self.run, 10)
        self.assertTrue(r['pass_'])
        self.assertEqual(r['aggregation'], 'proc0')
        for text in (timer(3., 9), timer(-1., 10), timer(float('nan'), 10),
                     timer(3., 10).replace(A.RANK_HEADER, 'unlabelled values')):
            p.write_text(text)
            self.assertFalse(A.timer_check(self.run, 10)['pass_'])

    def test_pair_positive_difference_and_aggregation(self):
        run, _ = fixture(self.root, nstep=110)
        a, b = A.check_run(self.run), A.check_run(run)
        r = A.check_pair(a, b, self.root)
        self.assertTrue(r['pass_'], r['notes'])
        self.assertAlmostEqual(r['seconds_per_step'], 0.02)
        self.assertTrue(math.isclose(r['core_h_per_gridpoint_step'],
                                    O.NPROC*.02/(3600*2*128**2), rel_tol=1e-12, abs_tol=0.))
        for total in (a['timer']['solve_seconds'], a['timer']['solve_seconds'] - 1):
            bb = copy.deepcopy(b)
            bb['timer']['solve_seconds'] = total
            self.assertFalse(A.check_pair(a, bb, self.root)['usable_for_cost'])
        bb = copy.deepcopy(b)
        bb['timer']['aggregation'] = 'proc0'
        self.assertFalse(A.check_pair(a, bb, self.root)['pass_'])
        aa = copy.deepcopy(a)
        aa['timer']['aggregation'] = 'proc0'
        self.assertFalse(A.check_pair(aa, bb, self.root)['usable_for_cost'])
        aa = copy.deepcopy(a)
        aa['pass_'] = False
        self.assertEqual(A.check_pair(aa, b, self.root)['classification'], 'record_only')


class MatrixTests(unittest.TestCase):
    def test_matrix_and_future_envelopes(self):
        with tempfile.TemporaryDirectory(prefix='otcalib_test_') as td, patch.object(A, 'initial_check', side_effect=init_pass):
            root, names = Path(td), []
            for N in sorted(O.GRIDS, reverse=True):
                for eps in O.EPS:
                    for branch in O.BRANCHES:
                        for n in O.NSTEPS:
                            rate = (N/128)*(1 + eps)*(1 if branch == 'quiet' else 1.6)
                            run, _ = fixture(root, N, eps, branch, n, rate)
                            names.append(run.name)
            lines = [os.path.relpath(root / n, O.ROOT) for n in names]
            (root / 'cases_calib.txt').write_text('\n'.join(lines) + '\n')
            r = A.analyze(root)
            self.assertTrue(r['pass_'], r['notes'])
            self.assertEqual(len(r['cases']), 24)
            self.assertEqual(len(r['pairs']), 12)
            f = r['future_cost']
            self.assertTrue(f['complete'])
            self.assertEqual(len(f['runs']), 12)
            self.assertIsNone(f['points'])
            # Known synthetic rate at N=128, eps=.05: 1.05 s/step.
            # Check allocated work explicitly so a stale NP16 factor fails.
            row0 = next(row for row in f['runs'] if row['N'] == 128 and row['eps'] == .05)
            self.assertEqual(row0['ranks'], 4)
            expected_work = 4*row0['nstep']*1.05/3600
            np.testing.assert_allclose(row0['paths']['quiet']['core_h'],
                                       [expected_work, expected_work], rtol=1e-12, atol=0.)
            for row in f['runs']:
                self.assertEqual(row['nstep'], 24*row['m'])
                self.assertAlmostEqual(row['eps']*row['dt']*row['nstep'], 6.)
                self.assertLessEqual(row['dt'], 0.5*row['dt_adv'])
                self.assertLessEqual(row['dt'], row['dt_reg'])
                for path in row['paths'].values():
                    expected = 'measured epsilon' if row['eps'] in O.EPS else 'measured endpoint envelope'
                    self.assertEqual(path['epsilon_estimate'], expected)
            (root / 'cases_calib.txt').write_text('\n'.join('irrelevant/prefix/' + n for n in names))
            bad = A.analyze(root)
            self.assertFalse(bad['pass_'])
            self.assertFalse(bad['future_cost']['complete'])
            self.assertTrue(all(not p['usable_for_cost'] for p in bad['pairs']))
            (root / 'cases_calib.txt').write_text('\n'.join(lines[::-1]))
            self.assertFalse(A.analyze(root)['pass_'])

    def test_failed_endpoint_never_used(self):
        pairs = [dict(N=N, eps=e, branch=b, seconds_per_step=1 + e,
                      usable_for_cost=True) for N in O.GRIDS for e in O.EPS for b in O.BRANCHES]
        pairs[0]['usable_for_cost'] = False
        r = A.future_costs(pairs)
        self.assertFalse(r['complete'])
        self.assertIsNone(r['total_core_h_range'])
        row = next(x for x in r['runs'] if x['N'] == O.GRIDS[0] and x['eps'] == 0.1)
        self.assertEqual(row['missing_paths'], ['quiet'])


class InitialStateTests(unittest.TestCase):
    def test_real_initial_state_recheck(self):
        with tempfile.TemporaryDirectory(prefix='otcalib_state_') as td:
            root = Path(td)
            for branch in O.BRANCHES:
                g, m, u, analytic, cj = O.setup(16, 0.05, branch)
                p = root / branch
                p.mkdir()
                G.write_restart(str(p / 'ic'), g, u[0], tuple(u[1:4]), tuple(u[4:7]))
                state = O.inspect_state(g, m, u, analytic, branch)
                cj.update({k: state[k] for k in ('initial_sensor', 'expected', 'actual', 'primitive_errors')})
                result = A.initial_check(p, cj)
                self.assertTrue(result['pass_'], result['notes'])
                cj['initial_sensor'] = dict(cj['initial_sensor'], nu_ratio=99.)
                self.assertFalse(A.initial_check(p, cj)['pass_'])


if __name__ == '__main__':
    unittest.main(verbosity=2)
