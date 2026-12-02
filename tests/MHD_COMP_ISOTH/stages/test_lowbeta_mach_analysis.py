#!/usr/bin/env python3
"""Synthetic checks for Mach-scan completion, prefix health and cost stops."""
import hashlib
import json
import math
import tempfile
import unittest
from pathlib import Path

import numpy as np

import analyze_lowbeta_mach as mach
import gen_ic
from test_lowbeta import fixture


CRITERIA = dict(version=1, min_limit_ratio=0.1, end_turnovers=2.0,
                budget_identity=1e-10, divB=1e-13, dt_over_limit=1+1e-10)


class MachAnalysisTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        (self.root / 'mach_criteria.json').write_text(json.dumps(CRITERIA))

    def tearDown(self):
        self.temp.cleanup()

    def case(self, name='case', fraction=1, batch='turb', beta=0.01, N=16):
        path, info = fixture(self.root / name, t_fraction=fraction, batch=batch, beta=beta, N=N)
        info['tau0'] = info['t_end']/2
        (path / 'case.json').write_text(json.dumps(info))
        cfl = np.loadtxt(path / 'cfl.dat')
        manifest = ''.join(hashlib.md5(p.read_bytes()).hexdigest() + '  ' +
                           str(p.relative_to(path)) + '\n' for p in sorted((path / 'ic').glob('*.dat')))
        (path / 'generated.md5').write_text(manifest)
        calibration = dict(initial_limit=float(min(cfl[0, 2:4])),
                           initial_adv=float(cfl[0, 2]), initial_visc=float(cfl[0, 3]),
                           beta0=info['beta0'], Ms=info['Ms'], N=info['N'],
                           source_case='calib/source',
                           ic_manifest_sha256=hashlib.sha256(manifest.encode()).hexdigest())
        (path / 'calibration.json').write_text(json.dumps(calibration))
        return path, info

    def analyze(self, path):
        result = mach.analyze_case(path)
        json.dumps(result, allow_nan=False)
        return result

    def test_complete_physical_case_passes(self):
        path, _ = self.case()
        result = self.analyze(path)
        self.assertTrue(result['ok'], result)
        self.assertTrue(result['complete'])
        self.assertTrue(result['prefix_ok'])
        self.assertEqual(result['outcome'], 'pass')
        self.assertEqual(result['limit_ratio_min'], 1)

    def test_healthy_partial_checkpoint_never_passes(self):
        path, _ = self.case(fraction=0.5)
        result = self.analyze(path)
        self.assertFalse(result['ok'])
        self.assertFalse(result['complete'])
        self.assertTrue(result['prefix_ok'], result)
        self.assertEqual(result['outcome'], 'checkpoint')

    def test_stale_final_restart_invalidates_prefix_coverage(self):
        path, _ = self.case(fraction=0.5)
        grid = mach.base.grid_of(path)
        lk, mk, bk, time = gen_ic.read_restart(path / 'restart', grid)
        gen_ic.write_restart(path / 'restart', grid, lk, mk, bk, tt=time/2)
        result = self.analyze(path)
        self.assertFalse(result['prefix_checks']['diagnostic_coverage'])
        self.assertFalse(result['prefix_ok'])
        self.assertFalse(result['complete'])
        self.assertFalse(result['ok'])
        self.assertEqual(result['outcome'], 'incomplete')

    def test_limit_cost_uses_every_row_and_not_actual_dt(self):
        path, _ = self.case(fraction=0.5)
        # Alter the calibration scale to make one interior CFL bound cross
        # the frozen 0.1 threshold, while all actual steps remain valid.
        calibration = json.loads((path / 'calibration.json').read_text())
        for key in ('initial_limit', 'initial_adv', 'initial_visc'):
            calibration[key] *= 10
        (path / 'calibration.json').write_text(json.dumps(calibration))
        cfl = np.loadtxt(path / 'cfl.dat')
        cfl[10, 2:4] *= 0.9
        np.savetxt(path / 'cfl.dat', cfl)
        result = self.analyze(path)
        self.assertTrue(result['prefix_ok'], result)
        self.assertEqual(result['outcome'], 'cost_limit')
        self.assertAlmostEqual(result['limit_ratio_min'], 0.09)
        self.assertAlmostEqual(result['actual_dt_ratio_min'], 0.05)
        self.assertFalse(result['ok'])

    def test_cost_ratio_includes_archived_chunks(self):
        path, _ = self.case()
        chunk = path / 'chunk_1'
        chunk.mkdir()
        for filename in ('conservation.dat', 'cfl.dat', 'budget.dat'):
            table = np.loadtxt(path / filename)
            if filename == 'cfl.dat':
                table[10, 2:4] *= 0.9
            np.savetxt(chunk / filename, table[:200])
            np.savetxt(path / filename, table[200:])
        calibration = json.loads((path / 'calibration.json').read_text())
        for key in ('initial_limit', 'initial_adv', 'initial_visc'):
            calibration[key] *= 10
        (path / 'calibration.json').write_text(json.dumps(calibration))
        result = self.analyze(path)
        self.assertTrue(result['prefix_ok'], result)
        self.assertAlmostEqual(result['limit_ratio_min'], 0.09)
        self.assertEqual(result['outcome'], 'cost_limit')

    def test_small_actual_dt_alone_does_not_trigger_cost_limit(self):
        path, _ = self.case()
        calibration = json.loads((path / 'calibration.json').read_text())
        for key in ('initial_limit', 'initial_adv', 'initial_visc'):
            calibration[key] *= 7
        (path / 'calibration.json').write_text(json.dumps(calibration))
        result = self.analyze(path)
        self.assertLess(result['actual_dt_ratio_min'], 0.1)
        self.assertGreater(result['limit_ratio_min'], 0.1)
        self.assertTrue(result['ok'])

    def test_wall_budget_and_explicit_dt_stop_are_cost_not_failure(self):
        for reason in ('wall_budget', 'dt_limit'):
            path, _ = self.case(reason, fraction=0.5)
            (path / 'execution_stop.json').write_text(json.dumps(dict(reason=reason)))
            result = self.analyze(path)
            self.assertEqual(result['outcome'], 'cost_limit')
            self.assertEqual(result['stop_reason'], reason)
            self.assertTrue(result['prefix_ok'])
            self.assertFalse(result['ok'])

    def test_explicit_diagnostic_failure_never_becomes_checkpoint(self):
        path, _ = self.case(fraction=0.5)
        (path / 'execution_stop.json').write_text(json.dumps(dict(reason='diagnostic_failure')))
        result = self.analyze(path)
        self.assertEqual(result['outcome'], 'fail')
        self.assertFalse(result['ok'])

    def test_diagnostic_failure_wins_over_cost_stop(self):
        path, _ = self.case(fraction=0.5)
        (path / 'execution_stop.json').write_text(json.dumps(dict(reason='wall_budget')))
        budget = np.loadtxt(path / 'budget.dat')
        budget[10, 25] = 1e-5
        np.savetxt(path / 'budget.dat', budget)
        result = self.analyze(path)
        self.assertEqual(result['outcome'], 'fail')
        self.assertFalse(result['prefix_checks']['budget_identity'])

    def test_missing_diagnostics_or_interior_coverage_cannot_pass(self):
        path, _ = self.case('missing')
        (path / 'budget.dat').unlink()
        result = self.analyze(path)
        self.assertFalse(result['ok'])
        self.assertEqual(result['outcome'], 'incomplete')
        self.assertFalse(result['prefix_ok'])
        path, _ = self.case('interior')
        cfl = np.loadtxt(path / 'cfl.dat')
        np.savetxt(path / 'cfl.dat', np.delete(cfl, 4, axis=0))
        result = self.analyze(path)
        self.assertFalse(result['ok'])
        self.assertFalse(result['prefix_checks']['diagnostic_coverage'])

    def test_nan_and_nonnumeric_diagnostics_fail_serializably(self):
        for name in ('nan', 'text'):
            path, _ = self.case(name)
            cfl = np.loadtxt(path / 'cfl.dat')
            if name == 'nan':
                cfl[5, 2] = np.nan
                np.savetxt(path / 'cfl.dat', cfl)
            else:
                with (path / 'cfl.dat').open('a') as stream:
                    stream.write('not a numeric diagnostic row\n')
            result = self.analyze(path)
            self.assertEqual(result['outcome'], 'fail')
            self.assertFalse(result['ok'])

    def test_zero_limits_and_negative_density_fail(self):
        for name in ('limit', 'density'):
            path, _ = self.case(name)
            filename, column = ('cfl.dat', 3) if name == 'limit' else ('conservation.dat', 11)
            table = np.loadtxt(path / filename)
            table[5, column] = 0
            np.savetxt(path / filename, table)
            result = self.analyze(path)
            self.assertEqual(result['outcome'], 'fail')

    def test_missing_or_invalid_calibration_cannot_pass(self):
        path, _ = self.case('missing')
        (path / 'calibration.json').unlink()
        self.assertEqual(self.analyze(path)['outcome'], 'incomplete')
        for name, value in (('nan', math.nan), ('text', '0.1'), ('zero', 0)):
            path, _ = self.case(name)
            (path / 'calibration.json').write_text(json.dumps(dict(initial_limit=value)))
            self.assertEqual(self.analyze(path)['outcome'], 'fail')

    def test_calibration_identity_and_initial_bound_consistency(self):
        mismatches = [('initial_adv', None), ('initial_visc', None),
                      ('initial_limit', 1.0), ('beta0', 0.1), ('Ms', 2.0),
                      ('N', 64), ('ic_manifest_sha256', '0'*64), ('source_case', '')]
        for index, (key, value) in enumerate(mismatches):
            with self.subTest(key=key):
                path, _ = self.case('identity%d' % index)
                calibration = json.loads((path / 'calibration.json').read_text())
                if value is None:
                    calibration.pop(key)
                else:
                    calibration[key] = value
                (path / 'calibration.json').write_text(json.dumps(calibration))
                result = self.analyze(path)
                self.assertEqual(result['outcome'], 'fail', result)
                self.assertFalse(result['ok'])

    def test_changed_ic_manifest_invalidates_calibration(self):
        path, _ = self.case()
        with (path / 'generated.md5').open('a') as stream:
            stream.write('changed checksum manifest\n')
        self.assertEqual(self.analyze(path)['outcome'], 'fail')

    def test_solver_dt_stop_is_failure_not_healthy_checkpoint(self):
        path, _ = self.case(fraction=0.5)
        (path / 'exit_status').write_text('dt_stop\n')
        result = self.analyze(path)
        self.assertTrue(result['prefix_ok'])
        self.assertFalse(result['ok'])
        self.assertEqual(result['outcome'], 'fail')

    def test_nonzero_solver_exit_cannot_be_excused_by_wall_budget(self):
        path, _ = self.case(fraction=0.5)
        (path / 'exit_status').write_text('exit 1\n')
        (path / 'execution_stop.json').write_text(json.dumps(dict(reason='wall_budget')))
        result = self.analyze(path)
        self.assertTrue(result['prefix_ok'])
        self.assertFalse(result['ok'])
        self.assertEqual(result['outcome'], 'fail')

    def test_overflowed_normalized_limits_cannot_pass(self):
        path, _ = self.case()
        calibration = json.loads((path / 'calibration.json').read_text())
        for key in ('initial_limit', 'initial_adv', 'initial_visc'):
            calibration[key] = 1e-320
        (path / 'calibration.json').write_text(json.dumps(calibration))
        with np.errstate(over='ignore'):
            result = self.analyze(path)
        self.assertFalse(result['ok'])
        self.assertEqual(result['outcome'], 'fail')

    def test_wrong_protocol_target_cannot_pass(self):
        path, info = self.case()
        info['tau0'] *= 2
        (path / 'case.json').write_text(json.dumps(info))
        result = self.analyze(path)
        self.assertFalse(result['ok'])
        self.assertFalse(result['target_matches_criteria'])
        self.assertFalse(result['complete'])

    def test_calibration_is_measured_not_physics_pass(self):
        path, _ = self.case(batch='calib')
        result = self.analyze(path)
        self.assertEqual(result['outcome'], 'measured')
        self.assertFalse(result['ok'])
        root_result = mach.analyze_root(self.root)
        self.assertFalse(root_result['ok'])

    def test_criteria_required_finite_and_found_for_single_case(self):
        path, _ = self.case()
        self.assertTrue(mach.analyze_root(path)['ok'])
        self.assertTrue(mach.analyze_root(self.root, only_case='case')['ok'])
        invalid = dict(CRITERIA, min_limit_ratio=math.nan)
        (self.root / 'mach_criteria.json').write_text(json.dumps(invalid))
        with self.assertRaises(ValueError):
            mach.read_criteria(path)
        (self.root / 'mach_criteria.json').unlink()
        with self.assertRaises(FileNotFoundError):
            mach.read_criteria(path)

    def test_comparisons_keep_mach_groups_separate(self):
        final = dict(rho_min=1, rho_max=1, E_K=1, E_M_fluc=1, Ms=1, beta_eff=0.1)
        cases = {}
        for mach_number, N in ((1.5, 64), (2, 128), (1.5, 128)):
            name = 'Ms%g_N%d' % (mach_number, N)
            cases[name] = dict(info=dict(batch='turb', beta0=0.1, Ms=mach_number, nl=[N]*3),
                               ok=True, final=final)
        comparisons = mach.resolution_comparisons(cases)
        self.assertEqual(len(comparisons), 1)
        self.assertEqual(comparisons[0]['Ms'], 1.5)
        self.assertEqual(comparisons[0]['N'], [64, 128])


if __name__ == '__main__':
    unittest.main()
