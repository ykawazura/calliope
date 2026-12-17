#!/usr/bin/env python3
"""Pinned, mixed-grid aggregation tests; scientific Python on TSUBAME only."""
import copy
import hashlib
import json
import sys
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_ot2d_mass as A  # noqa: E402
import test_analyze_ot2d_mass_runs as F  # noqa: E402


class AggregateTests(unittest.TestCase):
    def setUp(self):
        self.f = F.MassRunTests('test_both_mixed_grids_pass_all_frames_and_native_active_rjd')
        self.addCleanup(self.f.doCleanups)
        self.f.setUp()
        self.addCleanup(self.f.tearDown)
        self.runs, self.args = self.f.runs, self.f.args

    def analyze(self):
        return A.analyze(self.runs, **self.args)

    def test_three_valid_roles_have_mixed_shapes_and_both_mass_reconstructions(self):
        summary, arrays = self.analyze()
        self.assertTrue(summary['all_runs_valid'], summary['cases'])
        self.assertEqual(summary['valid_roles'], list(A.ROLES))
        self.assertEqual(summary['scientific_verdict'], 'not_assessed')
        self.assertEqual(set(arrays), {role+'__'+k for role in A.ROLES
                                     for k in A.array_specs(summary['cases'][role]['run']['canonical'])})
        for role, N in (('baseline', 16), ('time_half', 16), ('grid_fine', 32)):
            metric = summary['cases'][role]['metrics']
            self.assertEqual(arrays[role+'__target_6_rho'].shape, (N, 2, N))
            self.assertEqual(metric['k_eff']['status'], 'not_assessed')
            self.assertEqual(len(metric['series']), 25)
            for frame in metric['series']:
                self.assertEqual(frame['diagnostics']['k_eff']['status'], 'not_assessed')
                m = frame['mass']
                self.assertLessEqual(abs(m['rhoW']-m['native']), m['tolerance'])
                self.assertLessEqual(abs(m['exp_lnD']-m['native']), m['tolerance'])
            self.assertEqual(arrays[role+'__mass_rhoW'].shape, (25,))
            self.assertEqual(metric['mass_history']['rows'], summary['cases'][role]['run']['canonical']['nstep']+1)
        self.assertEqual(summary['comparisons']['time']['status'], 'reported_only')
        self.assertEqual(summary['comparisons']['grid_regularization']['status'], 'reported_only')
        projection = summary['comparisons']['grid_regularization']['targets']['6']['projections']
        self.assertEqual(projection['coarse']['source_N'], 16)
        self.assertEqual(projection['fine']['source_N'], 32)
        for source in projection.values():
            self.assertIn('removed_tail_norms', source['fields']['lnrho'])
            self.assertIn('z_nonuniform_norms', source['fields']['velocity'])
            self.assertNotIn('coefficients', source['fields']['magnetic'])
        self.assertEqual(set(summary['comparisons']['initial_grid']['conserved_common_coefficient_max_abs']), set(A.R.G.NAMES))
        for t in summary['comparisons']['time']['targets'].values():
            self.assertEqual(t['field_difference_norms']['lnrho']['L2'], 0.)

    def test_unexecuted_half_keeps_valid_baseline_and_fine_but_no_pair_claim(self):
        self.f.remove_outputs()
        summary, arrays = self.analyze()
        self.assertFalse(summary['all_runs_valid'])
        self.assertEqual(summary['invalid_roles'], ['time_half'])
        self.assertEqual(summary['cases']['time_half']['run']['native_status']['state'], 'not_run')
        self.assertIsNone(summary['cases']['time_half']['metrics'])
        self.assertFalse(any(k.startswith('time_half__') for k in arrays))
        self.assertEqual(summary['comparisons']['time']['status'], 'not_available')
        self.assertEqual(summary['comparisons']['grid_regularization']['status'], 'not_available')
        A.write_results(summary, arrays, self.runs)

    def test_failed_fine_keeps_time_pair_and_never_exposes_fine_fields(self):
        name = A.M.case_names(16)[1]
        (self.runs/name/'exit_status').write_text('incomplete\n')
        summary, arrays = self.analyze()
        self.assertFalse(summary['all_runs_valid'])
        self.assertEqual(summary['invalid_roles'], ['grid_fine'])
        self.assertEqual(summary['comparisons']['time']['status'], 'reported_only')
        self.assertIsNone(summary['cases']['grid_fine']['metrics'])
        self.assertFalse(any(k.startswith('grid_fine__') for k in arrays))

    def test_bad_fine_input_reports_partial_and_batch_failure(self):
        p = self.runs/A.M.case_names(16)[1]/'calliope.in'
        p.write_bytes(p.read_bytes()+b'\n')
        summary, arrays = self.analyze()
        self.assertFalse(summary['batch_input']['pass_'])
        self.assertFalse(summary['all_runs_valid'])
        self.assertEqual(summary['valid_roles'], ['baseline', 'time_half'])
        self.assertIsNone(summary['cases']['grid_fine']['metrics'])
        A.write_results(summary, arrays, self.runs)

    def test_writer_roundtrip_binds_actual_bytes_and_does_not_mutate_summary(self):
        summary, arrays = self.analyze()
        before = copy.deepcopy(summary)
        js, npz = A.write_results(summary, arrays, self.runs)
        self.assertEqual(summary, before)
        saved = json.loads(js.read_text())
        meta = saved['artifacts']['fields']
        self.assertEqual(meta['md5'], hashlib.md5(npz.read_bytes()).hexdigest())
        self.assertEqual(meta['sha256'], hashlib.sha256(npz.read_bytes()).hexdigest())
        self.assertEqual(meta['size_bytes'], npz.stat().st_size)
        with np.load(npz, allow_pickle=False) as z:
            self.assertEqual(set(z.files), set(arrays))
            for key in z.files:
                np.testing.assert_array_equal(z[key], arrays[key])
                self.assertEqual(meta['arrays'][key]['shape'], list(z[key].shape))
                self.assertEqual(meta['arrays'][key]['dtype'], z[key].dtype.str)
        with self.assertRaises(ValueError):
            A.write_results(summary, arrays, self.runs)

    def test_writer_rejects_wrong_grid_invalid_fields_and_legacy_destination(self):
        summary, arrays = self.analyze()
        bad = dict(arrays)
        bad['grid_fine__target_6_rho'] = np.ones((16, 2, 16))
        with self.assertRaises(ValueError):
            A.write_results(summary, bad, self.runs)
        bad = copy.deepcopy(summary)
        bad['cases']['grid_fine']['run']['canonical']['N'] = 16
        with self.assertRaises(ValueError):
            A.write_results(bad, arrays, self.runs)
        with self.assertRaises(ValueError):
            A.write_results(summary, arrays, self.f.baseline_runs)
        bad = copy.deepcopy(summary)
        bad['scientific_verdict'] = 'pass'
        with self.assertRaises(ValueError):
            A.write_results(bad, arrays, self.runs)
        p = self.runs/A.ARRAYS
        p.symlink_to('missing.npz')
        with self.assertRaises(ValueError):
            A.write_results(summary, arrays, self.runs)
        self.assertFalse((self.runs/A.SUMMARY).exists())

    def test_original_baseline_is_never_modified(self):
        before = A.M.file_snapshot(self.f.baseline)
        summary, arrays = self.analyze()
        A.write_results(summary, arrays, self.runs)
        self.assertEqual(A.M.file_snapshot(self.f.baseline), before)
        self.assertEqual(summary['cases']['baseline']['run']['schema'], A.R.SCHEMA)
        self.assertEqual(summary['cases']['grid_fine']['run']['schema'], A.M.RUN_SCHEMA)

    def test_mass_history_rejects_a_nonpositive_mass_between_snapshots(self):
        summary, arrays = self.analyze()
        entry = summary['cases']['time_half']
        p = self.f.run/'conservation.dat'
        values = np.loadtxt(p)
        values[1, 2] = -1.
        np.savetxt(p, values, fmt='%.17e')
        with self.assertRaisesRegex(ValueError, 'mass history'):
            A._mass_history(self.f.run, entry['run']['canonical'], entry['metrics'], {})


if __name__ == '__main__':
    unittest.main()
