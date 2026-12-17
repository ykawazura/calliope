#!/usr/bin/env python3
"""Real-IC/fake-native pilot aggregation tests; TSUBAME isolated Python only."""
import hashlib
import json
import sys
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_ot2d_2c as A  # noqa: E402
from test_analyze_ot2d_2c_runs import RunFixture  # noqa: E402


class AggregateTests(RunFixture):
    def analyze(self):
        return A.analyze(self.runs, **self.args)

    def test_all_four_complete_cases_have_25_spectra_and_preselected_fields(self):
        summary, arrays = self.analyze()
        self.assertTrue(summary['all_runs_valid'], summary['cases'])
        self.assertEqual(summary['scientific_verdict'], 'not_assessed')
        self.assertEqual(summary['case_order'], A.Q.case_names(16))
        self.assertEqual(summary['diagnostic_case_count'], 4)
        for name in summary['case_order']:
            metrics = summary['cases'][name]['metrics']
            self.assertEqual(len(metrics['series']), 25)
            self.assertEqual(metrics['k_eff']['status'], 'not_available')
            self.assertEqual(set(metrics['targets']), {'3', '6'})
            steps = arrays[name+'__steps']
            self.assertEqual(metrics['targets']['3']['record'], 12)
            self.assertEqual(metrics['targets']['6']['record'], 24)
            self.assertEqual(metrics['targets']['3']['step'], steps[12])
            self.assertEqual(metrics['targets']['6']['step'], steps[24])
            self.assertEqual(arrays[name+'__times'].shape, (25, 2))
            for label in ('3', '6'):
                self.assertEqual(arrays[name+'__target_'+label+'_rho'].shape, (16, 2, 16))
                self.assertEqual(arrays[name+'__target_'+label+'_velocity'].shape, (3, 16, 2, 16))
            for key in ('E_Khat_shell', 'E_Bhat_shell'):
                shells = arrays[name+'__'+key]
                self.assertEqual(len(shells), 25)
                energy = arrays[name+'__'+key.replace('_shell', '')]
                np.testing.assert_allclose(shells.sum(axis=1), energy, rtol=1e-12, atol=0)
        self.assertTrue(all(a.dtype.kind in 'fi' and np.isfinite(a).all() for a in arrays.values()))

    def test_failed_case_never_supplies_diagnostics_but_valid_cases_remain(self):
        (self.run/'exit_status').write_text('incomplete\n')
        (self.run/'calliope.out.std').write_text(
            '[proc      1] invalid state at t =   1.0000000000000000E-01, step         11, stage  3: '
            'lnD(ix, iy, iz) = (       1,       2,       1) = 8.0E+02\n'
            '[proc      0] ABORT: non-finite value or |ln D| > s_abort\n')
        summary, arrays = self.analyze()
        self.assertFalse(summary['all_runs_valid'])
        self.assertEqual(summary['diagnostic_case_count'], 3)
        self.assertIsNone(summary['cases'][self.run.name]['metrics'])
        self.assertNotIn(self.run.name, summary['valid_cases'])
        self.assertFalse(any(key.startswith(self.run.name+'__') for key in arrays))
        self.assertTrue(summary['cases'][self.run.name]['run']['native_status']['failure_lines'])
        self.assertEqual(summary['cases'][self.run.name]['run']['native_status']['failure']['cause'], 'invalid_state')

    def test_unexecuted_case_is_distinct_and_has_no_arrays(self):
        self.remove_outputs()
        summary, arrays = self.analyze()
        record = summary['cases'][self.run.name]
        self.assertEqual(record['run']['native_status']['state'], 'not_run')
        self.assertIsNone(record['metrics'])
        self.assertFalse(summary['all_runs_valid'])
        self.assertFalse(any(key.startswith(self.run.name+'__') for key in arrays))

    def test_one_bad_IC_invalidates_its_case_and_batch_without_hiding_other_cases(self):
        p = self.run/'ic/lnD.dat'
        raw = bytearray(p.read_bytes()); raw[0] ^= 1; p.write_bytes(raw)
        summary, arrays = self.analyze()
        self.assertFalse(summary['batch_input']['pass_'])
        self.assertFalse(summary['all_runs_valid'])
        self.assertEqual(summary['diagnostic_case_count'], 3)
        self.assertIsNone(summary['cases'][self.run.name]['metrics'])
        self.assertFalse(any(key.startswith(self.run.name+'__') for key in arrays))

    def test_after_check_raw_and_native_table_changes_are_detected(self):
        checked = self.check()
        self.assertTrue(checked['pass_'], checked['notes'])
        p = self.run/'budget.dat'; original = p.read_bytes()
        p.write_bytes(original+b'\n')
        with self.assertRaises(ValueError):
            A.case_diagnostics(self.run, checked, **self.args)
        p.write_bytes(original)
        p = self.run/'out3d/bx.dat'; original = p.read_bytes()
        raw = bytearray(original); raw[0] ^= 1; p.write_bytes(raw)
        with self.assertRaises(ValueError):
            A.case_diagnostics(self.run, checked, **self.args)

    def test_writer_exclusive_and_no_legacy_or_alias_overwrite(self):
        summary, arrays = self.analyze()
        for bad in (dict(summary, classification='passed'), dict(summary, scientific_verdict='passed')):
            with self.assertRaises(ValueError): A.write_results(bad, arrays, self.runs)
        self.assertFalse((self.runs/A.SUMMARY).exists())
        old = self.runs/'summary_2b_reference.json'
        old.write_text('original false and provenance preserved')
        with self.assertRaises(ValueError):
            A.write_results(summary, arrays, self.runs, summary_out=old)
        self.assertFalse((self.runs/A.ARRAYS).exists())
        alias = self.runs/A.SUMMARY
        alias.symlink_to(old)
        with self.assertRaises(ValueError):
            A.write_results(summary, arrays, self.runs)
        alias.unlink()
        original_summary = json.dumps(summary, sort_keys=True, allow_nan=False)
        self.assertIsNone(summary['artifacts'])
        js, npz = A.write_results(summary, arrays, self.runs)
        saved = json.loads(js.read_text())
        self.assertEqual(saved['scientific_verdict'], 'not_assessed')
        fields = saved['artifacts']['fields']
        blob = npz.read_bytes()
        self.assertEqual(fields['filename'], npz.name)
        self.assertEqual(fields['md5'], hashlib.md5(blob).hexdigest())
        self.assertEqual(fields['sha256'], hashlib.sha256(blob).hexdigest())
        self.assertEqual(fields['size_bytes'], len(blob))
        self.assertEqual(json.dumps(summary, sort_keys=True, allow_nan=False), original_summary)
        self.assertEqual(dict(saved, artifacts=None), summary)
        with np.load(npz, allow_pickle=False) as archive:
            self.assertEqual(set(archive.files), set(arrays))
            self.assertEqual(set(fields['arrays']), set(archive.files))
            for key in arrays:
                np.testing.assert_array_equal(archive[key], arrays[key])
                self.assertEqual(fields['arrays'][key]['shape'], list(archive[key].shape))
                self.assertEqual(fields['arrays'][key]['dtype'], archive[key].dtype.str)
        before = (js.read_bytes(), npz.read_bytes())
        with self.assertRaises(ValueError): A.write_results(summary, arrays, self.runs)
        self.assertEqual(before, (js.read_bytes(), npz.read_bytes()))
        self.assertEqual(old.read_text(), 'original false and provenance preserved')

    def test_writer_rejects_arrays_of_invalid_cases_and_object_arrays(self):
        summary, arrays = self.analyze()
        summary['valid_cases'].remove(self.run.name)
        with self.assertRaises(ValueError): A.write_results(summary, arrays, self.runs)
        self.assertFalse((self.runs/A.SUMMARY).exists())
        self.assertFalse((self.runs/A.ARRAYS).exists())
        summary['valid_cases'].append(self.run.name)
        arrays[self.run.name+'__bad'] = np.asarray([{}], dtype=object)
        with self.assertRaises(ValueError): A.write_results(summary, arrays, self.runs)


if __name__ == '__main__':
    unittest.main()
