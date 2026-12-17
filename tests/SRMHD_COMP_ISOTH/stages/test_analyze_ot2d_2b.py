#!/usr/bin/env python3
"""Analytic field and orchestration checks for 2b; execute on TSUBAME only."""
import hashlib
import copy
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_ot2d_2b as A  # noqa: E402

GRIDS = (16, 32)


def error_field(n, *, high=False):
    x = 2*np.pi*np.arange(n)/n
    X, Z, Y = np.meshgrid(x, np.zeros(2), x, indexing='ij')
    zero = np.zeros_like(X)
    density = np.cos(X)+(0.3*np.cos(7*X) if high else 0.)
    return dict(lnrho=density, velocity=np.asarray([np.cos(Y), np.sin(X), zero]),
                magnetic=np.sqrt(0.6)*np.asarray([np.cos(Y), np.sin(2*X), zero]))


def analytic_states(*, high=False):
    states = {}
    for spec in A.matrix_specs(GRIDS):
        n, eps, refinement, code = (spec[k] for k in ('N', 'eps', 'refinement', 'code'))
        e = error_field(n, high=high and n == GRIDS[1])
        common = 0.2 if refinement == 'coarse' else 0.
        temporal = 1.1 if refinement == 'coarse' else 1.
        states[spec['case']] = {}
        for location, initial_factor in (('initial', 0.5), ('final', 1.)):
            amplitude = common+(eps*eps*temporal*initial_factor if code == 'sr' else 0.)
            states[spec['case']][location] = {k: v*amplitude for k, v in e.items()}
    return states


class AnalyticComparisons(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.states = analytic_states()
        cls.report, cls.arrays = A.compare_fields(cls.states, GRIDS)

    def test_exact_epsilon_squared_family_and_initial_not_subtracted(self):
        report = self.report
        self.assertEqual(report['classification'], 'reported_only')
        self.assertEqual(report['scientific_verdict'], 'not_assessed')
        for location in A.LOCATIONS:
            for rec in report['epsilon_scaling'][location].values():
                for field in A.C.FIELDS:
                    for norm in ('L2', 'Linf'):
                        metric = rec['fields'][field]['by_norm'][norm]
                        self.assertAlmostEqual(metric['R'], 4., delta=1e-11)
                        self.assertAlmostEqual(metric['p'], 2., delta=1e-11)
                        self.assertLess(metric['scaled_residual'], 1e-11)
        label = A._label(16, 0.05, 'half')
        initial = report['sr_minus_parent']['initial'][label]['norms']['lnrho']['L2']
        final = report['sr_minus_parent']['final'][label]['norms']['lnrho']['L2']
        self.assertAlmostEqual(initial, .5*.05**2/np.sqrt(2), delta=1e-16)
        self.assertAlmostEqual(final, .05**2/np.sqrt(2), delta=1e-16)
        self.assertAlmostEqual(final, 2*initial, delta=1e-16)

    def test_q_and_delta_time_sensitivities_remain_distinct(self):
        temporal = self.report['temporal_sensitivity']['final']
        label = 'N16_e0p05'
        self.assertAlmostEqual(temporal['q']['parent_'+label]['lnrho']['L2'], .2/np.sqrt(2), delta=1e-15)
        self.assertAlmostEqual(temporal['delta'][label]['lnrho']['L2'], .1*.05**2/np.sqrt(2), delta=1e-15)
        metric = temporal['epsilon_metrics']['N16']['lnrho']['by_norm']['L2']
        self.assertAlmostEqual(metric['R_half_minus_coarse'], 0., delta=1e-11)

    def test_spatial_common_modes_and_removed_tail_are_separate(self):
        report, arrays = A.compare_fields(analytic_states(high=True), GRIDS)
        label = 'e0p05_half'
        item = report['spatial_delta_sensitivity']['final'][label]
        self.assertLess(item['epsilon_squared_difference_norms']['lnrho']['L2'], 1e-13)
        fine = item['projections'][1]
        self.assertEqual(fine['coarse_N'], 16)
        self.assertEqual(fine['target_N'], 32)
        self.assertEqual(list(fine['modes_x']), list(range(-5, 6)))
        field = fine['fields']['lnrho']
        self.assertAlmostEqual(field['removed_tail_norms']['L2'], .3*.05**2/np.sqrt(2), delta=1e-16)
        self.assertGreater(field['removed_tail_parseval_L2'], 0)
        self.assertIn(field['coefficient_array'], arrays)
        self.assertEqual(arrays[field['coefficient_array']].dtype.kind, 'c')

    def test_direction_change_has_ratio_four_but_nonzero_residual(self):
        states = analytic_states()
        name = A._key('sr', 16, .1, 'half')
        states[name]['final']['velocity'] *= -1
        report, _ = A.compare_fields(states, GRIDS)
        values = report['epsilon_scaling']['final']['N16_half']['fields']['velocity']
        self.assertAlmostEqual(values['R'], 4., delta=1e-11)
        self.assertAlmostEqual(values['scaled_residual'], 2., delta=1e-11)
        self.assertEqual(report['scientific_verdict'], 'not_assessed')

    def test_zero_signal_and_incomplete_or_bad_fields(self):
        states = analytic_states()
        for case in states.values():
            for q in case.values():
                for array in q.values():
                    array.fill(0)
        result, _ = A.compare_fields(states, GRIDS)
        values = result['epsilon_scaling']['final']['N16_half']['fields']['lnrho']
        self.assertIsNone(values['R'])
        self.assertIsNone(values['p'])
        self.assertIsNone(values['scaled_residual'])
        self.assertEqual(result['signal_resolution'], 'not_established')
        states.pop(next(iter(states)))
        with self.assertRaises(ValueError):
            A.compare_fields(states, GRIDS)
        states = analytic_states()
        states[next(iter(states))]['final']['velocity'][0, 0, 0, 0] = np.nan
        with self.assertRaises(ValueError):
            A.compare_fields(states, GRIDS)


class OrchestrationAndOutput(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='ot2d_2b_aggregate_')
        self.root = Path(self.tmp.name)
        self.states = analytic_states()
        self.specs = A.matrix_specs(GRIDS)
        for spec in self.specs:
            (self.root/spec['case']).mkdir()
        paths = [str(self.root/s['case']) for s in self.specs]
        (self.root/'cases_2b.txt').write_text('\n'.join(paths)+'\n')
        (self.root/'gates_2b.json').write_text(json.dumps(dict(
            pass_=True, grids=list(GRIDS), test_only=True,
            protocol=A.Q.protocol_definition(GRIDS), protocol_sha256=A.Q.protocol_hash(GRIDS))))

    def tearDown(self):
        self.tmp.cleanup()

    def run_record(self, path):
        return dict(case=path.name, pass_=True, notes=[],
                    ic=dict(hashes={'binding': 'initial_'+path.name}),
                    restart=dict(hashes={'binding': 'final_'+path.name}))

    def recover(self, path, *, location, expected_hashes):
        label = 'initial' if location == 'ic' else 'final'
        self.assertEqual(expected_hashes, {'binding': label+'_'+path.name})
        return self.states[path.name][label], dict(classification='reported_only')

    def analyze(self, check=None, recover=None):
        with patch.object(A.R, 'check_run', side_effect=check or self.run_record), \
                patch.object(A.R, 'recover_fields', side_effect=recover or self.recover):
            return A.analyze(self.root, GRIDS)

    def test_gate_binds_recovered_states_and_writes_numeric_artifacts(self):
        result, arrays = self.analyze()
        self.assertTrue(result['comparison_conditions_met'], result['notes'])
        self.assertEqual(result['scientific_verdict'], 'not_assessed')
        payload = A.write_report(result, arrays, self.root)
        path = self.root/'comparison_fields_2b.npz'
        self.assertEqual(payload['artifacts']['fields']['md5'], hashlib.md5(path.read_bytes()).hexdigest())
        with np.load(path, allow_pickle=False) as data:
            self.assertEqual(set(data.files), set(arrays))
            key = result['comparisons']['sr_minus_parent']['final'][A._label(16, .05, 'half')]['arrays']['lnrho']
            np.testing.assert_array_equal(data[key], arrays[key])
            self.assertEqual(data[key].shape, (16, 2, 16))
            self.assertTrue(any(data[k].dtype.kind == 'c' for k in data.files))
        stored = json.loads((self.root/'summary_2b.json').read_text())
        self.assertEqual(stored['classification'], 'reported_only')
        self.assertEqual(stored['scientific_verdict'], 'not_assessed')

    def test_failed_native_gate_prevents_every_ratio_and_recovery(self):
        def failed(path):
            r = self.run_record(path)
            if path.name == self.specs[0]['case']:
                r.update(pass_=False, notes=['RJD became active'])
            return r
        with patch.object(A.R, 'check_run', side_effect=failed), \
                patch.object(A.R, 'recover_fields') as recovery:
            result, arrays = A.analyze(self.root, GRIDS)
        recovery.assert_not_called()
        self.assertFalse(result['comparison_conditions_met'])
        self.assertIsNone(result['comparisons'])
        self.assertFalse(arrays)
        A.write_report(result, arrays, self.root)
        self.assertFalse((self.root/'comparison_fields_2b.npz').exists())
        self.assertEqual(json.loads((self.root/'summary_2b.json').read_text())['scientific_verdict'], 'not_assessed')

    def test_matrix_protocol_and_path_order_are_not_trusted(self):
        gates = self.root/'gates_2b.json'
        old = gates.read_text()
        data = json.loads(old)
        data['protocol_sha256'] = '0'*64
        gates.write_text(json.dumps(data))
        result, arrays = self.analyze()
        self.assertFalse(result['comparison_conditions_met'])
        self.assertFalse(arrays)
        gates.write_text(old)
        path = self.root/'cases_2b.txt'
        path.write_text('\n'.join(reversed(path.read_text().splitlines()))+'\n')
        self.assertFalse(self.analyze()[0]['comparison_conditions_met'])

    def test_hash_change_during_recovery_does_not_produce_metrics(self):
        def altered(*args, **kwargs):
            raise ValueError('state hash changed')
        result, arrays = self.analyze(recover=altered)
        self.assertFalse(result['comparison_conditions_met'])
        self.assertIsNone(result['comparisons'])
        self.assertFalse(arrays)

    def test_existing_output_symlink_or_alias_is_never_overwritten(self):
        result, arrays = self.analyze()
        old = self.root/'preserve.json'
        old.write_text('original\n')
        for target in (old, self.root/'alias.json'):
            if target != old:
                target.symlink_to(old)
            with self.assertRaises(FileExistsError):
                A.write_report(result, arrays, self.root, summary=target)
        self.assertEqual(old.read_text(), 'original\n')
        self.assertFalse((self.root/'comparison_fields_2b.npz').exists())
        same = self.root/'same'
        with self.assertRaises(ValueError):
            A.write_report(result, arrays, self.root, summary=same, fields=same)
        malformed = dict(result, classification='pass')
        with self.assertRaises(ValueError):
            A.write_report(malformed, arrays, self.root)
        self.assertFalse((self.root/'summary_2b.json').exists())

    def test_custom_artifact_path_is_relative_to_summary(self):
        result, arrays = self.analyze()
        summary = self.root/'reports'/'result.json'
        fields = self.root/'data'/'fields.npz'
        payload = A.write_report(result, arrays, self.root, summary=summary, fields=fields)
        self.assertEqual((summary.parent/payload['artifacts']['fields']['filename']).resolve(), fields.resolve())
        self.assertEqual(json.loads(summary.read_text())['artifacts']['fields']['filename'], '../data/fields.npz')

    def reference_options(self, *, resumed=False):
        self.reference_path = self.root/'reference.json'
        self.reference_path.write_text(json.dumps(dict(schema='ot2d-2b-canonical-reference-v1')))
        self.reference_sha = hashlib.sha256(self.reference_path.read_bytes()).hexdigest()
        options = dict(reference_manifest=self.reference_path, reference_sha256=self.reference_sha)
        if resumed:
            self.resume_path = self.root/'resume.json'
            names = [s['case'] for s in self.specs]
            self.resume_data = dict(cases=names, completed=names[:1], remaining=names[1:],
                                    source_job=9709723, reference_manifest_sha256=self.reference_sha)
            self.resume_path.write_text(json.dumps(self.resume_data))
            options.update(resume_manifest=self.resume_path,
                           resume_sha256=hashlib.sha256(self.resume_path.read_bytes()).hexdigest(),
                           native_job='9710000')
        return options

    def reference_reader(self, path, sha256):
        raw = Path(path).read_bytes()
        if hashlib.sha256(raw).hexdigest() != sha256:
            raise ValueError('reference SHA256 differs')
        self.assertEqual(Path(path), self.reference_path)
        return json.loads(raw)

    def resume_reader(self, path, sha256):
        raw = Path(path).read_bytes()
        if hashlib.sha256(raw).hexdigest() != sha256:
            raise ValueError('resume SHA256 differs')
        self.assertEqual(Path(path), self.resume_path)
        return json.loads(raw)

    def fixed_run_record(self, path, *, reference_manifest, reference_sha256):
        self.assertEqual(reference_manifest, self.reference_path)
        self.assertEqual(reference_sha256, self.reference_sha)
        result = self.run_record(path)
        result.update(schema=A.R.REFERENCE_SCHEMA, mode=A.REFERENCE_MODE,
                      input=dict(reference=dict(manifest_sha256=reference_sha256)))
        return result

    def fixed_recover(self, path, *, location, expected_hashes, reference_manifest, reference_sha256):
        self.assertEqual(reference_manifest, self.reference_path)
        self.assertEqual(reference_sha256, self.reference_sha)
        fields, detail = self.recover(path, location=location, expected_hashes=expected_hashes)
        detail.update(mode=A.REFERENCE_MODE, reference=dict(manifest_sha256=reference_sha256))
        return fields, detail

    def fixed_analyze(self, options, *, check=None, recover=None):
        # The reference/resume modules test their actual manifests separately.
        # Here actual pin reads and the public downstream argument contract
        # isolate aggregation; there is no native solver or freshness check.
        with patch.object(A, '_read_reference_manifest', side_effect=self.reference_reader), \
                patch.object(A, '_read_resume_manifest', side_effect=self.resume_reader), \
                patch.object(A, '_verify_completed_snapshot', return_value=True), \
                patch.object(A.R, 'check_run', side_effect=check or self.fixed_run_record), \
                patch.object(A.R, 'recover_fields', side_effect=recover or self.fixed_recover):
            return A.analyze(self.root, GRIDS, **options)

    def fixed_write(self, result, arrays, options, **paths):
        with patch.object(A, '_read_reference_manifest', side_effect=self.reference_reader), \
                patch.object(A, '_read_resume_manifest', side_effect=self.resume_reader), \
                patch.object(A, '_verify_completed_snapshot', return_value=True):
            return A.write_report(result, arrays, self.root, **options, **paths)

    def test_reference_mode_propagates_pins_and_preserves_comparison_math(self):
        options = self.reference_options()
        result, arrays = self.fixed_analyze(options)
        self.assertTrue(result['comparison_conditions_met'], result['notes'])
        self.assertEqual(result['schema'], A.REFERENCE_SCHEMA)
        self.assertEqual(result['mode'], A.REFERENCE_MODE)
        self.assertEqual(result['reference']['manifest_sha256'], self.reference_sha)
        legacy, old_arrays = self.analyze()
        self.assertEqual(A.V.jf(result['comparisons']), A.V.jf(legacy['comparisons']))
        self.assertEqual(set(arrays), set(old_arrays))
        for key in arrays:
            np.testing.assert_array_equal(arrays[key], old_arrays[key])
        self.fixed_write(result, arrays, options)
        self.assertTrue((self.root/A.REFERENCE_SUMMARY).is_file())
        self.assertTrue((self.root/A.REFERENCE_FIELDS).is_file())
        self.assertFalse((self.root/A.LEGACY_SUMMARY).exists())
        self.assertFalse((self.root/A.LEGACY_FIELDS).exists())
        stored = json.loads((self.root/A.REFERENCE_SUMMARY).read_text())
        self.assertEqual(stored['scientific_verdict'], 'not_assessed')

    def test_reference_and_resume_options_fail_before_native_checks(self):
        options = self.reference_options()
        invalid = [dict(reference_manifest=self.reference_path),
                   dict(reference_sha256=self.reference_sha),
                   dict(options, reference_sha256='bad'),
                   dict(options, resume_manifest=self.root/'resume.json'),
                   dict(options, resume_manifest=self.root/'resume.json', resume_sha256='b'*64),
                   dict(resume_manifest=self.root/'resume.json', resume_sha256='b'*64, native_job=9710000)]
        with patch.object(A.R, 'check_run') as check, patch.object(A.R, 'recover_fields') as recover:
            for kwargs in invalid:
                with self.subTest(options=kwargs), self.assertRaises(ValueError):
                    A.analyze(self.root, GRIDS, **kwargs)
            with patch.object(A, '_read_reference_manifest', side_effect=self.reference_reader):
                with self.assertRaises(ValueError):
                    A.analyze(self.root, GRIDS, **dict(options, reference_sha256='0'*64))
        check.assert_not_called()
        recover.assert_not_called()

    def test_reference_result_and_recovered_detail_must_match_the_pin(self):
        options = self.reference_options()
        def bad_check(path, **kwargs):
            result = self.fixed_run_record(path, **kwargs)
            result['input']['reference']['manifest_sha256'] = '0'*64
            return result
        result, arrays = self.fixed_analyze(options, check=bad_check)
        self.assertFalse(result['comparison_conditions_met'])
        self.assertFalse(arrays)
        def bad_recovery(path, **kwargs):
            fields, detail = self.fixed_recover(path, **kwargs)
            detail['mode'] = 'legacy'
            return fields, detail
        result, arrays = self.fixed_analyze(options, recover=bad_recovery)
        self.assertFalse(result['comparison_conditions_met'])
        self.assertFalse(arrays)

    def test_reference_writer_rejects_old_names_aliases_existing_and_mixed_modes(self):
        options = self.reference_options()
        result, arrays = self.fixed_analyze(options)
        legacy, _ = self.analyze()
        with self.assertRaises(ValueError):
            self.fixed_write(legacy, arrays, options)
        with self.assertRaises(ValueError):
            A.write_report(result, arrays, self.root)
        changed = copy.deepcopy(result)
        changed['reference']['manifest_sha256'] = '0'*64
        with self.assertRaises(ValueError):
            self.fixed_write(changed, arrays, options)
        for kwargs in (dict(summary=self.root/A.LEGACY_SUMMARY),
                       dict(fields=self.root/A.LEGACY_FIELDS),
                       dict(summary=self.root/'elsewhere'/A.LEGACY_FIELDS),
                       dict(fields=self.root/'elsewhere'/A.LEGACY_SUMMARY)):
            with self.subTest(paths=kwargs), self.assertRaises(ValueError):
                self.fixed_write(result, arrays, options, **kwargs)
        old_summary, old_fields = self.root/A.LEGACY_SUMMARY, self.root/A.LEGACY_FIELDS
        old_summary.write_bytes(b'original legacy false\n')
        old_fields.write_bytes(b'original legacy array\n')
        for old in (old_summary, old_fields):
            symlink = self.root/('sym_'+old.suffix[1:])
            symlink.symlink_to(old)
            hardlink = self.root/('hard_'+old.suffix[1:])
            os.link(old, hardlink)
            for alias in (symlink, hardlink):
                with self.assertRaises(ValueError):
                    self.fixed_write(result, arrays, options, summary=alias)
        self.assertEqual(old_summary.read_bytes(), b'original legacy false\n')
        self.assertEqual(old_fields.read_bytes(), b'original legacy array\n')
        target = self.root/'already.json'
        target.write_bytes(b'keep')
        with self.assertRaises(FileExistsError):
            self.fixed_write(result, arrays, options, summary=target)
        self.assertEqual(target.read_bytes(), b'keep')
        self.assertFalse((self.root/A.REFERENCE_FIELDS).exists())

    def test_resume_provenance_uses_prefix_history_without_remaining_freshness(self):
        options = self.reference_options(resumed=True)
        with patch.object(A, '_read_reference_manifest', side_effect=self.reference_reader), \
                patch.object(A, '_read_resume_manifest', side_effect=self.resume_reader), \
                patch.object(A, '_verify_completed_snapshot', return_value=True) as verified, \
                patch.object(A.R, 'check_run', side_effect=self.fixed_run_record), \
                patch.object(A.R, 'recover_fields', side_effect=self.fixed_recover):
            result, arrays = A.analyze(self.root, GRIDS, **options)
        verified.assert_called_once_with(self.root, self.resume_data)
        self.assertTrue(result['comparison_conditions_met'], result['notes'])
        self.assertEqual(result['resume']['manifest_sha256'], options['resume_sha256'])
        for i, run in enumerate(result['cases']):
            self.assertEqual(run['source_job'], 9709723 if i == 0 else 9710000)
            self.assertEqual(run['source_verification'], 'posthoc_fixed_reference_recheck' if i == 0
                             else 'prospective_fixed_reference_execution')
        self.fixed_write(result, arrays, options)
        self.assertEqual(json.loads((self.root/A.REFERENCE_SUMMARY).read_text())['resume'], result['resume'])

    def test_resume_hash_partition_job_and_prefix_snapshot_are_bound(self):
        options = self.reference_options(resumed=True)
        bad = [dict(options, native_job=9709723), dict(options, native_job=True),
               dict(options, native_job='0'), dict(options, resume_sha256='0'*64)]
        for kwargs in bad:
            with self.subTest(options=kwargs), self.assertRaises(ValueError):
                self.fixed_analyze(kwargs)
        for change in (dict(reference_manifest_sha256='0'*64),
                       dict(completed=self.resume_data['completed'][::-1]+self.resume_data['completed']),
                       dict(remaining=self.resume_data['remaining'][::-1]),
                       dict(cases=self.resume_data['cases'][::-1])):
            data = dict(self.resume_data, **change)
            self.resume_path.write_text(json.dumps(data))
            kwargs = dict(options, resume_sha256=hashlib.sha256(self.resume_path.read_bytes()).hexdigest())
            with self.subTest(change=change), self.assertRaises(ValueError):
                self.fixed_analyze(kwargs)
        self.resume_path.write_text(json.dumps(self.resume_data))
        with patch.object(A, '_read_reference_manifest', side_effect=self.reference_reader), \
                patch.object(A, '_read_resume_manifest', side_effect=self.resume_reader), \
                patch.object(A, '_verify_completed_snapshot', side_effect=ValueError('prefix raw hash differs')), \
                patch.object(A.R, 'check_run') as check:
            with self.assertRaises(ValueError):
                A.analyze(self.root, GRIDS, **options)
        check.assert_not_called()

    def test_reference_failed_run_and_wrong_resume_writer_never_create_arrays(self):
        options = self.reference_options(resumed=True)
        def failed(path, **kwargs):
            result = self.fixed_run_record(path, **kwargs)
            if path.name == self.specs[0]['case']:
                result.update(pass_=False, notes=['RJD active'])
            return result
        result, arrays = self.fixed_analyze(options, check=failed)
        self.assertFalse(result['comparison_conditions_met'])
        self.assertFalse(arrays)
        with self.assertRaises(ValueError):
            self.fixed_write(result, arrays, dict(options, native_job=9710001))
        forbidden = self.root/self.specs[0]['case']/'new_summary.json'
        with self.assertRaises(ValueError):
            self.fixed_write(result, arrays, options, summary=forbidden)
        self.assertFalse(forbidden.exists())
        self.fixed_write(result, arrays, options)
        self.assertFalse((self.root/A.REFERENCE_FIELDS).exists())


if __name__ == '__main__':
    unittest.main(verbosity=2)
