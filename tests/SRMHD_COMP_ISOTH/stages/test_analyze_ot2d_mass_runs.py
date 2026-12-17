#!/usr/bin/env python3
"""Real-IC, fake-native mass checker tests; TSUBAME isolated Python only.

No native solver, evolution, MPI launcher or job is run. The shared legacy
fixture supplies an independently checked baseline; new outputs use the
explicit mass canonical descriptor without patching the shared Q module.
"""
import copy
import json
import shutil
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_ot2d_mass_runs as A  # noqa: E402
from test_analyze_ot2d_2c_runs import RunFixture, write_out3d, write_table  # noqa: E402

M, R = A.M, A.R


def fake_mass_outputs(run):
    """Stationary synthetic records, with active RJD diagnostics permitted."""
    cj = json.loads((run/'case.json').read_text())
    canonical = M.expected_case(cj['N'], cj['eps'])
    n, dt = canonical['nstep'], canonical['dt']
    g, _ = M.model(canonical)
    lk, sk, bk, _ = R.G.read_restart(str(run/'ic'), g)
    state = np.asarray([lk]+list(sk)+list(bk))
    first = np.asarray(cj['initial']['initial_cons'])
    times = np.asarray(M.step_times(canonical))
    cons = np.tile(first, (n+1, 1))
    cons[:, 0], cons[:, 1] = times, dt
    cfl = np.zeros((n, 7))
    cfl[:, 0], cfl[:, 1], cfl[:, 2] = times[:-1], dt, canonical['dt_adv']
    cfl[:, 3:7] = first[[21, 22, 23, 24]]
    reg = np.zeros((n, 6))
    reg[:, 0], reg[:, 1], reg[:, 2] = times[:-1], dt, canonical['dt_reg']
    reg[:, 3:6] = [.2, .25, .01]
    budget = np.zeros((n, 22))
    budget[:, 0], budget[:, 1] = times[:-1], dt
    budget[:, 18:20] = first[7]
    # Signed regularization is recorded without imposing an energy sign.
    budget[:, 20] = .1
    for filename, values in (('conservation.dat', cons), ('cfl.dat', cfl),
                             ('reg.dat', reg), ('budget.dat', budget)):
        write_table(run/filename, values)
    R.G.write_restart(str(run/'restart'), g, lk, sk, bk, tt=times[-1], tsc=times[-1])
    write_out3d(run, canonical, [state]*26, gap_byte=b'\xff')
    (run/'calliope.out.std').write_text(
        ' Reading force_parameters failed\n # of steps advanced %d\n'%n+
        ' SRMHD_COMP_ISOTH reg_stage_stats: reg_on=T calls=%d active_calls=%d invalid_calls=0 max_nu_ratio= 2.0E-001\n'%(3*n, 3*n))
    (run/'exit_status').write_text('exit 0\n')
    shutil.copyfile(run/'calliope.in', run/'calliope_run.in')
    return state


class MassRunTests(RunFixture):
    def setUp(self):
        super().setUp()
        self.baseline_runs, self.baseline_manifest, self.baseline_sha = self.runs, self.manifest, self.sha
        self.baseline = self.baseline_runs/R.Q.case_name(16, M.EPS)
        self.original_baseline = {p.name: p.read_bytes() for p in (self.baseline/'ic').iterdir()}
        binary = patch.object(M, 'binary_digest', return_value=M.EXE_MD5)
        binary.start()
        self.addCleanup(binary.stop)
        self.runs = self.top/'mass_runs'
        report, paths, self.manifest, self.sha = M.generate(
            self.runs, self.top/'mass_reference', baseline_run=self.baseline,
            baseline_manifest=self.baseline_manifest, baseline_sha256=self.baseline_sha, base_N=16)
        self.assertTrue(report['pass_'])
        self.states = {p.name: fake_mass_outputs(p) for p in paths}
        self.run = self.runs/M.expected_case(16, M.EPS)['case']
        self.args = dict(reference_manifest=self.manifest, reference_sha256=self.sha)

    def check(self, run=None):
        return A.check_run(self.run if run is None else run, **self.args)

    def alter(self, filename, column, value, step=None):
        p = self.run/filename
        values = np.loadtxt(p)
        values[len(values)//2 if step is None else step, column] = value
        write_table(p, values)

    def test_both_mixed_grids_pass_all_frames_and_native_active_rjd(self):
        rows = []
        for name in M.case_names(16):
            got = self.check(self.runs/name)
            self.assertTrue(got['pass_'], got['notes'])
            self.assertEqual(got['schema'], M.RUN_SCHEMA)
            self.assertEqual(got['scientific_verdict'], 'not_assessed')
            self.assertEqual(len(got['frames']), 25)
            self.assertEqual(got['out3d']['raw_records'], 26)
            self.assertEqual(got['stats']['values']['active_calls'], 3*got['canonical']['nstep'])
            self.assertIsNone(got['native_status']['failure']['cause'])
            self.assertEqual(len(got['native_status']['failure']['input_read_warnings']), 1)
            rows.append(got)
        self.assertEqual({r['N'] for r in rows}, {16, 32})
        self.assertEqual(rows[0]['canonical']['dt'], rows[1]['canonical']['dt'])
        self.assertEqual(rows[0]['canonical']['nstep'], rows[1]['canonical']['nstep'])
        for name, blob in self.original_baseline.items():
            self.assertEqual((self.run/'ic'/name).read_bytes(), blob)
            self.assertEqual((self.baseline/'ic'/name).read_bytes(), blob)

    def test_legacy_default_and_explicit_protocol_replay_identically(self):
        options = dict(reference_manifest=self.baseline_manifest, reference_sha256=self.baseline_sha)
        implicit = R.check_run(self.baseline, **options)
        explicit = R.check_run(self.baseline, protocol=R.Q, **options)
        self.assertTrue(implicit['pass_'], implicit['notes'])
        self.assertEqual(implicit, explicit)
        self.assertEqual(implicit['schema'], R.SCHEMA)
        self.assertIs(R.Q, sys.modules['gen_ot2d_2c'])
        self.assertEqual(set(R.Q.case_names(16)), {p.name for p in self.baseline_runs.iterdir() if p.is_dir()})

    def test_protocol_reference_and_case_identity_cannot_be_mixed(self):
        self.assertFalse(R.check_run(self.run, **self.args)['pass_'])
        self.assertFalse(A.check_run(self.baseline, reference_manifest=self.baseline_manifest,
                                     reference_sha256=self.baseline_sha)['pass_'])
        self.assertFalse(A.check_run(self.run, reference_manifest=self.baseline_manifest,
                                     reference_sha256=self.baseline_sha)['pass_'])
        canonical = M.expected_case(32, M.EPS)
        matched = self.runs/canonical['case']
        cj = json.loads((matched/'case.json').read_text())
        cj['dt'] *= 2
        (matched/'case.json').write_text(json.dumps(cj))
        with self.assertRaisesRegex(ValueError, 'canonical metadata'):
            R.canonical_case(matched, protocol=M)

    def test_copied_and_independently_generated_gates_have_distinct_provenance(self):
        for name in M.case_names(16):
            run = self.runs/name
            cj, canonical = R.canonical_case(run, protocol=M)
            names = M.generation_gate_names(cj)
            required = 'copied_baseline_equal' if canonical['N'] == 16 else 'independent_generation_equal'
            self.assertIn(required, names)
            if canonical['N'] == 16:
                self.assertNotIn('independent_generation_equal', names)
            self.assertTrue(R.input_check(run, cj, canonical, protocol=M)['pass_'])
            bad = copy.deepcopy(cj)
            bad['gates'][required] = False
            self.assertFalse(R.input_check(run, bad, canonical, protocol=M)['pass_'])

    def test_all_step_clocks_dt_and_physics_stay_strict(self):
        canonical = M.expected_case(16, M.EPS)
        for filename, column, value in (('budget.dat', 0, .123), ('cfl.dat', 1, canonical['dt']*2),
                                       ('cfl.dat', 2, .123), ('reg.dat', 2, .123),
                                       ('reg.dat', 3, 1.1), ('reg.dat', 4, -1.), ('reg.dat', 5, -1.)):
            path = self.run/filename
            before = path.read_bytes()
            self.alter(filename, column, value)
            self.assertFalse(self.check()['pass_'], (filename, column))
            path.write_bytes(before)
        # A prescribed intermediate snapshot, beyond just initial/final checks.
        self.alter('conservation.dat', 2, 1., step=canonical['targets']['3'])
        self.assertFalse(self.check()['pass_'])

    def test_native_iteration_counters_are_bounded_not_python_equal(self):
        path = self.run/'conservation.dat'
        before = path.read_bytes()
        values = np.loadtxt(path)
        values[:, 23:25] = [100., 100.]
        write_table(path, values)
        self.assertTrue(self.check()['pass_'])
        for column, value in ((23, 101.), (24, .1)):
            path.write_bytes(before)
            self.alter('conservation.dat', column, value)
            self.assertFalse(self.check()['pass_'])

    def test_gapped_records_duplicate_and_restart_are_byte_bound(self):
        for relative in ('out3d/bx.dat', 'restart/lnD.dat'):
            path = self.run/relative
            before = path.read_bytes()
            path.write_bytes(before+b'x')
            self.assertFalse(self.check()['pass_'], relative)
            path.write_bytes(before)
        path = self.run/'out3d/by.dat'
        original = path.read_bytes()
        size = 16*16*2*(16//2+1)
        raw = bytearray(original)
        raw[2*25*size] ^= 1
        path.write_bytes(raw)
        self.assertFalse(self.check()['pass_'])

    def test_incomplete_missing_status_and_invalid_summary_never_pass(self):
        path = self.run/'calliope.out.std'
        before = path.read_text()
        path.write_text(before.replace('invalid_calls=0', 'invalid_calls=1'))
        self.assertFalse(self.check()['pass_'])
        path.write_text('ABORT: closure failed (step 42, stage 2)\n')
        (self.run/'exit_status').write_text('exit 1\n')
        record = self.check()
        self.assertFalse(record['pass_'])
        self.assertEqual(record['native_status']['failure']['cause'], 'closure_failure')
        self.assertEqual(record['frames'], [])
        path.unlink()
        (self.run/'exit_status').unlink()
        record = self.check()
        self.assertEqual(record['native_status']['state'], 'missing_status_with_outputs')

    def test_writer_is_exclusive_and_rejects_legacy_schema_names_and_aliases(self):
        result = self.check()
        with self.assertRaises(ValueError):
            A.output_path(self.baseline)
        self.assertFalse((self.baseline/A.POSTCHECK).exists())
        old = self.run/'postcheck_2c.json'
        old.write_text('original result preserved')
        with self.assertRaises(ValueError):
            A.write_postcheck(result, self.run, old)
        legacy = dict(result, schema=R.SCHEMA)
        with self.assertRaises(ValueError):
            A.write_postcheck(legacy, self.run)
        with self.assertRaises(ValueError):
            R.write_postcheck(result, self.run)
        path = self.run/A.POSTCHECK
        path.symlink_to(old)
        with self.assertRaises(ValueError):
            A.write_postcheck(result, self.run)
        path.unlink()
        path = A.write_postcheck(result, self.run)
        before = path.read_bytes()
        with self.assertRaises(ValueError):
            A.write_postcheck(result, self.run)
        self.assertEqual(path.read_bytes(), before)
        self.assertEqual(old.read_text(), 'original result preserved')

    def test_cli_exit_follows_validity_and_invalid_options_do_not_write(self):
        with self.assertRaises(ValueError):
            A.check_run(self.run, reference_manifest=self.manifest, reference_sha256='bad')
        result = self.check()
        result['pass_'] = False
        result['notes'] = ['synthetic invalid case']
        with patch.object(A, 'check_run', return_value=result):
            rc = A.main([str(self.run), '--manifest', str(self.manifest), '--sha256', self.sha])
        self.assertEqual(rc, 1)
        self.assertFalse(json.loads((self.run/A.POSTCHECK).read_text())['pass_'])
        (self.run/A.POSTCHECK).unlink()
        result['pass_'] = True
        result['notes'] = []
        with patch.object(A, 'check_run', return_value=result):
            rc = A.main([str(self.run), '--manifest', str(self.manifest), '--sha256', self.sha])
        self.assertEqual(rc, 0)


if __name__ == '__main__':
    unittest.main(verbosity=2)
