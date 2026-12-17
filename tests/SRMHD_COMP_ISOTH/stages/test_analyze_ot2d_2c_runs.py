#!/usr/bin/env python3
"""Synthetic native I/O and real canonical IC tests; TSUBAME Python only.

No solver, launcher, submission or evolution is used. The only executable
substitution is the binary digest. Fourier fixture encoding is independent
of the production reshape: explicit y,z,x loops pack little-endian doubles.
"""
import json
import math
import shutil
import struct
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_ot2d_2c_runs as A  # noqa: E402

Q = A.Q


def encode(field):
    nx, nz, ny = field.shape
    return b''.join(struct.pack('<dd', float(field[x, z, y].real), float(field[x, z, y].imag))
                    for y in range(ny) for z in range(nz) for x in range(nx))


def write_out3d(run, canonical, states, *, gap_byte=b'\0'):
    path = run/'out3d'
    path.mkdir(exist_ok=True)
    times = np.asarray(Q.scheduled_times(canonical))
    np.savetxt(path/'time.dat', np.column_stack((times, times)), fmt='%30.21E')
    for component, name in enumerate(A.G.NAMES):
        with (path/(name+'.dat')).open('wb') as f:
            for index, state in enumerate(states):
                blob = encode(state[component])
                f.write(blob)
                if index != len(states)-1:
                    f.write(gap_byte*len(blob))


def write_table(path, values):
    np.savetxt(path, values, fmt='%.17e', header='synthetic native-format table')


def fake_outputs(run):
    cj = json.loads((run/'case.json').read_text())
    n, dt = cj['nstep'], cj['dt']
    canonical = Q.expected_case(cj['N'], cj['eps'])
    g, _ = Q.model(canonical)
    lk, sk, bk, _ = A.G.read_restart(str(run/'ic'), g)
    state = np.asarray([lk]+list(sk)+list(bk))
    first = np.asarray(cj['initial']['initial_cons'])
    timeline = np.asarray(Q.step_times(canonical))
    cons = np.tile(first, (n+1, 1))
    cons[:, 0], cons[:, 1] = timeline, dt
    cfl = np.zeros((n, 7))
    cfl[:, 0], cfl[:, 1], cfl[:, 2] = timeline[:-1], dt, canonical['dt_adv']
    cfl[:, 3:7] = first[[21, 22, 23, 24]]
    reg = np.zeros((n, 6))
    reg[:, 0], reg[:, 1], reg[:, 2] = timeline[:-1], dt, canonical['dt_reg']
    # Nonzero stage-1 and all-stage RJD activity is permitted by this protocol.
    reg[:, 3:6] = [.2, .25, .01]
    budget = np.zeros((n, 22))
    budget[:, 0], budget[:, 1] = timeline[:-1], dt
    budget[:, 18:20] = first[7]
    for name, a in (('conservation.dat', cons), ('cfl.dat', cfl), ('reg.dat', reg), ('budget.dat', budget)):
        write_table(run/name, a)
    A.G.write_restart(str(run/'restart'), g, lk, sk, bk, tt=timeline[-1], tsc=timeline[-1])
    write_out3d(run, canonical, [state]*26)
    (run/'calliope.out.std').write_text(
        ' # of steps advanced %d\n'%n+
        ' SRMHD_COMP_ISOTH reg_stage_stats: reg_on=T calls=%d active_calls=%d invalid_calls=0 max_nu_ratio= 2.0E-001\n'%(3*n, 3*n))
    (run/'exit_status').write_text('exit 0\n')
    shutil.copyfile(run/'calliope.in', run/'calliope_run.in')
    return state


class FailureParserTests(unittest.TestCase):
    def test_verified_completion_keeps_namelist_notice_out_of_failure(self):
        line = ' Reading force_parameters failed'
        result = A.parse_failure(line, 'exit 0', complete=True)
        self.assertIsNone(result['cause'])
        self.assertEqual(result['raw_lines'], [])
        self.assertEqual(result['observations'], [])
        self.assertEqual(result['input_read_warnings'], [line])
        self.assertIsNone(result['reported_native_time'])

    def test_namelist_message_is_not_ignored_without_verified_completion(self):
        line = ' Reading force_parameters failed'
        for status in ('', 'incomplete', 'exit 1'):
            with self.subTest(status=status):
                result = A.parse_failure(line, status)
                self.assertEqual(result['cause'], 'unknown_native_failure')
                self.assertEqual(result['raw_lines'], [line])
                self.assertEqual(result['input_read_warnings'], [])

    def test_completed_namelist_notice_does_not_mask_other_failures(self):
        warning = ' Reading force_parameters failed'
        for failure, cause in (
            ('[proc 0] ABORT: closure failed (step 17, stage 2)', 'closure_failure'),
            ('Reading another_parameters failed', 'unknown_native_failure')):
            with self.subTest(failure=failure):
                result = A.parse_failure(warning+'\n'+failure, 'exit 0', complete=True)
                self.assertEqual(result['cause'], cause)
                self.assertEqual(result['raw_lines'], [failure])
                self.assertEqual(result['input_read_warnings'], [warning])

    def test_actual_invalid_state_format_has_native_tt_step_and_stage(self):
        text = ('[proc      3] invalid state at t =   1.2345678900000000E+01, step        147, stage  2: '
                'lnD(ix, iy, iz) = (       5,       7,       1) =   8.0000000000000000E+02\n'
                '[proc      0] ABORT: non-finite value or |ln D| > s_abort\n')
        result = A.parse_failure(text, 'exit 1')
        self.assertEqual(result['cause'], 'invalid_state')
        self.assertEqual((result['step'], result['stage']), (147, 2))
        self.assertEqual(result['reported_native_time'], 12.3456789)
        self.assertEqual(result['time_origin'], 'native_log_stored_tt')
        self.assertEqual(len(result['raw_lines']), 2)

    def test_recovery_and_closure_abort_formats_do_not_invent_time(self):
        for line, cause in (
            ('[proc      0] ABORT: recovery failed at           17 points (step        148, stage  3); see recovery_fail_p*.dat',
             'recovery_failure'),
            ('[proc      0] ABORT: closure of q failed at            2 points (step        149, stage  1); see closure_fail_p*.dat',
             'closure_failure')):
            with self.subTest(cause=cause):
                result = A.parse_failure(line, 'exit 1')
                self.assertEqual(result['cause'], cause)
                self.assertEqual(result['step'], 148 if cause == 'recovery_failure' else 149)
                self.assertEqual(result['stage'], 3 if cause == 'recovery_failure' else 1)
                self.assertIsNone(result['reported_native_time'])
                self.assertEqual(result['time_origin'], 'unknown')

    def test_recovery_point_record_reports_its_stored_tt_only(self):
        text = ('[proc      2] recovery failure (stage  2):        148  1.2340000000000000D+01 '
                '      5      7      1 0.0 0.0 0.0 no_convergence 100 1.0E-3\n'
                '[proc      0] ABORT: recovery failed at           17 points (step        148, stage  2); see recovery_fail_p*.dat')
        result = A.parse_failure(text, 'exit 1')
        self.assertEqual(result['cause'], 'recovery_failure')
        self.assertEqual((result['step'], result['stage']), (148, 2))
        self.assertEqual(result['reported_native_time'], 12.34)

    def test_walltime_termination_and_unknown_keep_distinct_causes(self):
        for text, status, cause in (
            ('! Wall time has exceeded the set value. Terminating the simulation... !', 'incomplete', 'walltime_limit'),
            ('! Termination file has been detected. Terminating the simulation... !', 'incomplete', 'termination_file'),
            ('Finished the main loop :)', 'incomplete', 'incomplete_unspecified'),
            ('[proc 0] ABORT: non-finite value or |ln D| > s_abort', 'exit 1', 'nonfinite_or_s_abort'),
            ('unrecognized failure diagnostic', 'exit 2', 'unknown_native_failure')):
            result = A.parse_failure(text, status)
            self.assertEqual(result['cause'], cause)
            self.assertIsNone(result['reported_native_time'])
            self.assertIsNone(result['stage'])
        self.assertEqual(A.parse_failure('unrecognized failure diagnostic', 'exit 2')['raw_lines'],
                         ['unrecognized failure diagnostic'])
        self.assertIsNone(A.parse_failure('', '')['cause'])


class NativeReaderTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='ot2c_reader_')
        self.run = Path(self.tmp.name)/'run'
        self.run.mkdir()
        self.canonical = Q.expected_case(16, .2)
        shape = (7, 16, 2, 9)
        self.states = []
        for r in range(25):
            a = np.empty(shape, dtype=np.complex128)
            for field in range(7):
                for x in range(16):
                    for z in range(2):
                        for y in range(9):
                            value = 100000*r+10000*field+100*y+10*z+x
                            a[field, x, z, y] = complex(value, -value-.125)
            self.states.append(a)
        self.states.append(self.states[-1].copy())
        write_out3d(self.run, self.canonical, self.states)

    def tearDown(self):
        self.tmp.cleanup()

    def read(self):
        return A.read_out3d(self.run, self.canonical)

    def test_independent_fortran_order_and_offsets(self):
        times, states, detail = self.read()
        self.assertEqual(states.shape, (26, 7, 16, 2, 9))
        value = 100000*12+10000*3+100*7+10+5
        self.assertEqual(states[12, 3, 5, 1, 7], complex(value, -value-.125))
        self.assertEqual(detail['raw_records'], 26)
        self.assertEqual(detail['unique_records'], 25)
        np.testing.assert_array_equal(times[-2], times[-1])
        for got, want in zip(states, self.states):
            self.assertEqual(got.tobytes(), want.tobytes())

    def test_nonzero_gap_is_not_data(self):
        write_out3d(self.run, self.canonical, self.states, gap_byte=b'\xff')
        _, states, _ = self.read()
        np.testing.assert_array_equal(states[12], self.states[12])

    def test_packed_short_extra_and_fractional_record_rejected(self):
        p = self.run/'out3d/lnD.dat'
        original = p.read_bytes()
        packed = b''.join(encode(s[0]) for s in self.states)
        size = len(encode(self.states[0][0]))
        for bad in (packed, original[:-1], original[:-size], original+b'\0'*size):
            with self.subTest(size=len(bad)):
                p.write_bytes(bad)
                with self.assertRaises(ValueError):
                    self.read()
        p.write_bytes(original)

    def test_terminal_one_ulp_signedzero_and_nonfinite_rejected(self):
        p = self.run/'out3d/lnD.dat'
        original = p.read_bytes()
        size = len(encode(self.states[0][0]))
        for where, blob in ((50*size, struct.pack('<d', np.nextafter(self.states[-1][0, 0, 0, 0].real, math.inf))),
                            (0, struct.pack('<d', -0.0)), (2*size, struct.pack('<d', float('nan')))):
            data = bytearray(original)
            data[where:where+8] = blob
            p.write_bytes(data)
            if where == 0:  # initial signed zero is retained; only reference binding rejects it.
                _, states, _ = self.read()
                self.assertTrue(np.signbit(states[0, 0, 0, 0, 0].real))
            else:
                with self.assertRaises(ValueError):
                    self.read()
        p.write_bytes(original)

    def test_exact_time_shape_order_tsc_and_target_steps(self):
        p = self.run/'out3d/time.dat'
        original = p.read_bytes()
        times = np.loadtxt(p)
        variants = []
        a = times.copy(); a[12, 1] += self.canonical['dt']; variants.append(a)
        a = times.copy(); a[12] = a[11]; variants.append(a)
        a = times.copy(); a[[11, 12]] = a[[12, 11]]; variants.append(a)
        a = times.copy(); a[12] += self.canonical['dt']; variants.append(a)
        variants.extend((times[:, :1], np.column_stack((times, times[:, 0])), times[:-1]))
        for a in variants:
            np.savetxt(p, a, fmt='%.21e')
            with self.assertRaises(ValueError):
                self.read()
        p.write_bytes(original)

    def test_file_set_symlink_and_chunks_rejected(self):
        p = self.run/'out3d/extra.dat'
        p.write_bytes(b'')
        with self.assertRaises(ValueError): self.read()
        p.unlink()
        p = self.run/'out3d/bx.dat'
        saved = self.run/'saved.dat'
        p.rename(saved); p.symlink_to(saved)
        with self.assertRaises(ValueError): self.read()
        p.unlink(); saved.rename(p)
        (self.run/'chunk_1').mkdir()
        with self.assertRaises(ValueError): self.read()


class RunFixture(unittest.TestCase):
    """Reusable real-input fixture for run and aggregate regression tests."""
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='ot2c_native_')
        self.top = Path(self.tmp.name)
        self.runs = self.top/'runs'
        self.binary = patch.object(Q, 'binary_digest', return_value='dd5db79236d635ae39363a69367cd8e0')
        self.binary.start()
        report, paths, self.manifest, self.sha = Q.generate(self.runs, self.top/'reference', N=16)
        if not report['pass_']:
            raise AssertionError(report)
        self.states = {p.name: fake_outputs(p) for p in paths}
        self.run = self.runs/Q.case_name(16, .2)
        self.args = dict(reference_manifest=self.manifest, reference_sha256=self.sha)

    def tearDown(self):
        self.binary.stop()
        self.tmp.cleanup()

    def check(self, run=None):
        return A.check_run(self.run if run is None else run, **self.args)

    def alter_table(self, name, change):
        a = np.loadtxt(self.run/name)
        change(a)
        write_table(self.run/name, a)

    def remove_outputs(self):
        for name in ('calliope.out.std', 'exit_status', 'calliope_run.in', 'conservation.dat',
                     'cfl.dat', 'reg.dat', 'budget.dat', 'out3d', 'restart'):
            p = self.run/name
            if p.is_dir(): shutil.rmtree(p)
            elif p.exists(): p.unlink()


class NativeRunTests(RunFixture):
    def test_real_IC_fixed_reference_all_four_and_active_RJD(self):
        for name in Q.case_names(16):
            record = self.check(self.runs/name)
            self.assertTrue(record['pass_'], record['notes'])
            self.assertEqual(len(record['frames']), 25)
            self.assertEqual(record['stats']['values']['active_calls'], 3*record['canonical']['nstep'])
            self.assertEqual(record['scientific_verdict'], 'not_assessed')

    def test_raw_lnD_is_not_recovered_lnrho_or_unscaled_B(self):
        cj = json.loads((self.run/'case.json').read_text())
        canonical = Q.expected_case(cj['N'], cj['eps'])
        state = self.states[self.run.name]
        fields, detail = A.recover_frame(canonical, state, tt=0., tsc=0., M0=cj['initial']['initial_cons'][2])
        g, m = Q.model(canonical)
        p = m.prim(state)
        self.assertGreater(np.max(np.abs(g.ifft(state[0])-fields['lnrho'])), 1e-4)
        np.testing.assert_allclose(fields['lnrho'], np.log(p['rho']), rtol=0, atol=0)
        np.testing.assert_allclose(fields['velocity'], p['v']/cj['eps'], rtol=0, atol=0)
        np.testing.assert_allclose(fields['magnetic'], p['B']/(cj['eps']*math.sqrt(cj['sr_h'])), rtol=0, atol=0)
        self.assertTrue(detail['pass_'])
        for bad in (state.real, state[:, :, :1], state*np.nan):
            with self.assertRaises(ValueError):
                A.recover_frame(canonical, bad, tt=0., tsc=0., M0=cj['initial']['initial_cons'][2])
        bad = state.copy(); bad[0] = 0; bad[0, 0, 0, 0] = 800.
        with self.assertRaises(ValueError):
            A.recover_frame(canonical, bad, tt=0., tsc=0., M0=cj['initial']['initial_cons'][2])

    def test_all_native_nit_rows_and_physics_are_separate(self):
        path = self.run/'conservation.dat'
        original = path.read_bytes()
        for mx, mean in ((0., 0.), (100., 100.)):
            self.alter_table('conservation.dat', lambda a: a.__setitem__((slice(None), slice(23, 25)), [mx, mean]))
            self.assertTrue(self.check()['pass_'])
        for mx, mean in ((101., 0.), (1.5, 1.), (2., .1), (100., 1e308), (2., 0.)):
            path.write_bytes(original)
            def change(a): a[len(a)//2, 23:25] = [mx, mean]
            self.alter_table('conservation.dat', change)
            with np.errstate(over='raise', invalid='raise'):
                self.assertFalse(self.check()['pass_'])
        path.write_bytes(original)
        self.alter_table('conservation.dat', lambda a: a.__setitem__((len(a)//2, 2), a[0, 2]*1.01))
        self.assertFalse(self.check()['pass_'])

    def test_native_finite_time_dt_CFL_and_RJD_bounds(self):
        for name, column, value in (('budget.dat', 7, np.nan), ('cfl.dat', 2, .123),
                                    ('reg.dat', 2, .123), ('reg.dat', 3, -1.),
                                    ('reg.dat', 4, 1.1), ('reg.dat', 5, -1.),
                                    ('conservation.dat', 0, .123), ('budget.dat', 1, .123)):
            p = self.run/name; original = p.read_bytes()
            self.alter_table(name, lambda a: a.__setitem__((len(a)//2, column), value))
            self.assertFalse(self.check()['pass_'], (name, column, value))
            p.write_bytes(original)

    def test_input_metadata_IC_and_restart_tampering_rejected(self):
        for relative in ('calliope.in', 'case.json', 'nproc', 'ic/lnD.dat', 'restart/bx.dat'):
            p = self.run/relative; original = p.read_bytes()
            if relative.endswith('.dat'):
                bad = bytearray(original); bad[0] ^= 1; p.write_bytes(bad)
            else:
                p.write_bytes(original+b' altered\n')
            self.assertFalse(self.check()['pass_'], relative)
            p.write_bytes(original)
        p = self.run/'restart/time.dat'; original = p.read_bytes()
        lines = p.read_text().splitlines(); values = lines[1].split(); values[1] = '0.0'
        p.write_text(lines[0]+'\n'+' '.join(values)+'\n')
        self.assertFalse(self.check()['pass_'])
        p.write_bytes(original)

    def test_invalid_stats_incomplete_and_not_run_are_not_success(self):
        p = self.run/'calliope.out.std'; original = p.read_text()
        for bad in (original.replace('invalid_calls=0', 'invalid_calls=1'),
                    original.replace('max_nu_ratio= 2.0E-001', 'max_nu_ratio= 1.1'), original+original):
            p.write_text(bad)
            self.assertFalse(self.check()['pass_'])
        p.write_text('failure step=42 stage=2 time=0.25\n')
        (self.run/'exit_status').write_text('exit 1\n')
        r = self.check()
        self.assertFalse(r['pass_']); self.assertEqual(r['native_status']['state'], 'incomplete_or_failed')
        self.assertTrue(r['native_status']['failure_lines'])
        self.assertFalse(r['frames'])
        p.unlink(); (self.run/'exit_status').unlink()
        self.assertEqual(self.check()['native_status']['state'], 'missing_status_with_outputs')
        self.remove_outputs()
        self.assertEqual(self.check()['native_status']['state'], 'not_run')

    def test_native_failure_provenance_never_admits_frames(self):
        logs = (
            ('[proc      1] invalid state at t =   1.2500000000000000E-01, step         42, stage  2: '
             'lnD(ix, iy, iz) = (       1,       2,       1) = 8.0E+02\n'
             '[proc      0] ABORT: non-finite value or |ln D| > s_abort\n', 'invalid_state', 42, 2, .125),
            ('[proc      0] ABORT: recovery failed at            6 points (step         43, stage  3); '
             'see recovery_fail_p*.dat\n', 'recovery_failure', 43, 3, None),
            ('[proc      0] ABORT: closure of q failed at            2 points (step         44, stage  1); '
             'see closure_fail_p*.dat\n', 'closure_failure', 44, 1, None))
        for text, cause, step, stage, time in logs:
            (self.run/'calliope.out.std').write_text(text)
            (self.run/'exit_status').write_text('exit 1\n')
            result = self.check()
            self.assertFalse(result['pass_'])
            self.assertFalse(result['frames'])
            self.assertEqual(result['native_status']['failure']['cause'], cause)
            self.assertEqual(result['native_status']['failure']['step'], step)
            self.assertEqual(result['native_status']['failure']['stage'], stage)
            self.assertEqual(result['native_status']['failure']['reported_native_time'], time)

    def test_table_column_row_counts_runtime_nml_and_actual_binary(self):
        p = self.run/'budget.dat'; original = p.read_bytes()
        a = np.loadtxt(p)
        for bad in (a[:-1], a[:, :-1], np.column_stack((a, a[:, 0]))):
            write_table(p, bad)
            self.assertFalse(self.check()['pass_'])
        p.write_bytes(original)
        runtime = self.run/'calliope_run.in'
        original_runtime = runtime.read_bytes()
        nml = A.U.parse_namelist(runtime.read_text())
        nml['terminate']['max_wall_time'] = 1.5
        # Render expects quoted strings, whereas the parsed dictionary stores
        # unquoted strings. Change the single scalar in its original text.
        text = runtime.read_text()
        lines = ['  max_wall_time = 1.5d0' if line.strip().startswith('max_wall_time =') else line
                 for line in text.splitlines()]
        runtime.write_text('\n'.join(lines)+'\n')
        self.assertTrue(self.check()['pass_'])
        runtime.write_bytes(original_runtime+b' altered\n')
        self.assertFalse(self.check()['pass_'])
        runtime.write_bytes(original_runtime)
        with patch.object(Q, 'binary_digest', return_value=None):
            self.assertFalse(self.check()['pass_'])

    def test_external_pin_preflight_and_exclusive_writer(self):
        with self.assertRaises(ValueError):
            A.check_run(self.top/'absent', reference_manifest=None, reference_sha256=self.sha)
        with self.assertRaises(ValueError):
            A.check_run(self.top/'absent', reference_manifest=self.manifest, reference_sha256='bad')
        self.assertFalse(A.check_run(self.run, reference_manifest=self.manifest, reference_sha256='0'*64)['pass_'])
        manifest = json.loads(Path(self.manifest).read_text())
        npy = Path(self.manifest).parent/manifest['cases'][self.run.name]['reference']['filename']
        original = npy.read_bytes()
        changed = bytearray(original); changed[-1] ^= 1; npy.write_bytes(changed)
        self.assertFalse(self.check()['pass_'])
        npy.write_bytes(original)
        record = self.check()
        for bad in (dict(record, classification='passed'), dict(record, scientific_verdict='passed')):
            with self.assertRaises(ValueError): A.write_postcheck(bad, self.run)
        self.assertFalse((self.run/A.POSTCHECK).exists())
        p = A.write_postcheck(record, self.run)
        before = p.read_bytes()
        with self.assertRaises(ValueError): A.write_postcheck(record, self.run)
        self.assertEqual(p.read_bytes(), before)
        p.unlink()
        old = self.run/'postcheck_2b.json'; old.write_text('preserved')
        with self.assertRaises(ValueError): A.write_postcheck(record, self.run, old)
        p.symlink_to(old)
        with self.assertRaises(ValueError): A.write_postcheck(record, self.run)
        self.assertEqual(old.read_text(), 'preserved')


if __name__ == '__main__':
    unittest.main()
