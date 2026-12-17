#!/usr/bin/env python3
"""Compile and test actual SR forcing plus unchanged force_common on TSUBAME.

No MPI launcher, FFT library, solver integration or job is used. Dependency
stubs implement only serial ownership, identity broadcasts, bit classification
and fatal reporting. Projection, input validation, field sampling, OU update
and seed handling come from the production Fortran modules. All executable
checks run on TSUBAME only; importing this file never runs a driver.
"""
import math
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
MODULE = ROOT/'src/model/SRMHD_COMP_ISOTH/force.F90'
DRIVER = HERE/'forcing_driver.F90'
COMPILER = shutil.which('gfortran')
FLAGS = {
    # Common's existing RNG mixer uses GNU mixed-kind MOD; keep its source
    # unchanged and compile in GNU mode, as the production build does.
    'debug': ['-O0', '-g', '-fcheck=all', '-Wall', '-Wextra'],
    'fast': ['-O3', '-ffast-math'],
}
TRAPS = ['-ffpe-trap=invalid,zero,overflow']
FLOAT = r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?'


def input_text(*, names=('mx', 'my'), amplitudes=None, frequencies=None,
               lower=(0, 0, 1), upper=(1, 1, 1), fix_power=False,
               elsasser=False, driven=True, seed=314159):
    """Real common namelists; no replica of force sampling or validation."""
    count = len(names)
    amplitudes = [1.]*count if amplitudes is None else list(amplitudes)
    frequencies = [(0., -1.)]*count if frequencies is None else list(frequencies)
    lines = ["&force", ' driven = '+('T' if driven else 'F'),
             ' elsasser = '+('T' if elsasser else 'F'),
             ' fix_power = '+('T' if fix_power else 'F'),
             ' kmin = '+', '.join(str(float(x)) for x in lower),
             ' kmax = '+', '.join(str(float(x)) for x in upper),
             ' nfields = '+str(count), ' stir_seed = '+str(seed), '/', '&forced_fields']
    if count:
        lines.extend((' field_names = '+', '.join("'"+n+"'" for n in names),
                      ' amplitudes = '+', '.join(repr(a) for a in amplitudes),
                      ' frequencies = '+', '.join('(%s,%s)' % (r, i) for r, i in frequencies)))
    return '\n'.join(lines+['/', ''])


@unittest.skipIf(COMPILER is None, 'gfortran not found; use the TSUBAME GNU compiler')
class ForcingFortranTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory(prefix='srmhd_forcing_unit_')
        cls.addClassCleanup(cls.tmp.cleanup)
        cls.top, cls.exe = Path(cls.tmp.name), {}
        for name, flags in FLAGS.items():
            build = cls.top/name
            build.mkdir()
            common = [COMPILER, *flags, *TRAPS, '-J', str(build), '-I', str(build), '-I', str(MODULE.parent)]
            stubs, actual = build/'stubs.o', build/'actual_force.o'
            commands = [
                [*common, '-DFORCING_STUBS', '-c', str(DRIVER), '-o', str(stubs)],
                [*common, '-c', str(MODULE), '-o', str(actual)],
                [*common, str(DRIVER), str(stubs), str(actual), '-o', str(build/'driver')],
            ]
            for command in commands:
                result = subprocess.run(command, cwd=build, capture_output=True, text=True, timeout=60)
                if result.returncode:
                    raise RuntimeError('%s actual force build failed:\n%s%s' % (name, result.stdout, result.stderr))
            cls.exe[name] = build/'driver'

    def run_driver(self, build, mode, *, text=None, part=''):
        with tempfile.TemporaryDirectory(prefix='forcing_case_', dir=self.top) as directory:
            root = Path(directory)
            source = root/'force.in'
            source.write_text(input_text() if text is None else text)
            return subprocess.run([str(self.exe[build]), mode, str(source), part], cwd=root,
                                  capture_output=True, text=True, timeout=60)

    def success(self, build, mode, **kwargs):
        result = self.run_driver(build, mode, **kwargs)
        self.assertEqual(result.returncode, 0, build+'/'+mode+':\n'+result.stdout+result.stderr)
        self.assertNotIn('ASSERT', result.stdout)
        return result.stdout

    def test_projector_analytic_value_idempotence_evenness_and_hermitian(self):
        for build in FLAGS:
            with self.subTest(build=build):
                self.assertIn('OK projection', self.success(build, 'projection'))

    def test_actual_common_namelist_and_sample_solenoidal_guide_zero(self):
        for build in FLAGS:
            with self.subTest(build=build):
                self.assertIn('OK validation', self.success(build, 'validate'))
                self.assertIn('OK sample', self.success(build, 'sample'))
                unfiltered = input_text(names=('my',), lower=(3, 0, 1), upper=(3, 0, 1))
                self.assertIn('OK sample', self.success(build, 'sample_unfiltered', text=unfiltered))

    def test_kz_zero_constant_drive_is_allowed_without_inventing_ou_noise(self):
        text = input_text(names=('my',), lower=(1, 0, 0), upper=(1, 0, 0))
        for build in FLAGS:
            with self.subTest(build=build):
                self.assertIn('OK sample', self.success(build, 'sample', text=text))

    def test_missing_raw_field_and_unforced_modes_do_not_retain_cache(self):
        text = input_text(names=('my',), lower=(1, 1, 1), upper=(1, 1, 1))
        for build in FLAGS:
            with self.subTest(build=build):
                self.assertIn('OK sample', self.success(build, 'cache', text=text))

    def test_serial_partition_ownership_reconstructs_whole_sample(self):
        # This checks the actual set_mode ownership branches, not an MPI run.
        def rows(text):
            result = {}
            for line in text.splitlines():
                if line.startswith('MODE '):
                    tokens = line.split()
                    result[tuple(map(int, tokens[1:4]))] = tuple(map(float, tokens[4:]))
            return result
        for build in FLAGS:
            with self.subTest(build=build):
                whole = rows(self.success(build, 'dump'))
                left = rows(self.success(build, 'dump', part='left'))
                right = rows(self.success(build, 'dump', part='right'))
                self.assertEqual(len(whole), 8*8*5)
                self.assertFalse(set(left)&set(right))
                self.assertEqual({**left, **right}, whole)

    def test_incompatible_or_ineffective_driven_inputs_reject(self):
        bad = {
            'fix_power': input_text(fix_power=True),
            'elsasser': input_text(elsasser=True),
            'unknown_field': input_text(names=('ux',)),
            'duplicate_field': input_text(names=('my', 'my')),
            'negative_amplitude': input_text(amplitudes=(-1., 1.)),
            'growing_frequency': input_text(frequencies=((0., 1.), (0., -1.))),
            'no_modes': input_text(lower=(9, 9, 9), upper=(9, 9, 9)),
            'no_fields': input_text(names=()),
            'only_guide_field': input_text(names=('mz',)),
            'projection_zero': input_text(names=('mx',), lower=(1, 0, 1), upper=(1, 0, 1)),
            'all_amplitudes_zero': input_text(amplitudes=(0., 0.)),
            'all_modes_filtered': input_text(names=('my',), lower=(3, 0, 1), upper=(3, 0, 1)),
            'negative_band': input_text(lower=(-1, 0, 1)),
            'reversed_band': input_text(lower=(2, 0, 1), upper=(1, 1, 1)),
        }
        for build in FLAGS:
            for label, text in bad.items():
                with self.subTest(build=build, case=label):
                    result = self.run_driver(build, 'validate', text=text)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn('ABORT ', result.stdout)
                    self.assertNotIn('OK validation', result.stdout)
                    if label in ('negative_band', 'reversed_band'):
                        self.assertIn('require 0 <= kmin <= kmax', result.stdout)

    def test_nonfinite_amplitude_and_complex_frequency_reject_before_arithmetic(self):
        for build in FLAGS:
            for mode in ('nan_amplitude', 'inf_frequency_real', 'nan_frequency_imag', 'inf_band'):
                with self.subTest(build=build, mode=mode):
                    result = self.run_driver(build, mode)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn('ABORT ', result.stdout)
                    self.assertNotIn('OK validation', result.stdout)

    def test_off_does_not_apply_new_driven_parameter_restrictions(self):
        for build in FLAGS:
            with self.subTest(build=build):
                self.assertIn('OK validation', self.success(build, 'off_invalid'))

    def test_fixed_seed_reproducibility_and_unrelated_rng_independence(self):
        for build in FLAGS:
            with self.subTest(build=build):
                a = self.success(build, 'trace')
                b = self.success(build, 'trace')
                noisy = self.success(build, 'trace_noise')
                other = self.success(build, 'trace', text=input_text(seed=314160))
                traces = lambda text: [s for s in text.splitlines() if s.startswith('TRACE ')]
                self.assertEqual(len(traces(a)), 24)
                self.assertEqual(traces(a), traces(b))
                self.assertEqual(traces(a), traces(noisy))
                self.assertNotEqual(traces(a), traces(other))

    def test_actual_common_ou_finite_dt_stationary_variance_and_lag(self):
        text = input_text(names=('my',), lower=(1, 1, 1), upper=(1, 1, 1))
        dt, lag, gamma, amplitude = .2, 5, 1., 1.
        expected_variance = gamma*dt*amplitude**2/(1-math.exp(-2*gamma*dt))
        expected_correlation = math.exp(-gamma*dt*lag)
        for build in FLAGS:
            with self.subTest(build=build):
                result = self.success(build, 'ou', text=text)
                row = next(s for s in result.splitlines() if s.startswith('OU '))
                tokens = row.split()[1:]
                self.assertEqual(len(tokens), 4)
                self.assertTrue(all(re.fullmatch(FLOAT, x) is not None for x in tokens))
                mr, mi, variance, correlation = map(float, tokens)
                self.assertTrue(all(math.isfinite(x) for x in (mr, mi, variance, correlation)))
                self.assertLess(math.hypot(mr, mi), .025)
                self.assertLess(abs(variance/expected_variance-1), .04)
                self.assertLess(abs(correlation-expected_correlation), .02)
                # dt=.2 makes the finite-step correction >20%; a continuous
                # OU variance substituted for the actual recurrence fails.
                self.assertGreater(variance, .55*amplitude**2)


if __name__ == '__main__':
    unittest.main(verbosity=2)
