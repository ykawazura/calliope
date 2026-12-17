#!/usr/bin/env python3
"""Compile and test the actual optional RJD accumulator on TSUBAME only.

    python -I test_reg_stage_stats_fortran.py

Requires mpif90 with a GNU Fortran backend. Each build uses the real
srmhd_util.F90 and the driver's minimal dependency stubs; the accumulator
is never reproduced in Python or in the driver. The linked driver runs as
a regular process without MPI_Init or mpirun. Its identity reductions test
report_timers without testing MPI or the full solver's call count. A local
clock stub supplies a positive solve timer without entering MPI_Wtime.
Debug and -O3 -ffast-math builds trap invalid/zero/overflow operations.
Native quiet/active and three-calls-per-step checks are separate tests.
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
MODULE = ROOT / 'src/model/SRMHD_COMP_ISOTH/srmhd_util.F90'
DRIVER = HERE / 'reg_stage_stats_driver.F90'
COMPILER = shutil.which('mpif90')
TRAPS = ['-ffpe-trap=invalid,zero,overflow']
FLAGS = {
    'debug': ['-O0', '-g', '-fcheck=all', '-Wall', '-Wextra', '-std=f2018', *TRAPS],
    'fast': ['-O3', '-ffast-math', *TRAPS],
}
ROW = re.compile(
    r' SRMHD_COMP_ISOTH reg_stage_stats: reg_on=([TF]) calls=(\d+)'
    r' active_calls=(\d+) invalid_calls=(\d+) max_nu_ratio= *(\d\.\d{17}E[+-]\d{3})'
)


@unittest.skipIf(COMPILER is None, 'mpif90 not found; load GNU Fortran/OpenMPI on TSUBAME')
class RegStageStatsFortranTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory(prefix='reg_stage_stats_')
        cls.addClassCleanup(cls.tmp.cleanup)
        cls.exe = {}
        for name, flags in FLAGS.items():
            build = Path(cls.tmp.name) / name
            build.mkdir()
            common = [COMPILER, *flags, '-J', str(build), '-I', str(build)]
            stubs, module = build / 'stubs.o', build / 'srmhd_util.o'
            commands = [
                [*common, '-DREG_STAGE_STATS_STUBS', '-c', str(DRIVER), '-o', str(stubs)],
                [*common, '-c', str(MODULE), '-o', str(module)],
                [*common, str(DRIVER), str(stubs), str(module), '-o', str(build / 'driver')],
            ]
            for cmd in commands:
                p = subprocess.run(cmd, cwd=build, capture_output=True, text=True, timeout=60)
                if p.returncode:
                    raise RuntimeError('%s build failed:\n%s%s' % (name, p.stdout, p.stderr))
            cls.exe[name] = build / 'driver'

    def run_mode(self, build, mode):
        p = subprocess.run([str(self.exe[build]), mode], capture_output=True, text=True, timeout=30)
        self.assertEqual(p.returncode, 0, '%s/%s:\n%s%s' % (build, mode, p.stdout, p.stderr))
        records = []
        for line in p.stdout.splitlines():
            if 'reg_stage_stats:' not in line:
                continue
            m = ROW.fullmatch(line)
            self.assertIsNotNone(m, 'schema mismatch: ' + line)
            on, calls, active, invalid, maximum = m.groups()
            maximum = float(maximum)
            self.assertTrue(math.isfinite(maximum))
            self.assertGreaterEqual(maximum, 0)
            records.append((on, int(calls), int(active), int(invalid), maximum))
        return p.stdout, records

    def check_mode(self, mode, expected):
        for build in FLAGS:
            with self.subTest(build=build, mode=mode):
                _, rows = self.run_mode(build, mode)
                self.assertEqual(rows, expected)

    def test_off_suppresses_summary(self):
        self.check_mode('off', [])
        self.check_mode('off_after_record', [])

    def test_on_before_any_stage(self):
        self.check_mode('zero', [('T', 0, 0, 0, 0.)])

    def test_quiet_thirty_observations(self):
        self.check_mode('quiet', [('T', 30, 0, 0, 0.)])

    def test_active_observations_keep_maximum(self):
        self.check_mode('active', [('T', 32, 32, 0, .75)])

    def test_mixed_active_counts(self):
        self.check_mode('mixed', [('T', 5, 3, 0, 1.)])

    def test_maximum_is_not_clamped_to_one(self):
        self.check_mode('unclamped', [('T', 1, 1, 0, 1.25)])

    def test_invalid_values_leave_permanent_evidence(self):
        self.check_mode('invalid_only', [('T', 5, 2, 5, 0.)])
        self.check_mode('invalid_then_valid', [('T', 8, 5, 5, 2.)])

    def test_regoff_is_identified_as_disabled(self):
        self.check_mode('regoff', [('F', 0, 0, 0, 0.)])

    def test_only_proc0_reports(self):
        self.check_mode('nonproc0', [])

    def test_reporting_does_not_reset_counters(self):
        self.check_mode('persistent', [('T', 1, 1, 0, .25), ('T', 2, 2, 0, .75)])

    def test_integer_output_has_no_fixed_width_limit(self):
        self.check_mode('many', [('T', 10001, 0, 0, 0.)])

    def test_process_invocations_start_at_zero(self):
        for build in FLAGS:
            with self.subTest(build=build):
                self.run_mode(build, 'active')
                _, rows = self.run_mode(build, 'zero')
                self.assertEqual(rows, [('T', 0, 0, 0, 0.)])


if __name__ == '__main__':
    unittest.main(verbosity=2)
