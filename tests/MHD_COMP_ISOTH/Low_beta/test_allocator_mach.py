#!/usr/bin/env python3
"""Small physical fixtures for static/VMM allocator equivalence checks."""
from contextlib import redirect_stdout
import hashlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'stages'))
import check_allocator_mach as check
import gen_ic
from test_lowbeta import fixture


class AllocatorCheckTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.reference = self.make('reference')
        self.probe = self.make('probe')

    def tearDown(self):
        self.temp.cleanup()

    def make(self, name):
        case, _ = fixture(self.root / name, batch='calib', n_p=50)
        manifest = ''.join(hashlib.md5(path.read_bytes()).hexdigest() + '  ' +
                           str(path.relative_to(case))+'\n' for path in sorted((case/'ic').glob('*.dat')))
        (case/'generated.md5').write_text(manifest)
        (case/'calliope.out.std').write_text('MHD_COMP_ISOTH calibration completed\n')
        return case

    def result(self):
        result = check.compare(self.reference, self.probe)
        json.dumps(result, allow_nan=False)
        return result

    def test_identical_fifty_step_measurements_pass(self):
        result = self.result()
        self.assertTrue(result['ok'], result)
        self.assertTrue(result['array_equal'])
        self.assertEqual(len(result['fields']), 7)
        self.assertFalse(result['reference']['analysis']['ok'])
        self.assertEqual(result['reference']['analysis']['outcome'], 'measured')

    def test_final_coefficients_are_compared(self):
        grid = check.base.grid_of(self.probe)
        lk, mk, bk, time = gen_ic.read_restart(self.probe/'restart', grid)
        lk[0, 0, 0] += 1e-8
        gen_ic.write_restart(self.probe/'restart', grid, lk, mk, bk, tt=time)
        result = self.result()
        self.assertFalse(result['ok'])
        self.assertFalse(result['fields']['lnrho']['ok'])
        self.assertFalse(result['array_equal'])

    def test_initial_cfl_difference_is_detected(self):
        table = np.loadtxt(self.probe/'cfl.dat')
        table[0, 2] *= 1.00000001
        np.savetxt(self.probe/'cfl.dat', table)
        result = self.result()
        self.assertFalse(result['ok'])
        self.assertFalse(result['checks']['initial_cfl_adv'])

    def test_metadata_and_manifest_must_match(self):
        info = json.loads((self.probe/'case.json').read_text())
        info['Ms'] = 2
        (self.probe/'case.json').write_text(json.dumps(info))
        (self.probe/'generated.md5').write_text('different manifest\n')
        result = self.result()
        self.assertFalse(result['ok'])
        self.assertFalse(result['checks']['Ms'])
        self.assertFalse(result['checks']['ic_manifest'])

    def test_solver_exit_and_ipc_error_cannot_pass(self):
        (self.probe/'exit_status').write_text('exit 255\n')
        (self.probe/'calliope.out.std').write_text('NVSHMEM socket bind failed: Address already in use\n')
        result = self.result()
        self.assertFalse(result['ok'])
        self.assertFalse(result['probe']['checks']['exit_zero'])
        self.assertFalse(result['probe']['checks']['ipc_error_free'])

    def test_ipc_error_with_exit_zero_is_still_rejected(self):
        (self.probe/'calliope.out.std').write_text('NVSHMEMI_ERROR Unix socket bind failure\n')
        result = self.result()
        self.assertFalse(result['ok'])
        self.assertEqual(result['probe']['ipc_errors'][0]['ipc_error_lines'], 1)

    def test_short_or_gapped_measurement_is_not_accepted(self):
        table = np.loadtxt(self.probe/'budget.dat')
        np.savetxt(self.probe/'budget.dat', np.delete(table, 10, axis=0))
        result = self.result()
        self.assertFalse(result['ok'])
        self.assertFalse(result['probe']['checks']['executed_50_steps'])
        self.assertFalse(result['probe']['checks']['diagnostic_coverage'])

    def test_final_time_must_match(self):
        grid = check.base.grid_of(self.probe)
        lk, mk, bk, time = gen_ic.read_restart(self.probe/'restart', grid)
        gen_ic.write_restart(self.probe/'restart', grid, lk, mk, bk, tt=time-1e-5)
        result = self.result()
        self.assertFalse(result['ok'])
        self.assertFalse(result['checks']['final_time'])

    def test_nonfinite_diagnostics_fail_with_valid_json(self):
        table = np.loadtxt(self.probe/'cfl.dat')
        table[4, 2] = np.nan
        np.savetxt(self.probe/'cfl.dat', table)
        result = self.result()
        self.assertFalse(result['ok'])

    def test_cli_failure_writes_json_and_exits_one(self):
        (self.probe/'exit_status').write_text('exit 255\n')
        output = self.root/'comparison.json'
        argv = ['check_allocator_mach.py', str(self.reference), str(self.probe), '--json', str(output)]
        with patch.object(sys, 'argv', argv), redirect_stdout(io.StringIO()):
            with self.assertRaises(SystemExit) as stopped:
                check.main()
        self.assertEqual(stopped.exception.code, 1)
        self.assertFalse(json.loads(output.read_text())['ok'])


if __name__ == '__main__':
    unittest.main()
