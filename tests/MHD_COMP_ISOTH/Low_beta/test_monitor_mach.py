"""Exercise the checkpoint controller with real synthetic restart/diagnostics."""
from contextlib import redirect_stdout
import io
import json
import sys
import unittest
from unittest.mock import patch

import monitor_mach as monitor
import test_lowbeta_mach_analysis as fixtures


class MonitorTests(unittest.TestCase):
    def setUp(self):
        self.builder = fixtures.MachAnalysisTests()
        self.builder.setUp()

    def tearDown(self):
        self.builder.tearDown()

    def run_monitor(self, case, *flags):
        with patch.object(sys, 'argv', ['monitor_mach.py', str(case), *flags]):
            with redirect_stdout(io.StringIO()):
                with self.assertRaises(SystemExit) as raised:
                    monitor.main()
        return raised.exception.code, json.loads((case/'checkpoint_summary.json').read_text())

    def test_healthy_prefix_is_saved_and_can_continue(self):
        case, _ = self.builder.case(fraction=0.5)
        code, result = self.run_monitor(case)
        self.assertEqual(code, 0)
        self.assertEqual(result['outcome'], 'checkpoint')
        self.assertFalse((case/'execution_stop.json').exists())

    def test_wall_budget_stops_healthy_prefix_without_claiming_failure(self):
        case, _ = self.builder.case(fraction=0.5)
        code, result = self.run_monitor(case, '--wall-budget')
        self.assertEqual(code, 2)
        self.assertEqual(result['outcome'], 'cost_limit')
        self.assertEqual(result['stop_reason'], 'wall_budget')

    def test_solver_failure_cannot_be_relabelled_as_wall_budget(self):
        case, _ = self.builder.case(fraction=0.5)
        (case/'exit_status').write_text('exit 1\n')
        code, result = self.run_monitor(case, '--wall-budget')
        self.assertEqual(code, 2)
        self.assertEqual(result['outcome'], 'fail')
        self.assertEqual(result['stop_reason'], 'diagnostic_failure')

    def test_missing_calibration_never_allows_continuation(self):
        case, _ = self.builder.case(fraction=0.5)
        (case/'calibration.json').unlink()
        code, result = self.run_monitor(case)
        self.assertEqual(code, 2)
        self.assertEqual(result['outcome'], 'fail')


if __name__ == '__main__':
    unittest.main()
