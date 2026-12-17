#!/usr/bin/env python3
"""Stub-only mixed-grid mass driver checks: no real qsub, MPI binary, or science Python.

install_stubs(root) also supports a DRYRUN copy with the real generator's
reference verifier; it never replaces that verifier or creates case inputs.
Unit fixtures alone install the standard-library VERIFIER_STUB below.
"""
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
REL = Path('tests/SRMHD_COMP_ISOTH/stages')
NAMES = ('sr_e1sqrt5_N128_half', 'sr_e1sqrt5_N256_matched')
BINARY = 'calliope_srmhd_v2e_stats_a5a095f'
MPI_STUB = r'''#!/bin/bash
set -eu
[[ "$*" == *"--map-by core --bind-to core"* && "$*" == *"-n 4"* ]]
args=("$@")
[[ "$(basename "${args[${#args[@]}-2]}")" == calliope_srmhd_v2e_stats_a5a095f ]]
name=$(basename "$PWD")
echo "native $name" >> "$EVENT_TRACE"
attempt=0
[ ! -f mock_attempts ] || attempt=$(cat mock_attempts)
attempt=$((attempt+1)); echo "$attempt" > mock_attempts
[ "${MOCK_NATIVE_FAIL:-}" != "$name" ] || exit 7
mkdir -p restart
if [ "${MOCK_INCOMPLETE:-}" = "$name" ]; then
  printf '# mock time\n0.005 0.005\n' > restart/time.dat
  echo 'Wall time has exceeded'
  exit 0
fi
printf '# mock time\n0.01 0.01\n' > restart/time.dat
n=$(sed -n 's/^ *nstep *= *\([0-9]*\).*/\1/p' calliope_run.in | head -1)
echo " # of steps advanced          $n"
'''
CHECKER_STUB = r'''#!/bin/bash
set -eu
[[ "$#" == 5 && "$2" == --manifest && "$4" == --sha256 ]]
[[ "$3" == "$REF_MANIFEST" && "$5" == "$REF_SHA256" ]]
name=$(basename "$1")
echo "post $name" >> "$EVENT_TRACE"
[ "${MOCK_POST_FAIL:-}" != "$name" ]
'''
VERIFIER_STUB = '''import argparse, hashlib, os, sys
from pathlib import Path
p = argparse.ArgumentParser()
p.add_argument('command', choices=['verify'])
p.add_argument('--runs', required=True, type=Path)
p.add_argument('--manifest', required=True, type=Path)
p.add_argument('--sha256', required=True)
p.add_argument('--fresh', action='store_true', required=True)
p.add_argument('--production', action='store_true', required=True)
a = p.parse_args()
with Path(os.environ['EVENT_TRACE']).open('a') as f:
    f.write('verify\\n')
assert all(os.environ.get(k) == '1' for k in
           ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'))
if os.environ.get('MOCK_VERIFY_FAIL') == '1':
    sys.exit(3)
if hashlib.sha256(a.manifest.read_bytes()).hexdigest() != a.sha256:
    sys.exit(4)
if not a.runs.is_dir():
    sys.exit(5)
'''


def install_stubs(root):
    """Copy only the two drivers and install MPI/checker/qsub stubs in a copy."""
    root = Path(root)
    (root/REL).mkdir(parents=True, exist_ok=True)
    for name in ('job-tsubame-cpu.sh', 'job-ot2d-mass.sh'):
        shutil.copyfile(HERE/name, root/REL/name)
    for name, body in (('mpi-stub', MPI_STUB), ('checker-stub', CHECKER_STUB)):
        p = root/name
        p.write_text(body)
        p.chmod(0o700)
    tools = root/'stub-tools'
    tools.mkdir(exist_ok=True)
    qsub = tools/'qsub'
    qsub.write_text('#!/bin/bash\nprintf "%s\\n" "$*" > "$QSUB_TRACE"\n')
    qsub.chmod(0o700)
    return dict(DRYRUN='1', MPIRUN=str(root/'mpi-stub'), DRYRUN_CHECKER=str(root/'checker-stub'),
                EVENT_TRACE=str(root/'events.trace'), QSUB_TRACE=str(root/'qsub.trace'),
                RESOURCE='cpu_4', PAR='4', H_RT='1:00:00', BUDGET='57',
                PATH=str(tools)+':'+os.environ.get('PATH', ''))


class DriverTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='ot2d_mass_driver_')
        self.root = Path(self.tmp.name).resolve()
        self.env = dict(os.environ)
        for name in ('JOB_ID', 'JOB_DEADLINE', 'SINGLE_ATTEMPT', 'CASES', 'NAME', 'PY',
                     'MOCK_NATIVE_FAIL', 'MOCK_INCOMPLETE', 'MOCK_POST_FAIL', 'MOCK_VERIFY_FAIL',
                     'REF_MANIFEST', 'REF_SHA256', 'RESUME_MANIFEST', 'RESUME_SHA256',
                     'NHOSTS', 'NSLOTS'):
            self.env.pop(name, None)
        self.env.update(install_stubs(self.root))
        (self.root/REL/'gen_ot2d_mass.py').write_text(VERIFIER_STUB)
        # Submission tests only need its presence; it is never executed.
        (self.root/REL/'analyze_ot2d_mass_runs.py').write_text('raise RuntimeError("not a test checker")\n')
        (self.root/'bin').mkdir()
        binary = self.root/'bin'/BINARY
        binary.write_text('#!/bin/bash\nexit 99\n')
        binary.chmod(0o700)
        self.runs = self.root/'pilot'
        self.runs.mkdir()
        for name in NAMES:
            run = self.runs/name
            (run/'ic').mkdir(parents=True)
            (run/'ic/time.dat').write_text('# mock time\n0 0\n')
            (run/'case.json').write_text('{}\n')
            (run/'calliope.in').write_text("&time_parameters\n  dt = 0.001d0\n  nstep = 10\n  max_wall_time = 1.d0\n/\n&init_parameters\n  init_type = 'restart'\n/\n")
            (run/'nproc').write_text('4\n')
            (run/'exe').write_text('bin/'+BINARY+'\n')
        self.casefile = self.runs/'cases_mass.txt'
        self.casefile.write_text(''.join('pilot/'+n+'\n' for n in NAMES))
        self.manifest = self.root/'reference.json'
        self.manifest.write_text('{"fixture": "pinned"}\n')
        self.env.update(CASEFILE=str(self.casefile), EXE=str(binary), PY=sys.executable,
                        REF_MANIFEST=str(self.manifest),
                        REF_SHA256=hashlib.sha256(self.manifest.read_bytes()).hexdigest())

    def tearDown(self):
        self.tmp.cleanup()

    def run_script(self):
        return subprocess.run(['bash', str(REL/'job-ot2d-mass.sh')], cwd=self.root,
                              env=self.env, text=True, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, timeout=60)

    def events(self):
        p = self.root/'events.trace'
        return p.read_text().splitlines() if p.exists() else []

    def no_native_or_submission(self):
        self.assertFalse(any(x.startswith('native ') for x in self.events()))
        self.assertFalse((self.root/'qsub.trace').exists())

    def test_exact_order_one_attempt_and_postcheck_before_next(self):
        result = self.run_script()
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertEqual(self.events(), ['verify']+[x for n in NAMES for x in ('native '+n, 'post '+n)])
        self.assertIn('scientific verdict not_assessed', result.stdout)
        for n in NAMES:
            run = self.runs/n
            self.assertEqual((run/'mock_attempts').read_text().strip(), '1')
            self.assertEqual((run/'exit_status').read_text().strip(), 'exit 0')
            self.assertFalse(list(run.glob('chunk_*')))

    def test_submission_verifies_then_propagates_pins_and_fixed_resources(self):
        self.env.pop('DRYRUN')
        self.env.pop('DRYRUN_CHECKER')
        result = self.run_script()
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertEqual(self.events(), ['verify'])
        args = (self.root/'qsub.trace').read_text()
        for part in ('-l cpu_4=1', '-l h_rt=1:00:00', 'PAR=4,RESOURCE=cpu_4,BUDGET=57',
                     'REF_MANIFEST='+str(self.manifest), 'REF_SHA256='+self.env['REF_SHA256'],
                     'PY='+sys.executable):
            self.assertIn(part, args)

    def test_verifier_failure_blocks_submission_and_batch_native(self):
        self.env['MOCK_VERIFY_FAIL'] = '1'
        for mode in ('dryrun', 'submission', 'batch'):
            if mode != 'dryrun':
                self.env.pop('DRYRUN', None)
                self.env.pop('DRYRUN_CHECKER', None)
            if mode == 'batch':
                self.env.update(JOB_ID='test_job', NHOSTS='1', NSLOTS='4')
            self.assertNotEqual(self.run_script().returncode, 0)
            self.no_native_or_submission()
        self.assertEqual(self.events(), ['verify']*3)

    def test_missing_malformed_wrong_pin_and_tampered_manifest(self):
        self.env['REF_MANIFEST'] = ''
        self.assertNotEqual(self.run_script().returncode, 0)
        self.no_native_or_submission()
        self.env['REF_MANIFEST'] = str(self.manifest)
        for pin in ('', 'wrong', 'f'*64):
            self.env['REF_SHA256'] = pin
            self.assertNotEqual(self.run_script().returncode, 0)
            self.no_native_or_submission()
        self.env['REF_SHA256'] = hashlib.sha256(self.manifest.read_bytes()).hexdigest()
        self.manifest.write_text('tampered\n')
        self.assertNotEqual(self.run_script().returncode, 0)
        self.no_native_or_submission()

    def test_resources_and_resume_and_invalid_dryrun_are_rejected(self):
        for key, value in (('RESOURCE', 'cpu_8'), ('PAR', '8'), ('H_RT', '2:00:00'),
                           ('BUDGET', '58'), ('RESUME_MANIFEST', 'resume.json'), ('DRYRUN', '0')):
            old = self.env.get(key)
            self.env[key] = value
            self.assertNotEqual(self.run_script().returncode, 0, key)
            self.no_native_or_submission()
            if old is None:
                self.env.pop(key)
            else:
                self.env[key] = old

    def test_reordered_duplicate_or_missing_case_rejects_before_verification(self):
        for names in (tuple(reversed(NAMES)), NAMES[:-1]+NAMES[:1], NAMES[:-1]):
            self.casefile.write_text(''.join('pilot/'+n+'\n' for n in names))
            self.assertNotEqual(self.run_script().returncode, 0)
            self.assertEqual(self.events(), [])
            self.no_native_or_submission()

    def test_partial_outputs_or_dangling_symlinks_are_preserved(self):
        run = self.runs/NAMES[0]
        for name in ('exit_status', 'calliope_run.in', 'calliope.out.std', 'restart', 'out3d',
                     'postcheck_mass.json', 'cfl.dat', 'reg.dat', 'budget.dat', 'chunk_1', '.partial'):
            p = run/name
            p.write_text('preserve\n')
            self.assertNotEqual(self.run_script().returncode, 0, name)
            self.assertEqual(p.read_text(), 'preserve\n')
            p.unlink()
            target = self.root/('absent_'+name)
            p.symlink_to(target)
            self.assertNotEqual(self.run_script().returncode, 0, name)
            self.assertFalse(target.exists())
            p.unlink()
        self.no_native_or_submission()

    def test_input_case_list_case_and_reference_aliases_reject(self):
        for p in (self.casefile, self.manifest, self.runs/NAMES[0]/'nproc', self.runs/NAMES[0]):
            saved = p.with_name(p.name+'.saved')
            p.rename(saved)
            p.symlink_to(saved, target_is_directory=saved.is_dir())
            self.assertNotEqual(self.run_script().returncode, 0)
            p.unlink()
            saved.rename(p)
        self.no_native_or_submission()

    def test_wrong_nproc_and_case_executable_reject(self):
        run = self.runs/NAMES[0]
        (run/'nproc').write_text('16\n')
        self.assertNotEqual(self.run_script().returncode, 0)
        (run/'nproc').write_text('4\n')
        other = self.root/'bin'/'other'
        other.write_text('#!/bin/bash\nexit 99\n')
        other.chmod(0o700)
        (run/'exe').write_text(str(other)+'\n')
        self.assertNotEqual(self.run_script().returncode, 0)
        self.no_native_or_submission()

    def test_previous_stage_roots_cannot_be_used_even_with_fresh_case_names(self):
        for old in ('calib', 'calib4', 'parent_calib4', 'reg_stats_check', 'early2b',
                    'pilot2c_20261208', 'pilot2c_20261208_reference'):
            protected = self.root/'tests/SRMHD_COMP_ISOTH/runs/ot2d'/old
            protected.parent.mkdir(parents=True, exist_ok=True)
            self.runs.rename(protected)
            casefile = protected/'cases_mass.txt'
            casefile.write_text(''.join(str(protected/n)+'\n' for n in NAMES))
            self.env['CASEFILE'] = str(casefile)
            self.assertNotEqual(self.run_script().returncode, 0, old)
            self.assertEqual(self.events(), [])
            protected.rename(self.runs)
        self.no_native_or_submission()

    def test_native_failure_stops_before_checker_and_next_case(self):
        self.env['MOCK_NATIVE_FAIL'] = NAMES[0]
        self.assertNotEqual(self.run_script().returncode, 0)
        self.assertEqual(self.events(), ['verify', 'native '+NAMES[0]])
        self.assertEqual((self.runs/NAMES[0]/'exit_status').read_text().strip(), 'exit 7')

    def test_old_root_audit_tree_is_protected(self):
        audit = self.root/'check_ot2d_previous_audit'
        self.runs.rename(audit)
        casefile = audit/'cases_mass.txt'
        casefile.write_text(''.join(str(audit/n)+'\n' for n in NAMES))
        self.env['CASEFILE'] = str(casefile)
        before = {str(p.relative_to(audit)): p.read_bytes()
                  for p in audit.rglob('*') if p.is_file()}
        self.assertNotEqual(self.run_script().returncode, 0)
        self.assertEqual(self.events(), [])
        self.no_native_or_submission()
        self.assertEqual(before, {str(p.relative_to(audit)): p.read_bytes()
                                  for p in audit.rglob('*') if p.is_file()})

    def test_incomplete_case_is_not_restarted(self):
        self.env['MOCK_INCOMPLETE'] = NAMES[0]
        self.assertNotEqual(self.run_script().returncode, 0)
        self.assertEqual(self.events(), ['verify', 'native '+NAMES[0]])
        run = self.runs/NAMES[0]
        self.assertEqual((run/'mock_attempts').read_text().strip(), '1')
        self.assertEqual((run/'exit_status').read_text().strip(), 'incomplete')
        self.assertFalse(list(run.glob('chunk_*')))

    def test_postcheck_failure_stops_before_second_case(self):
        self.env['MOCK_POST_FAIL'] = NAMES[0]
        self.assertNotEqual(self.run_script().returncode, 0)
        self.assertEqual(self.events(), ['verify', 'native '+NAMES[0], 'post '+NAMES[0]])
        self.assertFalse((self.runs/NAMES[1]/'exit_status').exists())

    def test_earlier_deadline_exhaustion_and_invalid_deadline_start_nothing(self):
        for cap in (str(int(time.time())+120), 'not_seconds'):
            self.env['JOB_DEADLINE'] = cap
            self.assertNotEqual(self.run_script().returncode, 0)
            self.no_native_or_submission()

    def test_later_deadline_cannot_extend_the_fixed_budget(self):
        self.env['JOB_DEADLINE'] = str(int(time.time())+7200)
        result = self.run_script()
        self.assertEqual(result.returncode, 0, result.stdout)
        # The runner writes the bounded max_wall_time into its execution copy.
        text = (self.runs/NAMES[0]/'calliope_run.in').read_text()
        line = next(s for s in text.splitlines() if 'max_wall_time' in s)
        value = float(line.split('=')[1].strip().replace('d', 'e'))
        self.assertLessEqual(value, 56/60)

    def test_budget_exhaustion_after_one_postcheck_starts_no_next_case(self):
        clock = self.root/'stub-tools'/'date'
        clock.write_text('''#!/bin/bash
set -eu
if [ "${1:-}" = +%s ] && [ -f "$EVENT_TRACE" ] && \\
    grep -q '^post sr_e1sqrt5_N128_half$' "$EVENT_TRACE"; then
    echo "$MOCK_EXPIRED_TIME"
else
    exec /bin/date "$@"
fi
''')
        clock.chmod(0o700)
        self.env['MOCK_EXPIRED_TIME'] = str(int(time.time())+3600)
        self.assertNotEqual(self.run_script().returncode, 0)
        self.assertEqual(self.events(), ['verify', 'native '+NAMES[0], 'post '+NAMES[0]])
        self.assertFalse((self.runs/NAMES[1]/'exit_status').exists())

    def test_production_checker_override_is_rejected_before_qsub(self):
        self.env.pop('DRYRUN')
        self.assertNotEqual(self.run_script().returncode, 0)
        self.no_native_or_submission()

    def test_external_submission_deadline_cannot_be_silently_lost_at_qsub(self):
        self.env.pop('DRYRUN')
        self.env.pop('DRYRUN_CHECKER')
        self.env['JOB_DEADLINE'] = str(int(time.time())+120)
        self.assertNotEqual(self.run_script().returncode, 0)
        self.no_native_or_submission()


if __name__ == '__main__':
    unittest.main(verbosity=2)
