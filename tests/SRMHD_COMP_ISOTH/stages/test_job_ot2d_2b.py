#!/usr/bin/env python3
"""Stub-only batch-driver checks. Never submits or starts a real solver."""
import os
import shutil
import subprocess
import tempfile
import time
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
REL = Path('tests/SRMHD_COMP_ISOTH/stages')
MPI_STUB = r'''#!/bin/bash
set -eu
[[ "$*" == *"--map-by core --bind-to core"* && "$*" == *"-n 4"* ]]
args=("$@")
binary=$(basename "${args[${#args[@]}-2]}")
[[ "$binary" == "$(cat expected_binary)" ]]
case_name=$(basename "$PWD")
echo "$case_name $binary" >> "$DRY_TRACE"
attempt=0
[ ! -f mock_attempts ] || attempt=$(cat mock_attempts)
attempt=$((attempt+1)); echo "$attempt" > mock_attempts
if [ "${MOCK_NATIVE_FAIL:-}" = "$case_name" ]; then exit 7; fi
mkdir -p restart
if [ "${MOCK_INCOMPLETE:-}" = "$case_name" ] && [ "$attempt" = 1 ]; then
  printf '# mock time\n0.005 0.005\n' > restart/time.dat
  echo 'Wall time has exceeded'
  exit 0
fi
printf '# mock time\n0.01 0.01\n' > restart/time.dat
n=$(sed -n 's/^ *nstep *= *\([0-9]*\).*/\1/p' calliope_run.in | head -1)
echo " # of steps advanced          $n"
exit 0
'''
CHECKER_STUB = r'''#!/bin/bash
set -eu
name=$(basename "$1")
echo "$name" >> "$POST_TRACE"
[ "${MOCK_POST_FAIL:-}" != "$name" ]
'''


def install_stubs(root):
    """Install mock executables and copies of the committed drivers in a copy."""
    root = Path(root)
    (root/REL).mkdir(parents=True, exist_ok=True)
    for name in ('job-tsubame-cpu.sh', 'job-ot2d-2b.sh'):
        shutil.copyfile(HERE/name, root/REL/name)
    for name, body in (('mpi-stub', MPI_STUB), ('checker-stub', CHECKER_STUB)):
        path = root/name
        path.write_text(body)
        path.chmod(0o700)
    tools = root/'stub-tools'
    tools.mkdir(exist_ok=True)
    qsub = tools/'qsub'
    qsub.write_text('#!/bin/bash\nprintf "%s\\n" "$*" > "$QSUB_TRACE"\n')
    qsub.chmod(0o700)
    return dict(DRYRUN='1', MPIRUN=str(root/'mpi-stub'),
                DRYRUN_CHECKER=str(root/'checker-stub'), DRY_TRACE=str(root/'native.trace'),
                POST_TRACE=str(root/'post.trace'), RESOURCE='cpu_4', PAR='4', H_RT='1:00:00', BUDGET='57',
                QSUB_TRACE=str(root/'qsub.trace'), PATH=str(tools)+':'+os.environ.get('PATH',''))


class DriverTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='ot2d_2b_driver_')
        self.root = Path(self.tmp.name)
        self.env = dict(os.environ)
        for name in ('JOB_ID', 'JOB_DEADLINE', 'SINGLE_ATTEMPT', 'CASES', 'MOCK_NATIVE_FAIL',
                     'MOCK_INCOMPLETE', 'MOCK_POST_FAIL', 'NAME', 'REF_MANIFEST', 'REF_SHA256',
                     'RESUME_MANIFEST', 'RESUME_SHA256', 'PY'):
            self.env.pop(name, None)
        self.env.update(install_stubs(self.root))
        (self.root/'bin').mkdir()
        for name in ('sr_stub', 'parent_stub'):
            exe = self.root/'bin'/name
            exe.write_text('#!/bin/bash\nexit 99\n')
            exe.chmod(0o700)
        self.names = [f'{code}_e{eps}_N{n}_{refinement}' for n in (256,128)
                      for eps in ('005','01') for code in ('sr','parent') for refinement in ('coarse','half')]
        for i, name in enumerate(self.names):
            run = self.root/name
            (run/'ic').mkdir(parents=True)
            (run/'ic/time.dat').write_text('# mock time\n0 0\n')
            (run/'calliope.in').write_text("&time_parameters\n  dt = 0.001d0\n  nstep = 10\n  max_wall_time = 1.d0\n/\n&init_parameters\n  init_type = 'restart'\n/\n")
            (run/'nproc').write_text('4\n')
            binary = 'sr_stub' if name.startswith('sr_') else 'parent_stub'
            (run/'exe').write_text('bin/'+binary+'\n')
            (run/'expected_binary').write_text(binary+'\n')
        (self.root/'cases.txt').write_text('\n'.join(self.names)+'\n')
        self.env.update(CASEFILE='cases.txt', EXE='bin/sr_stub')

    def tearDown(self):
        self.tmp.cleanup()

    def run_script(self, name='job-ot2d-2b.sh'):
        return subprocess.run(['bash', str(REL/name)], cwd=self.root, env=self.env,
                              text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=60)

    def trace(self, name='native.trace'):
        p = self.root/name
        return p.read_text().splitlines() if p.exists() else []

    def resume_stubs(self):
        for name in ('reference.json', 'resume.json'):
            (self.root/name).write_text('{}\n')
        py = self.root/'python-verify-stub'
        py.write_text('''#!/bin/bash
set -eu
[[ "$1" == -I && "$2" == *prepare_ot2d_2b_resume.py && "$3" == verify ]]
[ "${MOCK_VERIFY_FAIL:-}" != 1 ] || exit 1
cat "$STUB_REMAIN"
''')
        py.chmod(0o700)
        remaining = self.root/'remaining.txt'
        remaining.write_text(''.join(str(self.root/n)+'\n' for n in self.names[1:]))
        self.env.update(PY=str(py), STUB_REMAIN=str(remaining), REF_MANIFEST='reference.json',
                        REF_SHA256='a'*64, RESUME_MANIFEST='resume.json', RESUME_SHA256='b'*64)
        (self.root/self.names[0]/'exit_status').write_text('exit 0\n')
        (self.root/self.names[0]/'postcheck_2b.json').write_text('{"pass_":false}\n')

    def test_resume_runs_only_verified_fifteen_and_preserves_original(self):
        self.resume_stubs()
        original = (self.root/self.names[0]/'postcheck_2b.json').read_bytes()
        result = self.run_script()
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertEqual([s.split()[0] for s in self.trace()], self.names[1:])
        self.assertEqual(self.trace('post.trace'), self.names[1:])
        self.assertEqual((self.root/self.names[0]/'postcheck_2b.json').read_bytes(), original)

    def test_resume_verifier_failure_never_submits_or_starts(self):
        self.resume_stubs()
        self.env['MOCK_VERIFY_FAIL'] = '1'
        for dryrun in (True, False):
            if not dryrun:
                self.env.pop('DRYRUN')
                self.env.pop('DRYRUN_CHECKER')
            self.assertNotEqual(self.run_script().returncode, 0)
            self.assertFalse(self.trace())
            self.assertFalse(self.trace('qsub.trace'))

    def test_resume_invalid_argument_pair_and_wrong_suffix_never_start(self):
        self.resume_stubs()
        self.env['REF_SHA256'] = ''
        self.assertNotEqual(self.run_script().returncode, 0)
        self.env['REF_SHA256'] = 'a'*64
        (self.root/'remaining.txt').write_text(str(self.root/self.names[0])+'\n')
        self.assertNotEqual(self.run_script().returncode, 0)
        self.assertFalse(self.trace())

    def test_resume_submission_propagates_all_pins_to_qsub_stub(self):
        self.resume_stubs()
        self.env.pop('DRYRUN')
        self.env.pop('DRYRUN_CHECKER')
        result = self.run_script()
        self.assertEqual(result.returncode, 0, result.stdout)
        args = (self.root/'qsub.trace').read_text()
        for part in ('REF_MANIFEST=', 'REF_SHA256='+('a'*64),
                     'RESUME_MANIFEST=', 'RESUME_SHA256='+('b'*64)):
            self.assertIn(part, args)
        self.assertFalse(self.trace())

    def test_all_cases_are_sequential_and_checked(self):
        result = self.run_script()
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertEqual([s.split()[0] for s in self.trace()], self.names)
        self.assertEqual(self.trace('post.trace'), self.names)
        self.assertTrue(all((self.root/c/'exit_status').read_text().strip() == 'exit 0' for c in self.names))
        self.assertFalse(any(self.root.glob('*/chunk_*')))
        self.assertIn('scientific verdict not_assessed', result.stdout)

    def test_native_failure_stops_before_next_case(self):
        self.env['MOCK_NATIVE_FAIL'] = self.names[0]
        result = self.run_script()
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(len(self.trace()), 1)
        self.assertFalse(self.trace('post.trace'))
        self.assertEqual((self.root/self.names[0]/'exit_status').read_text().strip(), 'exit 7')

    def test_incomplete_attempt_is_not_restarted(self):
        self.env['MOCK_INCOMPLETE'] = self.names[0]
        result = self.run_script()
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(len(self.trace()), 1)
        self.assertEqual((self.root/self.names[0]/'exit_status').read_text().strip(), 'incomplete')
        self.assertFalse((self.root/self.names[0]/'chunk_1').exists())

    def test_postcheck_failure_stops_after_exactly_two_cases(self):
        self.env['MOCK_POST_FAIL'] = self.names[1]
        result = self.run_script()
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual([s.split()[0] for s in self.trace()], self.names[:2])
        self.assertEqual(self.trace('post.trace'), self.names[:2])

    def test_existing_output_and_wrong_resources_are_rejected(self):
        self.env['H_RT'] = '2:00:00'
        self.assertNotEqual(self.run_script().returncode, 0)
        self.env['H_RT'] = '1:00:00'
        (self.root/self.names[0]/'exit_status').write_text('preserved\n')
        self.assertNotEqual(self.run_script().returncode, 0)
        self.assertFalse(self.trace())
        self.assertEqual((self.root/self.names[0]/'exit_status').read_text(), 'preserved\n')

    def test_dangling_output_symlinks_stop_before_mpi(self):
        for name in ('calliope.out.std', 'restart', 'postcheck_2b.json'):
            path = self.root/self.names[0]/name
            target = self.root/('must_not_create_'+name.replace('.','_'))
            path.symlink_to(target)
            self.assertNotEqual(self.run_script().returncode, 0)
            self.assertFalse(target.exists())
            self.assertFalse(self.trace())
            path.unlink()

    def test_reordered_or_duplicate_matrix_never_starts(self):
        for names in (list(reversed(self.names)), self.names[:-1]+self.names[:1]):
            (self.root/'cases.txt').write_text('\n'.join(names)+'\n')
            self.assertNotEqual(self.run_script().returncode, 0)
            self.assertFalse(self.trace())

    def test_common_runner_default_still_continues_incomplete(self):
        (self.root/'one.txt').write_text(self.names[0]+'\n')
        self.env.update(CASEFILE='one.txt', MOCK_INCOMPLETE=self.names[0])
        result = self.run_script('job-tsubame-cpu.sh')
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertEqual(len(self.trace()), 2)
        self.assertTrue((self.root/self.names[0]/'chunk_1').is_dir())
        self.assertEqual((self.root/self.names[0]/'exit_status').read_text().strip(), 'exit 0')

    def test_absolute_deadline_caps_even_a_long_remaining_budget(self):
        (self.root/'one.txt').write_text(self.names[0]+'\n')
        self.env.update(CASEFILE='one.txt', JOB_DEADLINE=str(int(time.time())+120))
        result = self.run_script('job-tsubame-cpu.sh')
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertFalse(self.trace())
        self.assertFalse((self.root/self.names[0]/'exit_status').exists())

    def test_common_submission_propagates_single_attempt_to_qsub_stub(self):
        (self.root/'one.txt').write_text(self.names[0]+'\n')
        self.env.pop('DRYRUN')
        self.env.update(CASEFILE='one.txt', SINGLE_ATTEMPT='1',
                        QSUB_TRACE=str(self.root/'qsub.trace'))
        result = self.run_script('job-tsubame-cpu.sh')
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertIn('SINGLE_ATTEMPT=1', (self.root/'qsub.trace').read_text())
        self.assertFalse(self.trace())

    def test_wrapper_submission_requests_one_fixed_job(self):
        self.env.pop('DRYRUN')
        self.env.pop('DRYRUN_CHECKER')
        result = self.run_script()
        self.assertEqual(result.returncode, 0, result.stdout)
        trace = (self.root/'qsub.trace').read_text()
        self.assertIn('-l cpu_4=1', trace)
        self.assertIn('-l h_rt=1:00:00', trace)
        self.assertIn('PAR=4,RESOURCE=cpu_4,BUDGET=57', trace)
        self.assertFalse(self.trace())
        self.assertFalse(self.trace('post.trace'))


if __name__ == '__main__':
    unittest.main(verbosity=2)
