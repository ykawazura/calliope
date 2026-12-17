#!/usr/bin/env python3
"""Forcing workflow tests. Full scientific suite: TSUBAME only.

--stdlib-only runs AST-extracted path/hash guards and stub-only driver tests;
it never imports NumPy or the scientific workflow and never runs real MPI/qsub.
install_stubs(copyroot) leaves the real verifier in a copy intact.
"""
import ast
import hashlib
import importlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
REL = Path('tests/SRMHD_COMP_ISOTH/stages')
OLD = 'calliope_srmhd_v2e_stats_a5a095f'
CAND = 'forcing_candidate'
NAMES = ('off_quiet_old_np4', 'off_quiet_candidate_np4', 'off_active_old_np4',
         'off_active_candidate_np4', 'driven_quiet_candidate_np4',
         'driven_active_candidate_np4', 'driven_quiet_candidate_np1')
VERIFIER_STUB = '''import argparse,hashlib,os,sys
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('command',choices=['verify'])
p.add_argument('--runs',required=True);p.add_argument('--manifest',required=True,type=Path)
p.add_argument('--sha256',required=True);p.add_argument('--fresh',required=True,action='store_true')
a=p.parse_args()
with Path(os.environ['EVENT_TRACE']).open('a') as f:f.write('verify\\n')
if os.environ.get('MOCK_VERIFY_FAIL')=='1' or hashlib.sha256(a.manifest.read_bytes()).hexdigest()!=a.sha256:sys.exit(3)
'''
MPI_STUB = r'''#!/bin/bash
set -eu
args=("$@")
np=$(cat nproc)
case "$np" in
 4) [[ " $* " == *" --map-by core --bind-to core "* ]] || exit 1 ;;
 1) [[ " $* " == *" --bind-to none "* ]] || exit 1 ;;
 *) exit 1 ;;
esac
[[ " $* " == *" -n $np "* ]] || exit 1
[[ "$(basename "${args[${#args[@]}-2]}")" == "$(basename "$(cat exe)")" ]] || exit 1
name=$(basename "$PWD");echo "native $name $np" >> "$EVENT_TRACE"
[ "${MOCK_NATIVE_FAIL:-}" != "$name" ] || exit 7
mkdir -p restart
if [ "${MOCK_INCOMPLETE:-}" = "$name" ]; then
  printf '# t\n0.0002 0.0002\n' > restart/time.dat;echo 'Wall time has exceeded';exit 0
fi
printf '# t\n0.0004 0.0004\n' > restart/time.dat
echo ' # of steps advanced 4'
'''
CHECKER_STUB = r'''#!/bin/bash
set -eu
args=("$@")
[[ "${args[${#args[@]}-1]}" == "$REF_SHA256" ]]
if [ "$1" = check ]; then
 name=$(basename "$2");echo "post $name" >> "$EVENT_TRACE"
 [ "${MOCK_POST_FAIL:-}" != "$name" ]
else
 [[ "$1" = analyze ]];echo 'analyze' >> "$EVENT_TRACE"
fi
'''


def install_stubs(root):
    root = Path(root); (root/REL).mkdir(parents=True, exist_ok=True)
    for name in ('job-forcing.sh', 'job-tsubame-cpu.sh'):
        shutil.copyfile(HERE/name, root/REL/name)
    for name, body in (('mpi-stub', MPI_STUB), ('checker-stub', CHECKER_STUB)):
        p = root/name; p.write_text(body); p.chmod(0o700)
    tools = root/'stub-tools'; tools.mkdir(exist_ok=True)
    q = tools/'qsub'; q.write_text('#!/bin/bash\nprintf "%s\\n" "$*" > "$QSUB_TRACE"\n'); q.chmod(0o700)
    return dict(DRYRUN='1', MPIRUN=str(root/'mpi-stub'), DRYRUN_CHECKER=str(root/'checker-stub'),
                EVENT_TRACE=str(root/'events.trace'), QSUB_TRACE=str(root/'qsub.trace'),
                RESOURCE='cpu_4', PAR='4', H_RT='0:10:00', BUDGET='7',
                PATH=str(tools)+':'+os.environ.get('PATH', ''))


class BoundaryTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(); self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name).resolve(); (self.root/'bin').mkdir()
        tree = ast.parse((HERE/'check_forcing.py').read_text())
        names = {'candidate_spec', 'binary_digest', 'md5', '_pin', '_new_tree'}
        nodes = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in names]
        self.ns = dict(ROOT=self.root, OLD_EXE='bin/'+OLD, Path=Path, hashlib=hashlib, os=os, re=re)
        exec(compile(ast.Module(body=nodes, type_ignores=[]), '<forcing-stdlib-guards>', 'exec'), self.ns)

    def test_candidate_exact_hash_and_executable_permission(self):
        p = self.root/'bin'/CAND; p.write_bytes(b'candidate'); p.chmod(0o700)
        h = hashlib.md5(p.read_bytes()).hexdigest()
        self.assertEqual(self.ns['candidate_spec']('bin/'+CAND, h), dict(path='bin/'+CAND, md5=h))
        with self.assertRaises(ValueError): self.ns['candidate_spec']('bin/'+CAND, '0'*32)
        p.chmod(0o600)
        with self.assertRaises(ValueError): self.ns['candidate_spec']('bin/'+CAND, h)

    def test_path_traversal_old_alias_and_bad_pin_rejected(self):
        for name in ('bin/../bad', '/bin/bad', 'bin/a b', 'bin/'+OLD):
            with self.assertRaises(ValueError): self.ns['candidate_spec'](name, 'a'*32, verify=False)
        p = self.root/'bin'/CAND; p.symlink_to(self.root/'missing')
        with self.assertRaises(ValueError): self.ns['candidate_spec']('bin/'+CAND, 'a'*32, verify=False)
        for pin in (None, '', 'A'*64, 'x'*64):
            with self.assertRaises(ValueError): self.ns['_pin'](pin)

    def test_protected_old_data_and_source_tree_rejected(self):
        old = self.root/'tests/SRMHD_COMP_ISOTH/runs/ot2d'; old.mkdir(parents=True)
        for p in (old/'new', self.root/'src/new', self.root/'bin/new', self.root/'tasks/new'):
            with self.assertRaises(ValueError): self.ns['_new_tree'](p)
        self.assertEqual(self.ns['_new_tree'](self.root/'fresh'), self.root/'fresh')


class DriverTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='forcing_driver_'); self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name).resolve(); self.env = dict(os.environ)
        for k in ('JOB_ID', 'JOB_DEADLINE', 'RESUME_MANIFEST', 'RESUME_SHA256', 'CASES',
                  'MOCK_VERIFY_FAIL', 'MOCK_NATIVE_FAIL', 'MOCK_INCOMPLETE', 'MOCK_POST_FAIL'):
            self.env.pop(k, None)
        self.env.update(install_stubs(self.root)); self.env['PY'] = sys.executable
        (self.root/REL/'check_forcing.py').write_text(VERIFIER_STUB)
        (self.root/'bin').mkdir()
        for name in (OLD, CAND):
            p = self.root/'bin'/name; p.write_text('#!/bin/bash\nexit 99\n'); p.chmod(0o700)
        self.runs = self.root/'runs'; self.runs.mkdir()
        for i, name in enumerate(NAMES):
            p = self.runs/name; (p/'ic').mkdir(parents=True)
            (p/'ic/time.dat').write_text('# t\n0 0\n'); (p/'case.json').write_text('{}\n')
            (p/'calliope.in').write_text("&time_parameters\n dt=1d-4\n nstep=4\n max_wall_time=1d0\n/\n&init_parameters\n init_type='restart'\n/\n")
            (p/'nproc').write_text('1\n' if i == 6 else '4\n')
            (p/'exe').write_text('bin/'+(OLD if '_old_' in name else CAND)+'\n')
        self.casefile = self.runs/'cases_forcing.txt'
        self.casefile.write_text(''.join('runs/'+n+'\n' for n in NAMES))
        self.manifest = self.root/'reference.json'; self.manifest.write_text('{}\n')
        self.env.update(CASEFILE=str(self.casefile), REF_MANIFEST=str(self.manifest),
                        REF_SHA256=hashlib.sha256(self.manifest.read_bytes()).hexdigest())

    def run_driver(self):
        return subprocess.run(['bash', str(REL/'job-forcing.sh')], cwd=self.root, env=self.env,
                              text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30)

    def events(self):
        p = self.root/'events.trace'; return p.read_text().splitlines() if p.exists() else []

    def test_all_seven_are_ordered_np1_is_last_and_final_analysis_runs(self):
        r = self.run_driver(); self.assertEqual(r.returncode, 0, r.stdout)
        wanted = ['verify']+[x for i, n in enumerate(NAMES) for x in ('native '+n+(' 1' if i == 6 else ' 4'), 'post '+n)]+['analyze']
        self.assertEqual(self.events(), wanted)
        self.assertFalse((self.root/'qsub.trace').exists())

    def test_submission_uses_only_qsub_stub_and_propagates_pins(self):
        self.env.pop('DRYRUN'); self.env.pop('DRYRUN_CHECKER'); self.env.pop('MPIRUN')
        r = self.run_driver(); self.assertEqual(r.returncode, 0, r.stdout)
        self.assertEqual(self.events(), ['verify'])
        args = (self.root/'qsub.trace').read_text()
        for s in ('-l cpu_4=1', '-l h_rt=0:10:00', 'REF_SHA256='+self.env['REF_SHA256'], 'BUDGET=7'):
            self.assertIn(s, args)

    def test_bad_pin_verifier_and_resource_never_start(self):
        for k, value in (('REF_SHA256', 'f'*64), ('MOCK_VERIFY_FAIL', '1'), ('PAR', '8')):
            old = self.env.get(k); self.env[k] = value
            self.assertNotEqual(self.run_driver().returncode, 0)
            self.assertFalse(any(s.startswith('native ') for s in self.events()))
            if old is None: self.env.pop(k)
            else: self.env[k] = old

    def test_reordered_or_duplicate_list_rejected(self):
        for names in (tuple(reversed(NAMES)), NAMES[:-1]+NAMES[:1]):
            self.casefile.write_text(''.join('runs/'+n+'\n' for n in names))
            self.assertNotEqual(self.run_driver().returncode, 0)
            self.assertEqual(self.events(), [])

    def test_existing_or_dangling_output_is_preserved(self):
        p = self.runs/NAMES[0]/'restart'; target = self.root/'absent'
        p.symlink_to(target)
        self.assertNotEqual(self.run_driver().returncode, 0); self.assertFalse(target.exists())
        self.assertEqual(self.events(), [])

    def test_native_failure_is_single_attempt_then_analysis(self):
        self.env['MOCK_NATIVE_FAIL'] = NAMES[0]
        r = self.run_driver(); self.assertNotEqual(r.returncode, 0)
        self.assertEqual(self.events(), ['verify', 'native '+NAMES[0]+' 4', 'analyze'])

    def test_incomplete_is_not_resumed(self):
        self.env['MOCK_INCOMPLETE'] = NAMES[0]
        self.assertNotEqual(self.run_driver().returncode, 0)
        self.assertEqual(self.events(), ['verify', 'native '+NAMES[0]+' 4', 'analyze'])
        self.assertFalse(list((self.runs/NAMES[0]).glob('chunk_*')))

    def test_postcheck_failure_stops_next_native_but_keeps_analysis(self):
        self.env['MOCK_POST_FAIL'] = NAMES[0]
        self.assertNotEqual(self.run_driver().returncode, 0)
        self.assertEqual(self.events(), ['verify', 'native '+NAMES[0]+' 4', 'post '+NAMES[0], 'analyze'])


class ScientificWorkflowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(HERE)); cls.F = importlib.import_module('check_forcing')
        cls.tmp = tempfile.TemporaryDirectory(prefix='forcing_science_'); cls.root = Path(cls.tmp.name).resolve()
        cls.root_patch = patch.object(cls.F, 'ROOT', cls.root); cls.root_patch.start()
        (cls.root/'bin').mkdir()
        for name in (OLD, CAND):
            p = cls.root/'bin'/name; p.write_text('#!/bin/bash\nexit 99\n'); p.chmod(0o700)
        cls.candidate_md5 = cls.F.md5(cls.root/'bin'/CAND)
        real_digest = cls.F.binary_digest
        cls.binary_patch = patch.object(cls.F, 'binary_digest', side_effect=lambda p: cls.F.OLD_MD5 if p == cls.F.OLD_EXE else real_digest(p))
        cls.binary_patch.start()
        cls.runs = cls.root/'generated'
        cls.report, _, cls.manifest, cls.pin = cls.F.generate(cls.runs, 'bin/'+CAND, cls.candidate_md5)
        cls.original = {p.relative_to(cls.root).as_posix():p.read_bytes() for p in cls.root.rglob('*') if p.is_file()}

    @classmethod
    def tearDownClass(cls):
        cls.binary_patch.stop(); cls.root_patch.stop(); cls.tmp.cleanup()

    def tearDown(self):
        for p in sorted(self.root.rglob('*'), key=lambda x: len(x.parts), reverse=True):
            rel = p.relative_to(self.root).as_posix()
            if p.is_symlink() or (p.is_file() and rel not in self.original): p.unlink()
            elif p.is_dir() and not any(k.startswith(rel+'/') for k in self.original): p.rmdir()
        for name, data in self.original.items(): (self.root/name).write_bytes(data)

    def fake_outputs(self):
        f = self.F; np = f.np
        for name in NAMES:
            run = self.runs/name; cj = json.loads((run/'case.json').read_text())
            u = f.load_reference(run, cj, self.manifest, self.pin); g = f.G.Grid(16, 16, 16)
            m = f.F.ForcedMap(g, f.THETA, forcing_k=f.forcing_callback(g) if cj['driven'] else None, reg_on=cj['reg_on'])
            r = m.run(u, f.DT, 4)
            f.G.write_restart(str(run/'restart'), g, r['u'][0], tuple(r['u'][1:4]), tuple(r['u'][4:7]), tt=4*f.DT, tsc=4*f.DT)
            np.savetxt(run/'conservation.dat', r['cons'], fmt='%.17e')
            np.savetxt(run/'budget.dat', r['budget'][:, :cj['budget_columns']], fmt='%.17e')
            cfl = np.array([[i*f.DT, f.DT, cj['initial']['dt_adv'], 1., .1, 1., 1.] for i in range(4)])
            np.savetxt(run/'cfl.dat', cfl, fmt='%.17e')
            if cj['reg_on']:
                reg = np.array([[i*f.DT, f.DT, cj['initial']['dt_reg'], cj['initial']['nu_ratio'], .1, 0.] for i in range(4)])
                np.savetxt(run/'reg.dat', reg, fmt='%.17e')
            calls = 12 if cj['reg_on'] else 0; ratio = 1. if cj['reg_on'] else 0.
            (run/'calliope.out.std').write_text(' Reading force_parameters failed\n # of steps advanced 4\n'+
                f' SRMHD_COMP_ISOTH reg_stage_stats: reg_on={"T" if cj["reg_on"] else "F"} calls={calls} active_calls={calls} invalid_calls=0 max_nu_ratio={ratio:.17e}\n')
            (run/'exit_status').write_text('exit 0\n')
            (run/'calliope_run.in').write_bytes((run/'calliope.in').read_bytes())

    def test_static_matrix_reference_and_profile_identity(self):
        f = self.F; self.assertTrue(self.report['pass_'])
        self.assertEqual(len(f.read_manifest(self.manifest, self.pin)['input_snapshot']), 86)
        f.verify_inputs(self.runs, self.manifest, self.pin, fresh=True)
        self.assertEqual(f.case_names(), list(NAMES))
        for name in NAMES:
            c = json.loads((self.runs/name/'case.json').read_text())
            self.assertEqual(c['budget_columns'], (22 if c['reg_on'] else 20)+(5 if c['driven'] else 0))
            self.assertEqual(c['initial']['nu_ratio'] > 0, c['profile'] == 'active')

    def test_callback_modes_hermitian_initial_double_and_frequency(self):
        f = self.F; np = f.np; g = f.G.Grid(16, 16, 16); callback = f.forcing_callback(g)
        a, b = callback(0.), callback(f.DT)
        self.assertEqual(np.count_nonzero(a), 4)
        self.assertEqual(a[1, 1, 1, 0], 2*f.AMP*(1+1j)/(2*f.math.sqrt(2)))
        np.testing.assert_allclose(b[1, 1, 1, 0], a[1, 1, 1, 0]/2*np.exp(-1j*f.OMEGA*f.DT), rtol=1e-15)
        np.testing.assert_allclose(g.fft(g.ifft(a[1])), a[1], atol=1e-18)
        np.testing.assert_array_equal(f.F.project_transverse(g, a), a)

    def test_all_native_shaped_reference_fixtures_pass_including_both_pairs(self):
        self.fake_outputs(); result = self.F.analyze(self.runs, self.manifest, self.pin)
        self.assertTrue(result['pass_'], result)
        self.assertTrue(result['mpi_pair']['pass_']); self.assertFalse(result['mpi_pair']['nit_equality_required'])
        self.assertEqual(result['schema'], 'forcing-native-implementation-v2')
        self.assertTrue(result['mpi_pair']['same_restart_bytes'])
        self.assertEqual(result['mpi_pair']['policy']['version'], 'v2')
        self.assertTrue(all(x['pass_'] for x in result['off_pairs'].values()))
        self.assertTrue(all(x['native_status']['failure']['input_read_warnings'] for x in result['cases']))

    def test_mpi_budget_common_reference_sum_bounds(self):
        f = self.F; np = f.np; scale = 1.
        want = np.zeros((4, 25))
        cols = [2, 5, 6, 11, 12, 13, 14]
        want[:, cols] = 2.
        bound = 128*np.finfo(float).eps*scale/f.DT+1e-10*2.
        a, b = want.copy(), want.copy()
        a[:, cols] += .75*bound; b[:, cols] -= .75*bound
        f._budget_compare(a, want, scale, True)
        f._budget_compare(b, want, scale, True)
        with self.assertRaises(ValueError): f._budget_compare(b, a, scale, True)
        self.assertGreater(f._budget_pair_compare(a, b, want, scale), bound)
        # Exceeding the summed endpoint bound must fail (and necessarily also
        # exceeds at least one individual bound by the triangle inequality).
        over = want.copy(); over[:, cols] -= 1.5*bound
        # Isolate the direct sum-bound check from that necessary earlier gate.
        with patch.object(f, '_budget_compare', return_value=0.):
            with self.assertRaises(ValueError): f._budget_pair_compare(a, over, want, scale)
        # The pair alone would agree exactly, but both individual values fail.
        over = want.copy(); over[:, cols] += 1.5*bound
        with self.assertRaises(ValueError): f._budget_pair_compare(over, over, want, scale)
        # Force-rate bounds remain tighter than the general budget bounds:
        # each observation passes individually but their direct pair fails.
        a, b = want.copy(), want.copy()
        a[:, -1] = .75e-12; b[:, -1] = -.75e-12
        f._budget_compare(a, want, scale, True)
        f._budget_compare(b, want, scale, True)
        with self.assertRaises(ValueError): f._budget_pair_compare(a, b, want, scale)

    def test_off_byte_difference_is_rejected_even_below_float_tolerance(self):
        self.fake_outputs(); p = self.runs/NAMES[1]/'conservation.dat'; p.write_bytes(p.read_bytes()+b'\n')
        result = self.F.check_run(self.runs/NAMES[1], self.manifest, self.pin)
        self.assertFalse(result['pass_']); self.assertIn('bytewise', ' '.join(result['notes']))

    def test_force_budget_or_restart_corruption_fails(self):
        self.fake_outputs(); f = self.F; np = f.np; run = self.runs/NAMES[4]
        b = np.loadtxt(run/'budget.dat'); b[0, -4] += .01; np.savetxt(run/'budget.dat', b)
        self.assertFalse(f.check_run(run, self.manifest, self.pin)['pass_'])
        (run/'exit_status').write_text('incomplete\n')
        r = f.check_run(run, self.manifest, self.pin)
        self.assertFalse(r['pass_']); self.assertFalse(r['native_status']['complete'])

    def test_input_npy_pin_and_existing_outputs_are_protected(self):
        f = self.F
        with self.assertRaises(ValueError): f.verify_inputs(self.runs, self.manifest, '0'*64)
        p = self.runs/NAMES[0]/'nproc'; p.write_text('8\n')
        with self.assertRaises(ValueError): f.verify_inputs(self.runs, self.manifest, self.pin)
        with self.assertRaises(ValueError): f.generate(self.runs, 'bin/'+CAND, self.candidate_md5)
        out = self.root/'report.json'; f.write_json(out, {'pass_': False})
        with self.assertRaises(ValueError): f.write_json(out, {'pass_': True})
        self.assertFalse(json.loads(out.read_text())['pass_'])

    def test_reference_npy_tamper_and_old_postcheck_destination_rejected(self):
        f = self.F
        d = f.read_manifest(self.manifest, self.pin)
        p = self.manifest.parent/d['references']['quiet']['filename']
        raw = p.read_bytes(); p.write_bytes(raw[:-1]+bytes([raw[-1] ^ 1]))
        with self.assertRaises(ValueError): f.verify_inputs(self.runs, self.manifest, self.pin)
        p.write_bytes(raw)
        old = self.root/'preserved_old_case'; old.mkdir()
        with self.assertRaises(ValueError):
            f.main(['check', str(old), '--manifest', str(self.manifest), '--sha256', self.pin])
        self.assertFalse((old/'postcheck_forcing.json').exists())


if __name__ == '__main__':
    if '--stdlib-only' in sys.argv:
        suite = unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromTestCase(c) for c in (BoundaryTests, DriverTests))
        raise SystemExit(not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful())
    unittest.main(verbosity=2)
