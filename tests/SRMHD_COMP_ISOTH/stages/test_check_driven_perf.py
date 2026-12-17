#!/usr/bin/env python3
"""Driven-cost pilot workflow tests. Full scientific suite: TSUBAME only.

--stdlib-only runs AST-extracted path/hash guards and stub-only driver tests;
it never imports NumPy or the scientific workflow and never runs real MPI/qsub.
install_stubs(copyroot) leaves the real verifier in a copy intact.
"""
import ast
import hashlib
import importlib
import json
import math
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
CAND = 'calliope_srmhd_driven_8dae206'
NAMES = ('cold_N64_n10', 'cold_N64_n110', 'hot_N64_n10', 'hot_N64_n110',
         'cold_N32_n10', 'cold_N32_n110', 'hot_N32_n10', 'hot_N32_n110')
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
 *) exit 1 ;;
esac
[[ " $* " == *" -n $np "* ]] || exit 1
[[ "$(basename "${args[${#args[@]}-2]}")" == "$(basename "$(cat exe)")" ]] || exit 1
[ "${SINGLE_ATTEMPT:-}" = 1 ] || exit 1
[[ "${JOB_DEADLINE:-}" =~ ^[0-9]+$ ]] || exit 1
name=$(basename "$PWD");echo "native $name $np" >> "$EVENT_TRACE"
[ "${MOCK_NATIVE_FAIL:-}" != "$name" ] || exit 7
mkdir -p restart
if [ "${MOCK_INCOMPLETE:-}" = "$name" ]; then
  printf '# t\n0.0002 0.0002\n' > restart/time.dat;echo 'Wall time has exceeded';exit 0
fi
steps=${name##*_n}
printf '# t\n1.0 1.0\n' > restart/time.dat
echo " # of steps advanced $steps"
'''
CHECKER_STUB = r'''#!/bin/bash
set -eu
args=("$@")
[[ "${args[${#args[@]}-1]}" == "$REF_SHA256" ]] || exit 1
if [ "$1" = check ]; then
 name=$(basename "$2");echo "post $name" >> "$EVENT_TRACE"
 [ "${MOCK_POST_FAIL:-}" != "$name" ] || exit 1
else
 [[ "$1" = analyze ]] || exit 1;echo 'analyze' >> "$EVENT_TRACE"
fi
'''


def install_stubs(root):
    root = Path(root); (root/REL).mkdir(parents=True, exist_ok=True)
    for name in ('job-driven-perf.sh', 'job-tsubame-cpu.sh'):
        shutil.copyfile(HERE/name, root/REL/name)
    for name, body in (('mpi-stub', MPI_STUB), ('checker-stub', CHECKER_STUB)):
        p = root/name; p.write_text(body); p.chmod(0o700)
    tools = root/'stub-tools'; tools.mkdir(exist_ok=True)
    q = tools/'qsub'; q.write_text('#!/bin/bash\nprintf "%s\\n" "$*" > "$QSUB_TRACE"\n'); q.chmod(0o700)
    return dict(DRYRUN='1', MPIRUN=str(root/'mpi-stub'), DRYRUN_CHECKER=str(root/'checker-stub'),
                EVENT_TRACE=str(root/'events.trace'), QSUB_TRACE=str(root/'qsub.trace'),
                RESOURCE='cpu_4', PAR='4', H_RT='0:15:00', BUDGET='12',
                PATH=str(tools)+':'+os.environ.get('PATH', ''))


class DriverTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='driven_perf_driver_'); self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name).resolve(); self.env = dict(os.environ)
        for k in ('JOB_ID', 'JOB_DEADLINE', 'RESUME_MANIFEST', 'RESUME_SHA256', 'CASES',
                  'MOCK_VERIFY_FAIL', 'MOCK_NATIVE_FAIL', 'MOCK_INCOMPLETE', 'MOCK_POST_FAIL'):
            self.env.pop(k, None)
        self.env.update(install_stubs(self.root)); self.env['PY'] = sys.executable
        (self.root/REL/'gen_driven_perf.py').write_text(VERIFIER_STUB)
        (self.root/REL/'check_driven_perf.py').write_text('# stub checker path only\n')
        (self.root/'bin').mkdir()
        for name in (CAND,):
            p = self.root/'bin'/name; p.write_text('#!/bin/bash\nexit 99\n'); p.chmod(0o700)
        self.runs = self.root/'runs'; self.runs.mkdir()
        for i, name in enumerate(NAMES):
            p = self.runs/name; (p/'ic').mkdir(parents=True)
            (p/'ic/time.dat').write_text('# t\n0 0\n'); (p/'case.json').write_text('{}\n')
            (p/'calliope.in').write_text(f"&time_parameters\n dt=1d-4\n nstep={name.rsplit('_n', 1)[1]}\n max_wall_time=1d0\n/\n&init_parameters\n init_type='restart'\n/\n")
            (p/'nproc').write_text('4\n')
            (p/'exe').write_text('bin/'+CAND+'\n')
        self.casefile = self.runs/'cases_driven_perf.txt'
        self.casefile.write_text(''.join('runs/'+n+'\n' for n in NAMES))
        self.manifest = self.root/'reference.json'; self.manifest.write_text('{}\n')
        self.env.update(CASEFILE=str(self.casefile), REF_MANIFEST=str(self.manifest),
                        REF_SHA256=hashlib.sha256(self.manifest.read_bytes()).hexdigest())

    def run_driver(self):
        return subprocess.run(['bash', str(REL/'job-driven-perf.sh')], cwd=self.root, env=self.env,
                              text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30)

    def events(self):
        p = self.root/'events.trace'; return p.read_text().splitlines() if p.exists() else []

    def test_all_eight_are_fixed_np4_and_final_analysis_runs(self):
        r = self.run_driver(); self.assertEqual(r.returncode, 0, r.stdout)
        wanted = ['verify']+[x for i, n in enumerate(NAMES) for x in ('native '+n+' 4', 'post '+n)]+['analyze']
        self.assertEqual(self.events(), wanted)
        self.assertFalse((self.root/'qsub.trace').exists())

    def test_submission_uses_only_qsub_stub_and_propagates_pins(self):
        self.env.pop('DRYRUN'); self.env.pop('DRYRUN_CHECKER'); self.env.pop('MPIRUN')
        r = self.run_driver(); self.assertEqual(r.returncode, 0, r.stdout)
        self.assertEqual(self.events(), ['verify'])
        args = (self.root/'qsub.trace').read_text()
        for s in ('-l cpu_4=1', '-l h_rt=0:15:00', 'REF_SHA256='+self.env['REF_SHA256'], 'BUDGET=12'):
            self.assertIn(s, args)

    def test_bad_pin_verifier_and_resource_never_start(self):
        for k, value in (('REF_SHA256', 'f'*64), ('MOCK_VERIFY_FAIL', '1'), ('PAR', '8'), ('H_RT', '0:10:00'), ('BUDGET', '13'), ('JOB_DEADLINE', '1')):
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



class BoundaryTests(unittest.TestCase):
    def setUp(self):
        tree = ast.parse((HERE/'check_driven_perf.py').read_text())
        names = {'timer_check', 'write_json', 'safe'}
        funcs = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in names]
        self.ns = dict(Path=Path, json=json, math=math, RE_SOLVE=re.compile(
            r'^\s+step \(solve\)\s+(\S+)\s+(\S+)\s+\S+\s*%', re.M),
            RANK_HEADER='timers [s] (min, max over ranks; % of max step)',
            ST=type('ST', (), {'RE_STEPS': re.compile(r'# of steps advanced\s+(\d+)')}))
        exec(compile(ast.Module(body=funcs, type_ignores=[]), '<perf-stdlib>', 'exec'), self.ns)

    def test_rankmax_timer_and_missing_proc0_duplicate_nonfinite_rejected(self):
        text = 'timers [s] (min, max over ranks; % of max step)\n   step (solve) 1.0 2.0 100.0 %\n # of steps advanced 10\n'
        self.assertEqual(self.ns['timer_check'](text, 10)['solve_s'], 2.)
        for bad in (text.replace('min, max over ranks; % of max step', 'proc0'),
                    text+text, text.replace('1.0 2.0', '1.0 NaN'), text.replace('advanced 10', 'advanced 9')):
            self.assertFalse(self.ns['timer_check'](bad, 10)['available'])

    def test_output_and_artifact_alias_protection(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve(); p = root/'report.json'
            self.ns['write_json'](p, dict(pass_=False))
            with self.assertRaises(ValueError): self.ns['write_json'](p, dict(pass_=True))
            self.assertFalse(json.loads(p.read_text())['pass_'])
            alias = root/'alias'; alias.symlink_to(p)
            with self.assertRaises(ValueError): self.ns['safe'](root, 'alias')
            with self.assertRaises(ValueError): self.ns['safe'](root, '../report.json')


class ScientificWorkflowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(HERE)); cls.X = importlib.import_module('check_driven_perf'); q = cls.X.Q
        sources = q._sources()
        cls.source_patch = patch.object(q, '_sources', return_value=sources); cls.source_patch.start()
        cls.tmp = tempfile.TemporaryDirectory(prefix='driven_perf_science_'); cls.root = Path(cls.tmp.name).resolve()
        cls.root_patch = patch.object(q, 'ROOT', cls.root); cls.root_patch.start()
        (cls.root/'bin').mkdir(); exe = cls.root/q.EXE; exe.write_text('#!/bin/bash\nexit 99\n'); exe.chmod(0o700)
        cls.binary_patch = patch.object(q, 'binary_digest', return_value=q.EXE_MD5); cls.binary_patch.start()
        cls.runs = cls.root/'fresh'; _, _, cls.manifest, cls.pin = q.generate(cls.runs)
        cls.original = {p.relative_to(cls.root).as_posix():p.read_bytes() for p in cls.root.rglob('*') if p.is_file()}

    @classmethod
    def tearDownClass(cls):
        cls.binary_patch.stop(); cls.root_patch.stop(); cls.source_patch.stop(); cls.tmp.cleanup()

    def tearDown(self):
        for p in sorted(self.root.rglob('*'), key=lambda x: len(x.parts), reverse=True):
            rel = p.relative_to(self.root).as_posix()
            if p.is_symlink() or (p.is_file() and rel not in self.original): p.unlink()
            elif p.is_dir() and not any(k.startswith(rel+'/') for k in self.original): p.rmdir()
        for name, data in self.original.items(): (self.root/name).write_bytes(data)

    def fake_outputs(self):
        x = self.X; q = x.Q; np = x.np
        for name in NAMES:
            run = self.runs/name; cj = json.loads((run/'case.json').read_text())
            n, dt, N = cj['nstep'], cj['dt'], cj['N']
            u = q.load_reference(run, cj, self.manifest, self.pin); g = q.G.Grid(N, N, N)
            m = q.S3.Map(g, cj['theta']); u = m.filter_state(u); mo = m.monitors(m.prim(u))
            cons = np.asarray([m.cons_row(i*dt, dt, mo, mo['M']) for i in range(n+1)])
            budget = np.zeros((n, 27)); budget[:, 0] = np.arange(n)*dt; budget[:, 1] = dt
            cfl = np.asarray([[i*dt, dt, cj['dt_adv'], 1., 0., 1., 1.] for i in range(n)])
            reg = np.asarray([[i*dt, dt, cj['dt_reg'], 0., 0., 0.] for i in range(n)])
            for file, a in (('conservation.dat', cons), ('budget.dat', budget), ('cfl.dat', cfl), ('reg.dat', reg)):
                np.savetxt(run/file, a, fmt='%.17e')
            q.G.write_restart(str(run/'restart'), g, u[0], tuple(u[1:4]), tuple(u[4:]), tt=n*dt, tsc=n*dt)
            timer = 1. if n == 10 else 3.
            (run/'calliope.out.std').write_text(' Reading force_parameters failed\n forcing: nk_stir = 25 modes per field, stir_seed = 314159\n # of steps advanced '+str(n)+'\n'+
                f' SRMHD_COMP_ISOTH reg_stage_stats: reg_on=T calls={3*n} active_calls=0 invalid_calls=0 max_nu_ratio=0.0\n'+
                f' SRMHD_COMP_ISOTH {x.RANK_HEADER}\n   step (solve) {timer} {timer} 100.0 %\n')
            (run/'exit_status').write_text('exit 0\n'); (run/'calliope_run.in').write_bytes((run/'calliope.in').read_bytes())

    def test_all_operational_gates_prefix_and_rankmax_cost(self):
        self.fake_outputs(); result = self.X.analyze(self.runs, self.manifest, self.pin)
        self.assertTrue(result['pass_'], result); self.assertEqual(result['performance_pairs_available'], 4)
        self.assertEqual(result['scientific_verdict'], 'not_assessed')
        self.assertTrue(all(p['performance']['seconds_per_step'] == .02 for p in result['pairs']))
        self.assertTrue(all(p['numerical_row_bytes_equal'] for p in result['pairs']))

    def test_prefix_numerical_bytes_rejected_even_if_float_equal(self):
        self.fake_outputs(); a, b = [self.runs/n for n in NAMES[:2]]
        self.assertTrue(self.X.check_run(b, self.manifest, self.pin)['prefix_pair']['pass_'])
        p = b/'budget.dat'; raw = p.read_bytes(); p.write_bytes(raw.replace(b'0.00000000000000000e+00', b'0.00000000000000001e-99', 1))
        with self.assertRaises(ValueError): self.X.prefix_pair(a, b)
        result = self.X.check_run(b, self.manifest, self.pin)
        self.assertFalse(result['pass_']); self.assertIn('prefix differs', ' '.join(result['notes']))
        p.write_bytes(raw+b'# extra header ignored\n'); self.assertTrue(self.X.prefix_pair(a, b)['pass_'])

    def test_schema_clock_cfl_and_stage_count_corruption_rejected(self):
        self.fake_outputs(); x = self.X; run = self.runs/NAMES[0]
        file = run/'budget.dat'; raw = file.read_bytes()
        x.np.savetxt(file, x.np.loadtxt(file)[:, :26])
        self.assertFalse(x.check_run(run, self.manifest, self.pin)['pass_']); file.write_bytes(raw)
        for name, col, value in (('budget.dat', 0, 999.), ('cfl.dat', 2, 0.), ('reg.dat', 3, 1.1)):
            p = run/name; old = p.read_bytes(); a = x.np.loadtxt(p); a[0, col] = value; x.np.savetxt(p, a)
            self.assertFalse(x.check_run(run, self.manifest, self.pin)['pass_']); p.write_bytes(old)
        p = run/'calliope.out.std'; p.write_text(p.read_text().replace('calls=30', 'calls=29'))
        self.assertFalse(x.check_run(run, self.manifest, self.pin)['pass_'])

    def test_final_state_clock_consistency_and_nonfinite_rejected(self):
        self.fake_outputs(); x = self.X; run = self.runs/NAMES[0]
        p = run/'restart/time.dat'; old = p.read_bytes(); p.write_text('# t\n0 0\n')
        self.assertFalse(x.check_run(run, self.manifest, self.pin)['pass_']); p.write_bytes(old)
        p = run/'conservation.dat'; a = x.np.loadtxt(p); a[-1, 7] += 1.; x.np.savetxt(p, a)
        self.assertFalse(x.check_run(run, self.manifest, self.pin)['pass_'])
        a[-1, 7] = float('nan'); x.np.savetxt(p, a)
        self.assertFalse(x.check_run(run, self.manifest, self.pin)['pass_'])

    def test_partial_summary_and_nonpositive_cost_unavailable(self):
        self.fake_outputs(); run = self.runs/NAMES[1]; p = run/'calliope.out.std'
        p.write_text(p.read_text().replace('3.0 3.0', '1.0 1.0'))
        result = self.X.analyze(self.runs, self.manifest, self.pin)
        self.assertTrue(result['pass_']); self.assertFalse(result['pairs'][0]['performance']['available'])
        (run/'exit_status').write_text('incomplete\n')
        result = self.X.analyze(self.runs, self.manifest, self.pin)
        self.assertFalse(result['pass_']); self.assertFalse(result['pairs'][0]['performance']['available'])

    def test_finite_endpoint_values_cannot_overflow_a_passing_report(self):
        self.fake_outputs(); x = self.X; run = self.runs/NAMES[0]
        p = run/'budget.dat'; a = x.np.loadtxt(p)
        a[0, 18] = -1.6e308; a[-1, 19] = 1.6e308
        x.np.savetxt(p, a, fmt='%.17e')
        with x.np.errstate(over='ignore', invalid='ignore'):
            result = x.check_run(run, self.manifest, self.pin)
        self.assertFalse(result['pass_']); self.assertIn('ValueError', ' '.join(result['notes']))
        json.dumps(result, allow_nan=False)

    def test_input_source_binary_and_external_pin_protect_postcheck(self):
        self.fake_outputs(); x = self.X; run = self.runs/NAMES[0]
        self.assertFalse(x.check_run(run, self.manifest, '0'*64)['pass_'])
        with patch.object(x.Q, 'binary_digest', return_value='0'*32):
            self.assertFalse(x.check_run(run, self.manifest, self.pin)['pass_'])
        with patch.object(x.Q, '_sources', return_value={}):
            self.assertFalse(x.check_run(run, self.manifest, self.pin)['pass_'])
        p = run/'nproc'; p.write_text('1\n')
        self.assertFalse(x.check_run(run, self.manifest, self.pin)['pass_'])
        with self.assertRaises(ValueError):
            x.main(['check', str(run), '--manifest', str(self.manifest), '--sha256', self.pin])
        self.assertFalse((run/x.POSTCHECK).exists())

    def test_signed_budget_is_reporting_only_and_outputs_exclusive(self):
        self.fake_outputs(); x = self.X; run = self.runs/NAMES[0]
        p = run/'budget.dat'; a = x.np.loadtxt(p); a[:, 9] = -2.; a[:, 20] = -.5; a[:, 23] = .25; x.np.savetxt(p, a)
        result = x.check_run(run, self.manifest, self.pin); self.assertTrue(result['pass_'], result)
        self.assertEqual(result['signed_budget']['column_numbers_one_based'], list(range(3, 19))+list(range(21, 28)))
        self.assertEqual(len(result['signed_budget']['signed_integral_by_column']), 23)
        self.assertAlmostEqual(result['signed_budget']['pure_residual_integral'], -1.75*10*json.loads((run/'case.json').read_text())['dt'])
        dest = run/x.POSTCHECK; x.write_json(dest, result)
        with self.assertRaises(ValueError): x.write_json(dest, result)
        old = self.root/'old_case'; old.mkdir()
        with self.assertRaises(ValueError): x.main(['check', str(old), '--manifest', str(self.manifest), '--sha256', self.pin])
        self.assertFalse((old/x.POSTCHECK).exists())


if __name__ == '__main__':
    if '--stdlib-only' in sys.argv:
        suite = unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromTestCase(c) for c in (BoundaryTests, DriverTests))
        raise SystemExit(not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful())
    unittest.main(verbosity=2)
