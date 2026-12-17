#!/usr/bin/env python3
"""Portable metadata guards, compute-only analytic tables and real-copy tests.

No test submits a job or executes a solver. Missing real input authorities fail
instead of skipping. The analytic phase stops at the first failure, so clock
failure cannot be mistaken for execution of all six planned analytic tests.
"""
import argparse
import ast
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location('common_dt_candidate', HERE/'driven_common_dt.py')
C = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(C)
ARGS = None
CLOCK_EVIDENCE = None


class TempTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(dir=ARGS.work_dir)
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name).resolve(strict=True)


class StdlibTests(TempTests):
    def test_protocol_fixed_controls_and_independent_copies(self):
        p = C.protocol()
        self.assertEqual((C.NSTEPS, C.PER_TA, C.SOURCE_COUNT), (13312, 1664, 334))
        self.assertEqual(C.NAMES, ('cold_N64_chi0p01_8TA', 'cold_N128_chi0p01_8TA'))
        intervals = [('2_3TA', 2, 3), ('3_4TA', 3, 4), ('2_4TA', 2, 4), ('0_4TA', 0, 4),
                     ('4_5TA', 4, 5), ('5_6TA', 5, 6), ('6_7TA', 6, 7), ('7_8TA', 7, 8),
                     ('4_8TA', 4, 8), ('0_8TA', 0, 8)]
        self.assertEqual(p['windows'], [dict(name=n, start_step=a*1664, end_step=b*1664) for n, a, b in intervals])
        self.assertEqual(p['schema'], 'srmhd-driven-common-dt-protocol-v2')
        self.assertEqual(C.SCHEMA, 'srmhd-driven-common-dt-input-v2')
        self.assertEqual(C.RUNS.name, 'driven_dyadic_dt_20261210')
        self.assertEqual(p['clock']['significand_bits'], 39)
        self.assertEqual(p['clock']['integer_bound'], 'steps*mantissa_integer<2**53')
        self.assertIn('not applicable', p['prefix'])
        self.assertEqual(p['component_raw_records'], 26625)
        self.assertEqual((p['compiled_source_files'], p['runtime_source_files']), (327, 334))
        self.assertEqual(p['rates_one_based'], list(range(3, 19))+list(range(21, 28)))
        self.assertEqual(p['binary']['sha256'], 'a5673f2d3306611662d007411c636c6895e026e5ef5577495f1188bad64b994c')
        p['binary']['sha256'] = '0'*64; p['windows'].clear(); p['case_order'].clear()
        self.assertEqual(len(C.protocol()['windows']), 10)
        self.assertEqual(C.protocol()['binary'], C.BINARY)

    def test_runtime_source334_external_pin_and_tamper(self):
        sources = {}
        for i in range(334):
            p = self.root/('source%d'%i); p.write_bytes(b'committed source fixture\n')
            sources[p.name] = C.digest(p)
        path = self.root/'sources.json'; path.write_text(json.dumps(sources)); pin = C.digest(path)
        self.assertEqual(C.verify_sources(path, pin, self.root), sources)
        with self.assertRaises(ValueError): C.verify_sources(path, '0'*64, self.root)
        (self.root/'source31').write_bytes(b'tamper')
        with self.assertRaises(ValueError): C.verify_sources(path, pin, self.root)

    def test_pinned_metadata_and_exclusive_outputs(self):
        path = self.root/'authority.json'; C.write(path, dict(value=3))
        pin = C.digest(path); self.assertEqual(C.pinned(path, pin), dict(value=3))
        with self.assertRaises((ValueError, FileExistsError)): C.write(path, dict(value=4))
        path.write_text('{"value":4}')
        with self.assertRaises(ValueError): C.pinned(path, pin)

    def test_required_data_paths_reject_alias_and_traversal(self):
        data = self.root/'data'; data.mkdir(); (data/'field').write_bytes(b'fixture')
        (self.root/'alias').symlink_to(data, target_is_directory=True)
        for name in ('../field', '/field', 'data/../field', 'alias/field'):
            with self.subTest(name=name), self.assertRaises(ValueError): C.safe(self.root, name)

    def test_original_origins_are_explicit_and_keep_same_parent(self):
        mapping = {}
        for key, name in C.ORIGIN_NAMES.items():
            directory = self.root/name; directory.mkdir(); mapping[key] = str(directory)
        self.assertEqual(C.origins(mapping), {k: Path(v) for k, v in mapping.items()})
        with self.assertRaises(ValueError): C.origins({k: v for k, v in mapping.items() if k != 'compiled'})
        other = self.root/'other'; other.mkdir(); displaced = other/C.ORIGIN_NAMES['128']; displaced.mkdir()
        with self.assertRaises(ValueError): C.origins(dict(mapping, **{'128': str(displaced)}))
        alias = self.root/'alias'; alias.symlink_to(self.root/C.ORIGIN_NAMES['64'], target_is_directory=True)
        with self.assertRaises(ValueError): C.origins(dict(mapping, **{'64': str(alias)}))

    def test_compiled327_is_separate_from_runtime334_and_legacy_binary(self):
        build = dict(schema='srmhd-monitor-bmean-build-v1', pass_=True, commit=C.COMMIT,
                     source_files=327, source_manifest_sha256=C.COMPILED_PIN,
                     source_unchanged=True, dependencies_unchanged=True, binary=dict(C.BINARY))
        variants = [dict(build, pass_=False), dict(build, source_files=334),
                    dict(build, source_manifest_sha256='0'*64), dict(build, commit='0'*40),
                    dict(build, binary=dict(C.BINARY, path='bin/calliope_srmhd_driven_8dae206'))]
        for value in variants:
            with self.subTest(value=value), self.assertRaises(ValueError): C.binary_info(value, self.root)
        self.assertNotEqual(C.BUILD_PIN, C.COMPILED_PIN)
        self.assertNotEqual(C.COMPILED_RAW_PIN, C.COMPILED_PIN)

    def test_missing_allocation_rejects_before_numpy_import(self):
        before = {name for name in sys.modules if name == 'numpy' or name.startswith('numpy.')}
        with patch.dict(os.environ, {}, clear=True):
            with self.assertRaises(ValueError): C.science()
            with self.assertRaises(ValueError): C.clock_plan(1.)
        self.assertEqual(before, {name for name in sys.modules if name == 'numpy' or name.startswith('numpy.')})
        tree = ast.parse((HERE/'driven_common_dt.py').read_text())
        method = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == 'clock_plan')
        first = method.body[1] if isinstance(method.body[0], ast.Expr) and isinstance(method.body[0].value, ast.Constant) else method.body[0]
        self.assertIsInstance(first, ast.Expr)
        self.assertIsInstance(first.value, ast.Call)
        self.assertEqual(first.value.func.id, 'guard')

    def test_old_workflows_and_globals_are_not_rewritten(self):
        tree = ast.parse((HERE/'driven_common_dt.py').read_text())
        for node in tree.body:
            if isinstance(node, ast.Import): self.assertNotIn('numpy', [x.name for x in node.names])
            if isinstance(node, ast.ImportFrom): self.assertNotEqual(node.module, 'numpy')
        forbidden = {'generate', 'prepare', 'load_reference', 'read_manifest', 'verify_inputs', 'check_run', 'analyze'}
        for node in ast.walk(tree):
            self.assertNotIsInstance(node, (ast.Global, ast.Nonlocal))
            if isinstance(node, (ast.Assign, ast.AnnAssign, ast.AugAssign)):
                for target in node.targets if isinstance(node, ast.Assign) else [node.target]:
                    self.assertFalse(isinstance(target, ast.Attribute) and isinstance(target.value, ast.Name)
                                     and target.value.id in ('P', 'K', 'G', 'W'))
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and isinstance(node.func.value, ast.Name):
                if node.func.value.id in ('P', 'G', 'W'): self.assertNotIn(node.func.attr, forbidden)


class AnalyticTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.np, cls.P, cls.K, _, _ = C.science()

    def fixture(self):
        np = self.np; n = C.NSTEPS; dt = 1./2048
        cons = np.zeros((n+1, 27)); budget = np.zeros((n, 27)); reg = np.zeros((n, 6))
        cons[:, 0] = np.arange(n+1)*dt; cons[:, 1] = dt
        budget[:, 0] = np.arange(n)*dt; budget[:, 1] = dt
        reg[:, 0] = np.arange(n)*dt; reg[:, 1] = dt
        cons[:, 2] = 32.; cons[:, 7] = 100.; cons[:, 12] = 4.
        cons[:, 13] = 8.; cons[:, 14] = 64.; cons[:, 15] = 2.; cons[:, 16] = 8.
        cons[:, 17:21] = 1.; cons[:, 21] = 1.5; cons[:, 22] = .5
        # Large endpoint energies must never become RK rate integrals.
        budget[:, 18] = 1.e12; budget[:, 19] = -1.e12
        initial = [0.]*27; initial[12] = 4.
        # Distinct synthetic TA catches accidental copying of nominal labels
        # into actual time/TA fields; this is not the physical candidate dt.
        cj = dict(volume=8., B0=2., h=4., dt=dt, T_A=1., theta=1., initial=dict(M0=32., initial_cons=initial))
        return cons, budget, reg, cj

    def test_00_sequential_binary64_clock_13312(self):
        global CLOCK_EVIDENCE
        cases = [C.expected_case(N, self.P) for N in (64, 128)]
        self.assertEqual(cases[0]['dt'], cases[1]['dt'])
        def measure(dt):
            allowance = self.K.CLOCK*dt
            tt = 0.; maximum = 0.; first = None
            for step in range(C.NSTEPS+1):
                error = abs(tt-step*dt); maximum = max(maximum, error)
                if error > allowance and first is None: first = step
                if step < C.NSTEPS: tt += dt
            return dict(steps=C.NSTEPS, state_rows=C.NSTEPS+1, dt=dt, clock_coefficient=self.K.CLOCK,
                        original_allowance=allowance, max_abs_error=maximum,
                        final_abs_error=abs(tt-C.NSTEPS*dt), sequential_final_time=tt,
                        maximum_allowance_ratio=maximum/allowance, first_exceed_step=first,
                        within_original_gate=first is None, threshold_changed=False)
        original = measure(cases[0]['nominal_dt'])
        CLOCK_EVIDENCE = dict(nominal_negative_control=original, original_failure_reclassified=False)
        self.assertFalse(original['within_original_gate'], json.dumps(original, allow_nan=False))
        candidate = measure(cases[0]['dt'])
        CLOCK_EVIDENCE.update(candidate, clock_plan=cases[0]['clock_plan'],
                              scope='New quantized zero-origin fixed dt; original nominal failure remains a negative control.')
        self.assertTrue(candidate['within_original_gate'], json.dumps(CLOCK_EVIDENCE, allow_nan=False))
        self.assertEqual(candidate['max_abs_error'], 0.)
        self.assertEqual(cases[0]['clock_plan'], cases[1]['clock_plan'])
        self.assertEqual(cases[0]['clock_plan']['significand_bits'], 39)
        self.assertEqual(float.fromhex(cases[0]['clock_plan']['dt_hex']), cases[0]['dt'])
        self.assertGreater(cases[0]['dt'], 0.); self.assertLessEqual(cases[0]['dt'], cases[0]['nominal_dt'])
        self.assertLess(cases[0]['clock_plan']['bitproof']['max_product_integer'], 2**53)
        self.assertLess(abs(cases[0]['clock_plan']['relative_change']), 2.**-38)
        self.assertEqual(cases[0]['actual_t_end_TA'], cases[0]['t_end']/cases[0]['T_A'])
        # Namelist decimal output is a distinct read boundary from Python metadata.
        import re
        for case in cases:
            text = self.P.C.render(self.P.namelist(case))
            values = re.findall(r'^\s*dt\s*=\s*([^,\s]+)', text, re.M|re.I)
            self.assertEqual(len(values), 1)
            self.assertEqual(float(values[0].replace('D','e').replace('d','e')), case['dt'])
        for nominal, steps in ((0., C.NSTEPS), (-1., C.NSTEPS), (float('inf'), C.NSTEPS),
                               (float('nan'), C.NSTEPS), (sys.float_info.min/2, C.NSTEPS),
                               (cases[0]['nominal_dt'], 0), (cases[0]['nominal_dt'], True)):
            with self.subTest(nominal=nominal, steps=steps), self.assertRaises(ValueError): C.clock_plan(nominal, steps)

    def test_10_constant_signed_rates_and_excluded_endpoint_energies(self):
        cons, budget, reg, cj = self.fixture()
        for column in C.RATE_COLS: budget[:, column] = (column+1)/4.
        records = C.window_report(cons, budget, reg, cj)
        self.assertEqual(len(records), 10)
        for record in records:
            duration = (record['end_step']-record['start_step'])*cj['dt']
            self.assertEqual(record['actual_start_time'], cons[record['start_step'], 0])
            self.assertEqual(record['actual_end_time'], cons[record['end_step'], 0])
            self.assertEqual(record['actual_end_TA'], record['actual_end_time']/cj['T_A'])
            self.assertNotEqual(record['actual_end_TA'], record['nominal_end_TA'])
            signed = record['signed']; self.assertEqual(len(signed['rate_integrals']), 23)
            self.assertEqual(signed['rate_columns_one_based'], list(range(3, 19))+list(range(21, 28)))
            self.assertNotIn(19, signed['rate_columns_one_based']); self.assertNotIn(20, signed['rate_columns_one_based'])
            for column, actual in zip(C.RATE_COLS, signed['rate_integrals']): self.assertAlmostEqual(actual, (column+1)/4.*duration)
            for key, value in signed['mass'].items(): self.assertAlmostEqual(signed['mass_over_M0'][key], value/32.)
            for key, value in signed['energy'].items(): self.assertAlmostEqual(signed['energy_over_EdB0'][key], value/4.)
            self.assertEqual(record['stage1']['active_steps'], 0)

    def test_20_closed_trapezoid_rms_and_mean_of_sigma_ratio(self):
        np = self.np; cons, budget, reg, cj = self.fixture(); odd = np.arange(C.NSTEPS+1)%2 == 1
        cons[:, 12] = np.where(odd, 36., 4.)
        cons[:, 13] = np.where(odd, 16., 8.); cons[:, 14] = 32.
        cons[:, 15] = np.where(odd, 72., 8.); cons[:, 16] = np.where(odd, 128., 32.)
        reg[1::2, 3] = .5; reg[1::2, 4] = .25
        for record in C.window_report(cons, budget, reg, cj):
            state = record['state']; self.assertAlmostEqual(state['Aeff'], math.sqrt(1.25))
            self.assertAlmostEqual(state['veff'], math.sqrt(5.)); self.assertAlmostEqual(state['ueff'], math.sqrt(10.))
            self.assertNotAlmostEqual(state['veff'], 2.)  # mean amplitudes differ from RMS.
            self.assertAlmostEqual(state['sigma_b_mean'], .75); self.assertNotAlmostEqual(state['sigma_b_mean'], 2./3.)
            self.assertAlmostEqual(state['Ms'], 2*math.sqrt(5.))
            self.assertEqual(record['stage1']['active_steps'], record['stage1']['steps']//2)
            self.assertEqual((record['stage1']['max_nu_ratio'], record['stage1']['max_fraction']), (.5, .25))

    def test_30_linear_rate_half_open_boundaries(self):
        np = self.np; cons, budget, reg, cj = self.fixture()
        budget[:, 2] = 2.+np.arange(C.NSTEPS)/1024.
        for record in C.window_report(cons, budget, reg, cj):
            start, end = record['start_step'], record['end_step']; count = end-start
            expected = cj['dt']*(2*count+(start+end-1)*count/(2*1024.))
            self.assertAlmostEqual(record['signed']['mass']['actual_rate_integral'], expected)
            self.assertEqual(record['stage1']['steps'], count)

    def test_40_mass_energy_telescoping_and_no_RJD_double_count(self):
        np = self.np; cons, budget, reg, cj = self.fixture(); dt = cj['dt']
        budget[:, 2] = -.75; budget[:, 3] = 2.; budget[:, 4] = -3.; budget[:, 5] = .25; budget[:, 21] = .5
        budget[:, 6] = 1.25; budget[:, 8] = -2.; budget[:, 9] = 3.; budget[:, 10] = -.5
        budget[:, 11] = .75; budget[:, 20] = .25; budget[:, 22] = 7.; budget[:, 23] = 1.5
        cons[:, 2] = 32.-.75*np.arange(C.NSTEPS+1)*dt
        cons[:, 7] = 100.+1.25*np.arange(C.NSTEPS+1)*dt
        records = {r['name']: r for r in C.window_report(cons, budget, reg, cj)}
        for r in records.values():
            duration = r['duration']; mass = r['signed']['mass']; energy = r['signed']['energy']
            self.assertAlmostEqual(mass['change'], -.75*duration); self.assertEqual(mass['mass_telescoping_error'], 0.)
            self.assertAlmostEqual(mass['N_inclusive'], 2*duration); self.assertAlmostEqual(mass['direct_RJD'], .5*duration)
            self.assertAlmostEqual(mass['N_without_RJD'], 1.5*duration)
            self.assertAlmostEqual(mass['actual_rate_integral'], mass['hyper']+mass['N_inclusive']+mass['time_residual'])
            self.assertAlmostEqual(mass['N_without_RJD']+mass['direct_RJD'], mass['N_inclusive'])
            self.assertEqual(energy['energy_telescoping_error'], 0.)
            self.assertAlmostEqual(energy['pure_alias'], 1.25*duration)
            self.assertAlmostEqual(energy['force_work'], 1.5*duration); self.assertAlmostEqual(energy['force_direct'], 7*duration)
            self.assertAlmostEqual(energy['energy_change'], sum(energy[k] for k in ('heat', 'force_work', 'RJD', 'hyper', 'pure_alias', 'time_residual')))
        for group, key in (('mass', 'change'), ('mass', 'actual_rate_integral'), ('energy', 'energy_change')):
            part = records['0_4TA']['signed'][group][key]+records['4_8TA']['signed'][group][key]
            self.assertAlmostEqual(part, records['0_8TA']['signed'][group][key])

    def test_50_window_schema_finite_and_positive_normalizers(self):
        cons, budget, reg, cj = self.fixture()
        with self.assertRaises(ValueError): C.window_report(cons[:-1], budget, reg, cj)
        budget[1, 3] = self.np.nan
        with self.assertRaises(ValueError): C.window_report(cons, budget, reg, cj)
        budget[1, 3] = 0.; cons[1, 13] = 0.
        with self.assertRaises(ValueError): C.window_report(cons, budget, reg, cj)
        cons[1, 13] = 8.; cj['initial']['M0'] = 0.
        with self.assertRaises(ValueError): C.window_report(cons, budget, reg, cj)


class InputTests(TempTests):
    def copy_context(self):
        C.verify_inputs(ARGS.manifest, ARGS.sha256, ARGS.source_manifest, ARGS.source_sha256, fresh=True)
        sources = C.pinned(ARGS.source_manifest, ARGS.source_sha256); d = C.pinned(ARGS.manifest, ARGS.sha256)
        root = self.root/'copy'; root.mkdir()
        names = set(sources)|{str(C.RUNS.relative_to(C.ROOT))+'/'+name for name in d['input_snapshot']}
        names |= {str(C.REF.relative_to(C.ROOT))+'/'+name for name in ['manifest.json']+[r['filename'] for r in d['references'].values()]}
        names |= {'audit/source_sha256.json', d['binary']['path'], d['compiled_build_receipt'],
                  'audit/provenance/compiled_source_sha256.json', 'audit/provenance/compiled_transfer_manifest.json'}
        for name in sorted(names):
            source = C.safe(C.ROOT, name); target = root/name; target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, target); target.chmod(source.stat().st_mode & 0o777)
        return root, d

    def verify_copy(self, root, pin=None):
        manifest = root/C.REF.relative_to(C.ROOT)/'manifest.json'
        argv = [sys.executable, '-I', '-B', str(root/'tests/SRMHD_COMP_ISOTH/stages/driven_common_dt.py'), 'verify', '--fresh',
                '--manifest', str(manifest), '--sha256', pin or ARGS.sha256,
                '--source-manifest', str(root/'audit/source_sha256.json'), '--source-sha256', ARGS.source_sha256]
        return subprocess.run(argv, cwd=root, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=90)

    def test_real_copied_verifier_and_repin_tamper_rejection(self):
        root, d = self.copy_context(); result = self.verify_copy(root)
        self.assertEqual(result.returncode, 0, result.stdout.decode(errors='replace'))
        path = root/C.REF.relative_to(C.ROOT)/'manifest.json'; original = path.read_bytes()
        for key in ('compiled_source_manifest_sha256', 'donor_manifest_annotation', 'original_root_annotation', 'dyadic_clock'):
            changed = json.loads(original)
            if key == 'donor_manifest_annotation': changed['donors']['64']['manifest_sha256'] = '0'*64
            elif key == 'original_root_annotation': changed['original_roots']['128'] = str(root/'not_the_original')
            elif key == 'dyadic_clock': changed['cases'][C.NAMES[0]]['clock_plan']['mantissa_integer'] += 1
            else: changed[key] = '0'*64
            path.write_text(json.dumps(changed))
            with self.subTest(key=key): self.assertNotEqual(self.verify_copy(root, C.digest(path)).returncode, 0)
        path.write_bytes(original)
        exe = root/C.RUNS.relative_to(C.ROOT)/C.NAMES[0]/'exe'; original_exe = exe.read_bytes()
        exe.write_bytes(original_exe+b'tamper\n')
        self.assertNotEqual(self.verify_copy(root).returncode, 0)
        exe.write_bytes(original_exe)
        binary = root/d['binary']['path']
        with binary.open('r+b') as f:
            first = f.read(1); f.seek(0); f.write(bytes([first[0]^1]))
        self.assertNotEqual(self.verify_copy(root).returncode, 0)
        with binary.open('r+b') as f: f.write(first)
        source = root/'src/force_common.F90'; source.write_bytes(source.read_bytes()+b'\n! quarantine tamper\n')
        self.assertNotEqual(self.verify_copy(root).returncode, 0)

    def test_real_copy_sharedrunner_MPI_stub_and_qsub_tripwire(self):
        root, d = self.copy_context(); result = self.verify_copy(root)
        self.assertEqual(result.returncode, 0, result.stdout.decode(errors='replace'))
        helpers = self.root/'helpers'; helpers.mkdir(); events = self.root/'events.jsonl'; tripwire = self.root/'qsub_called'
        mpi = helpers/'mpirun_stub'
        mpi.write_text('#!'+sys.executable+'\nfrom pathlib import Path\nimport json,os,sys\n'
                       'with Path(os.environ["STUB_EVENTS"]).open("a") as f:f.write(json.dumps(dict(case=Path.cwd().name,args=sys.argv[1:]))+"\\n")\n')
        mpi.chmod(0o700)
        qsub = helpers/'qsub'; qsub.write_text('#!/bin/sh\n: > "$QSUB_TRIPWIRE"\nexit 99\n'); qsub.chmod(0o700)
        env = dict(os.environ)
        for name in ('CASES', 'CASEFILE', 'EXE', 'MPIRUN', 'RESUME_MANIFEST', 'JOB_DEADLINE'): env.pop(name, None)
        env.update(DRYRUN='1', MPIRUN=str(mpi), CASEFILE=str(root/C.RUNS.relative_to(C.ROOT)/C.CASEFILE),
                   EXE=d['binary']['path'], PAR='4', RESOURCE='cpu_4', H_RT='12:00:00', BUDGET='717', SINGLE_ATTEMPT='1',
                   STUB_EVENTS=str(events), QSUB_TRIPWIRE=str(tripwire), PATH=str(helpers)+os.pathsep+env.get('PATH', ''))
        result = subprocess.run(['bash', 'tests/SRMHD_COMP_ISOTH/stages/job-tsubame-cpu.sh'], cwd=root, env=env,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=90)
        self.assertEqual(result.returncode, 0, result.stdout.decode(errors='replace')); self.assertFalse(tripwire.exists())
        rows = [json.loads(line) for line in events.read_text().splitlines()]
        self.assertEqual([row['case'] for row in rows], list(C.NAMES))
        for row in rows:
            self.assertIn('--bind-to', row['args']); self.assertIn('core', row['args'])
            self.assertEqual(row['args'][row['args'].index('-n')+1], '4')


def main(argv=None):
    global ARGS
    parser = argparse.ArgumentParser(description=__doc__); modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument('--stdlib-only', action='store_true')
    modes.add_argument('--analytic-only', '--science-only', dest='analytic_only', action='store_true')
    modes.add_argument('--inputs-only', action='store_true')
    parser.add_argument('--work-dir', type=Path, required=True); parser.add_argument('--report', type=Path, required=True)
    for name in ('manifest', 'source-manifest'): parser.add_argument('--'+name, type=Path)
    for name in ('sha256', 'source-sha256'): parser.add_argument('--'+name)
    ARGS = parser.parse_args(argv)
    if not ARGS.stdlib_only: C.guard()
    if ARGS.inputs_only: C.need(all(getattr(ARGS, k) for k in ('manifest', 'sha256', 'source_manifest', 'source_sha256')), 'real fixed input authorities required; never skip')
    C.plain(ARGS.work_dir, file=False); C.need(not ARGS.work_dir.exists(), 'fresh test work directory required')
    ARGS.work_dir.mkdir(parents=True)
    tracked = {str(p): C.digest(p) for p in (HERE/'driven_common_dt.py', Path(__file__))}
    if ARGS.inputs_only:
        d = C.pinned(ARGS.manifest, ARGS.sha256); sources = C.pinned(ARGS.source_manifest, ARGS.source_sha256)
        paths = [C.safe(C.ROOT, n) for n in sources]+[C.safe(C.RUNS, n) for n in d['input_snapshot']]
        paths += [ARGS.manifest, ARGS.source_manifest, C.safe(C.ROOT, d['binary']['path']), C.safe(C.ROOT, d['compiled_build_receipt']),
                  C.ROOT/'audit/provenance/compiled_source_sha256.json', C.ROOT/'audit/provenance/compiled_transfer_manifest.json']
        paths += [C.safe(C.REF, r['filename']) for r in d['references'].values()]
        tracked.update({str(p): C.digest(p) for p in paths})
    cls, expected, phase = (StdlibTests, 8, 'stdlib') if ARGS.stdlib_only else ((AnalyticTests, 6, 'analytic') if ARGS.analytic_only else (InputTests, 2, 'inputs'))
    result = unittest.TextTestRunner(verbosity=2, failfast=bool(ARGS.analytic_only)).run(unittest.defaultTestLoader.loadTestsFromTestCase(cls))
    unchanged = all(C.digest(Path(p)) == h for p, h in tracked.items())
    passed = result.wasSuccessful() and result.testsRun == expected and not result.skipped and unchanged
    C.write(ARGS.report, dict(schema='srmhd-driven-common-dt-tests-v2', phase=phase, pass_=passed,
        tests=result.testsRun, expected_tests=expected, unexecuted_tests=max(0, expected-result.testsRun),
        skips=len(result.skipped), errors=len(result.errors), failures=len(result.failures), sources_unchanged=unchanged,
        sequential_clock=CLOCK_EVIDENCE, real_copy_verifier=bool(ARGS.inputs_only and passed),
        copy_sharedrunner_stub=bool(ARGS.inputs_only and passed), native_solver_runs=0, qsub_calls=0))
    return 0 if passed else 1


if __name__ == '__main__': raise SystemExit(main())
