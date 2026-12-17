#!/usr/bin/env python3
"""Metadata tests locally; scientific and real-copy tests inside an allocation."""
import argparse
import ast
import copy
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import types
import unittest
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location('extend16_n128_candidate', HERE/'driven_extend16_n128.py')
Q = importlib.util.module_from_spec(SPEC); SPEC.loader.exec_module(Q)
ARGS = None


def old_fixture():
    """Frozen scalar metadata fixture, not an initial-state or clock simulation."""
    clock = dict(steps=13312, dt=Q.DT, dt_hex='0x1.038a0372d4000p-8', mantissa_integer=278678002869,
        exponent=-46, significand_bits=39, t_end=52.71888275888341, nominal_t_end=52.71888275890113,
        bitproof=dict(max_product_integer=3709761574192128, integer_limit_exclusive=9007199254740992))
    return dict(case=Q.OLD_CASE, N=128, nstep=13312, dt=Q.DT, clock_plan=clock, theta=.01, sigma0=10., A=.1,
        forcing=dict(chi=.01, stir_seed=314159), nproc=4, actual_t_end_TA=7.999999999997311,
        calliope_in_md5='old-only', initial=dict(initial_cons=[0., Q.DT]), ic_md5=dict(field='unchanged'))


def metadata_namelist_renderer():
    """Only pinned metadata AST, never import the NumPy-bearing P module."""
    origin = Q.ROOT if (HERE/'gen_driven_perf.py').exists() else Q.ORIGIN
    stages = origin/'tests/SRMHD_COMP_ISOTH/stages'
    pins = {'gen_driven_perf.py': '001fb339c213a073c69f5d65c833aa385c5506dae8912cdbcd7566a218d8b392',
            'srmhd_case.py': '93ccc12ea7aac30dcf796c43f77d1bb24ed54d7e89e37e9f36a9f7a1564ba52f'}
    for name, pin in pins.items(): Q.need(Q.digest(stages/name) == pin, 'pinned metadata renderer source differs')
    nodes = []
    for node in ast.parse((stages/'srmhd_case.py').read_text()).body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id in ('DEFAULTS', 'ALIAS', 'IC_NML') for t in node.targets): nodes.append(node)
        elif isinstance(node, ast.FunctionDef) and node.name in ('fmt', 'render', 'make_nml'): nodes.append(node)
    namespace = dict(copy=copy)
    exec(compile(ast.Module(body=nodes, type_ignores=[]), '<pinned-stdlib-renderer-AST>', 'exec'), namespace)
    C = types.SimpleNamespace(**{key: namespace[key] for key in ('fmt', 'render', 'make_nml')})
    node = next(n for n in ast.parse((stages/'gen_driven_perf.py').read_text()).body if isinstance(n, ast.FunctionDef) and n.name == 'namelist')
    namespace = dict(C=C, copy=copy)
    exec(compile(ast.Module(body=[node], type_ignores=[]), '<pinned-P-metadata-AST>', 'exec'), namespace)
    return C, namespace['namelist']


class TempTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(dir=ARGS.work_dir); self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name).resolve()


class StdlibTests(TempTests):
    def test_preserved_clock_actual_integer_bound_without_requantization(self):
        old = old_fixture()['clock_plan']; snapshot = copy.deepcopy(old); new = Q.preserved_clock(old)
        self.assertEqual(old, snapshot); self.assertEqual((new['dt'], new['mantissa_integer'], new['exponent']), (Q.DT, 278678002869, -46))
        self.assertEqual(new['steps'], 26624); self.assertFalse(new['requantized'])
        self.assertEqual(new['significand_bits'], 39)
        self.assertEqual(new['bitproof']['max_product_integer'], 26624*278678002869)
        self.assertLess(new['bitproof']['max_product_integer'], 2**53)
        for bad in (dict(old, dt=.004), dict(old, mantissa_integer=278678002868), dict(old, steps=26624)):
            with self.assertRaises(ValueError): Q.preserved_clock(bad)
        with self.assertRaises(ValueError): Q.preserved_clock(old, nstep=13312)

    def test_derivation_preserves_physical_metadata_and_old_annotation(self):
        old = old_fixture(); frozen = copy.deepcopy(old); new = Q.derive_case(old)
        self.assertEqual(old, frozen); self.assertEqual(new['nstep'], 26624); self.assertEqual(new['case'], Q.CASE)
        self.assertEqual(new['N'], 128); self.assertEqual(Q.protocol()['N'], 128)
        for key in ('theta', 'sigma0', 'A', 'forcing', 'dt', 'initial', 'ic_md5'): self.assertEqual(new[key], old[key])
        self.assertNotIn('calliope_in_md5', new); self.assertEqual(new['nominal_t_end_TA'], 16)
        # Reproduce the actual failed serialize/load/render path without science.
        C, namelist = metadata_namelist_renderer()
        old.update(mpi=dict(dim_decomp=1, dims=[2, 2]), hyper=dict(nu_h=1., eta_h=1., lmd_h=1.),
            rec_tol=1.e-14, rec_maxit=100, s_abort=100.,
            reg=dict(reg_on=True, reg_C2=.5, cfl_reg=2., reg_stage_stats=True))
        old['forcing'].update(fields=['mx', 'my'], amplitude=.01736000370465887,
            kmin=[0., 0., 1.], kmax=[2., 2., 1.], frequency=[0., -.4767312946227962])
        canonical = Q.derive_case(old); original = C.render(namelist(canonical))
        input_path = self.root/'calliope.in'; input_path.write_text(original)
        tree = ast.parse((HERE/'driven_extend16_n128.py').read_text())
        verify = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == '_verify_new')
        call = next(n for n in ast.walk(verify) if isinstance(n, ast.Call) and isinstance(n.func, ast.Name)
                    and n.func.id == 'need' and len(n.args) == 2 and isinstance(n.args[1], ast.Constant)
                    and n.args[1].value == 'physical input differs beyond nstep')
        predicate = compile(ast.Expression(body=call.args[0]), '<actual-strict-input-guard>', 'eval')
        oldnml = namelist(old); oldnml['time_parameters']['nstep'] = Q.NSTEPS
        def accepts(case):
            return eval(predicate, dict(newnml=namelist(case), oldnml=oldnml, safe=Q.safe,
                run=self.root, P=types.SimpleNamespace(C=C)))
        sorted_roundtrip = json.loads(json.dumps(canonical, sort_keys=True))
        self.assertEqual(namelist(sorted_roundtrip), oldnml)  # semantic equality passes in the old bug.
        self.assertFalse(accepts(sorted_roundtrip))  # only reg line ordering changed.
        metadata = self.root/'roundtrip_case.json'; Q.write_json(metadata, canonical)
        roundtrip = json.loads(metadata.read_text())
        self.assertEqual(list(roundtrip['reg']), list(canonical['reg']))
        self.assertTrue(accepts(roundtrip)); self.assertEqual(C.render(namelist(roundtrip)), original)
        self.assertEqual(original.replace('  nstep = 26624', '  nstep = 13312'), C.render(namelist(old)))
        self.assertFalse(accepts(dict(roundtrip, theta=.2)))
        input_path.write_text(original.replace('  reg_C2 = 0.5d0', '  reg_C2 = 0.25d0'))
        self.assertFalse(accepts(roundtrip)); input_path.write_text(original)
        for key, value in (('N', 64), ('nproc', 8), ('dt', .004), ('theta', .1)):
            with self.assertRaises(ValueError): Q.derive_case(dict(old, **{key: value}))

    def test_windows_are_explicit_first8_and_new16_contract(self):
        wins = Q.windows(); self.assertEqual(len(wins), 22)
        self.assertEqual([w['name'] for w in wins[:10]], ['2_3TA', '3_4TA', '2_4TA', '0_4TA', '4_5TA', '5_6TA', '6_7TA', '7_8TA', '4_8TA', '0_8TA'])
        self.assertEqual([w['name'] for w in wins[10:18]], ['%d_%dTA' % (i, i+1) for i in range(8, 16)])
        self.assertEqual(wins[-1], dict(name='0_16TA', start_step=0, end_step=26624))
        self.assertEqual(Q.protocol()['rates_one_based'], list(range(3, 19))+list(range(21, 28)))
        wins.clear(); self.assertEqual(len(Q.windows()), 22)

    def test_six_source_paths_external_pin_and_real_tamper(self):
        sources = {}
        for name in Q.SOURCE_PATHS:
            p = self.root/name; p.parent.mkdir(parents=True, exist_ok=True); p.write_text('source fixture')
            sources[name] = Q.digest(p)
        manifest = self.root/'source.json'; Q.write_json(manifest, sources); pin = Q.digest(manifest)
        self.assertEqual(Q.verify_sources(manifest, pin, root=self.root), sources)
        with self.assertRaises(ValueError): Q.source_contract(dict(sources, README='a'*64))
        with self.assertRaises(ValueError): Q.verify_sources(manifest, '0'*64, root=self.root)
        (self.root/Q.SOURCE_PATHS[0]).write_text('tamper')
        with self.assertRaises(ValueError): Q.verify_sources(manifest, pin, root=self.root)

    def test_paths_finite_exclusive_classification_and_partial(self):
        p = self.root/'result.json'; Q.write_json(p, Q.partial_record()); before = p.read_bytes()
        with self.assertRaises(ValueError): Q.write_json(p, Q.partial_record())
        self.assertEqual(p.read_bytes(), before)
        with self.assertRaises(ValueError): Q.write_json(self.root/'bad.json', dict(x=float('nan')))
        self.assertFalse((self.root/'bad.json').exists())
        with self.assertRaises(ValueError): Q.write_json(self.root/'bad.json', dict(schema=Q.SCHEMA, classification='accuracy', scientific_verdict='pass'))
        (self.root/'alias').symlink_to(p)
        for rel in ('../result.json', '/result.json', '.', 'alias', 'a\\b'):
            with self.assertRaises(ValueError): Q.safe(self.root, rel)
        ic = self.root/'ic'; ic.mkdir()
        for name in ('field', 'time'): (ic/(name+'.dat')).write_bytes(b'fixture')
        Q.exact_ic(self.root, ('field', 'time'))
        extra = ic/'extra.dat'; extra.write_bytes(b'unapproved')
        with self.assertRaises(ValueError): Q.exact_ic(self.root, ('field', 'time'))
        extra.unlink(); (ic/'field.dat').unlink(); (ic/'field.dat').symlink_to(p)
        with self.assertRaises(ValueError): Q.exact_ic(self.root, ('field', 'time'))
        self.assertIsNone(Q.partial_record()['windows']); self.assertIsNone(Q.partial_record()['prefix'])

    def test_prefix_includes_old_terminal_and_rejects_numeric_byte_change(self):
        old, new = self.root/'old', self.root/'new'; old.mkdir(); new.mkdir()
        for name in ('conservation.dat', 'budget.dat', 'cfl.dat', 'reg.dat'):
            extra = name == 'conservation.dat'; a = b'0 1\n'*(Q.OLD_STEPS+extra)
            (old/name).write_bytes(b'# old header\n'+a)
            (new/name).write_bytes(b'# independent header\n'+a+b'2 3\n'*(Q.NSTEPS-Q.OLD_STEPS))
        self.assertTrue(Q.prefix_rows(old, new)['old_terminal_row_included'])
        p = new/'conservation.dat'; raw = p.read_bytes(); line = raw.splitlines(keepends=True)
        line[Q.OLD_STEPS+1] = b'0 2\n'; p.write_bytes(b''.join(line))
        with self.assertRaises(ValueError): Q.prefix_rows(old, new)
        p.write_bytes(raw); (new/'budget.dat').write_bytes((new/'budget.dat').read_bytes()[:-4])
        with self.assertRaises(ValueError): Q.prefix_rows(old, new)

    def test_compute_guard_precedes_old_import_and_science(self):
        before = {k for k in sys.modules if k == 'numpy' or k.startswith('numpy.')}
        with patch.dict(os.environ, {}, clear=True):
            with self.assertRaises(ValueError): Q.old_modules()
            with self.assertRaises(ValueError): Q.main(['prepare', '--extension-manifest', str(self.root/'missing'), '--extension-sha256', '0'*64])
        self.assertEqual(before, {k for k in sys.modules if k == 'numpy' or k.startswith('numpy.')})
        tree = ast.parse((HERE/'driven_extend16_n128.py').read_text()); fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == 'old_modules')
        self.assertEqual(fn.body[0].value.func.id, 'guard')

    def test_old_globals_and_generic_quantizer_are_never_rewritten(self):
        tree = ast.parse((HERE/'driven_extend16_n128.py').read_text())
        self.assertFalse(any(isinstance(n, (ast.Import, ast.ImportFrom)) and 'numpy' in ast.dump(n) for n in tree.body))
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute): self.assertNotEqual(node.func.attr, 'clock_plan')
            if isinstance(node, (ast.Assign, ast.AnnAssign, ast.AugAssign)):
                for target in node.targets if isinstance(node, ast.Assign) else [node.target]:
                    self.assertFalse(isinstance(target, ast.Attribute) and isinstance(target.value, ast.Name) and target.value.id in ('N', 'C', 'P', 'K', 'G', 'W'))
        # Inspect the actual native count and NPY reader call sites, not a copy
        # of the N128 contract in a separate helper.
        gates = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == 'table_gates')
        counts = [n for n in ast.walk(gates) if isinstance(n, ast.Call)
                  and isinstance(n.func, ast.Attribute) and n.func.attr == 'counts']
        self.assertEqual(len(counts), 2)
        for call in counts:
            self.assertEqual(ast.dump(call.args[1]), ast.dump(ast.parse('128**3', mode='eval').body))
        verify = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == '_verify_new')
        readers = [n for n in ast.walk(verify) if isinstance(n, ast.Call)
                   and isinstance(n.func, ast.Attribute) and n.func.attr == '_reference_array']
        self.assertEqual(len(readers), 1); self.assertEqual(readers[0].args[2].value, 128)


class AnalyticTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.modules = Q.old_modules(); cls.np = cls.modules['np']

    def fixture(self):
        np = self.np; case = Q.derive_case(self.modules['old_case']); dt = case['dt']; n = Q.NSTEPS
        cons, budget, reg = np.zeros((n+1, 27)), np.zeros((n, 27)), np.zeros((n, 6))
        for a in (cons, budget, reg): a[:, 0] = np.arange(len(a))*dt; a[:, 1] = dt
        cons[:, 2] = 32.; cons[:, 7] = 100.; cons[:, 12] = 4.; cons[:, 13] = 8.; cons[:, 14] = 64.; cons[:, 15] = 2.; cons[:, 16] = 8.
        cons[:, 17:21] = 1.; cons[:, 21] = 1.; case.update(volume=8., B0=2., h=4., theta=1., T_A=1., initial=dict(M0=32., initial_cons=[0.]*12+[4.]))
        return cons, budget, reg, case

    def test_00_first8_kernel_matches_actual_frozen_C_without_patch(self):
        c, b, r, case = self.fixture(); np = self.np
        b[:, Q.RATE_COLS] = np.arange(len(Q.RATE_COLS))[None, :]/8.
        oldcase = dict(case, nstep=Q.OLD_STEPS)
        expected = self.modules['C'].window_report(c[:13313], b[:13312], r[:13312], oldcase)
        actual = Q.window_report(c[:13313], b[:13312], r[:13312], oldcase, Q.windows()[:10])
        self.assertEqual(actual, expected)

    def test_10_signed_constant_rates_known_integrals_and_RJD_subset(self):
        c, b, r, case = self.fixture(); b[:, 3] = 2.; b[:, 4] = -3.; b[:, 21] = .5; b[:, 18:20] = 1.e12
        for w in Q.window_report(c, b, r, case, Q.windows()):
            self.assertAlmostEqual(w['signed']['mass']['hyper'], -3*w['duration'])
            self.assertAlmostEqual(w['signed']['mass']['N_without_RJD'], 1.5*w['duration'])
            self.assertAlmostEqual(w['signed']['mass']['direct_RJD'], .5*w['duration'])
            self.assertEqual(len(w['signed']['rate_integrals']), 23)
            self.assertNotEqual(w['actual_end_TA'], w['nominal_end_TA'])

    def test_20_half_open_linear_rates_and_partition(self):
        c, b, r, case = self.fixture(); np = self.np; b[:, 2] = 2.+np.arange(Q.NSTEPS)/1024.
        reports = {w['name']: w for w in Q.window_report(c, b, r, case, Q.windows())}
        for w in reports.values():
            start, end = w['start_step'], w['end_step']
            expected = case['dt']*(2*(end-start)+(start+end-1)*(end-start)/(2*1024.))
            self.assertAlmostEqual(w['signed']['mass']['actual_rate_integral'], expected)
        self.assertAlmostEqual(reports['8_16TA']['signed']['mass']['actual_rate_integral'], sum(reports[n]['signed']['mass']['actual_rate_integral'] for n in ('8_12TA', '12_16TA')))

    def test_30_rms_integral_ratio_stage1_and_domain(self):
        c, b, r, case = self.fixture(); np = self.np; odd = np.arange(len(c))%2 == 1
        c[:, 12] = np.where(odd, 36., 4.); c[:, 13] = np.where(odd, 16., 8.); c[:, 14] = 32.; r[1::2, 3] = .5
        for w in Q.window_report(c, b, r, case, Q.windows()):
            self.assertAlmostEqual(w['state']['Aeff'], 1.25**.5); self.assertAlmostEqual(w['state']['sigma_b_mean'], .75)
            self.assertEqual(w['stage1']['active_steps'], w['stage1']['steps']//2)
        with self.assertRaises(ValueError): Q.window_report(c, b, r, case, [dict(name='bad', start_step=0, end_step=Q.NSTEPS+1)])
        b[-1, 2] = np.nan
        with self.assertRaises(ValueError): Q.window_report(c, b, r, case, Q.windows())

    def test_40_native_table_clock_counts_causal_and_RJD_negatives(self):
        np = self.np; case = Q.derive_case(self.modules['old_case']); n, dt = case['nstep'], case['dt']
        tables = {name: np.zeros(shape) for name, shape in {'conservation.dat': (n+1, 27), 'budget.dat': (n, 27), 'cfl.dat': (n, 7), 'reg.dat': (n, 6)}.items()}
        for a in tables.values(): a[:, 0] = np.arange(len(a))*dt; a[:, 1] = dt
        tables['conservation.dat'][:, 17:21] = 1.; tables['conservation.dat'][:, 21] = 1.
        tables['cfl.dat'][:, 2] = case['dt_adv']; tables['reg.dat'][:, 2] = case['dt_reg']
        stats = dict(reg_on=True, calls=79872, active_calls=0, invalid_calls=0, max_nu_ratio=0.)
        Q.table_gates(tables, case, stats)
        with self.assertRaises(ValueError): Q.table_gates(tables, dict(case, N=64), stats)
        for name, row, col, value in [('conservation.dat', -1, 24, 1.e308), ('cfl.dat', -1, 5, .5), ('reg.dat', -1, 2, dt/2), ('budget.dat', -1, 0, 999.), ('reg.dat', -1, 3, 1.1)]:
            old = tables[name][row, col]; tables[name][row, col] = value
            with np.errstate(over='raise', invalid='raise'), self.assertRaises(ValueError): Q.table_gates(tables, case, stats)
            tables[name][row, col] = old
        with self.assertRaises(ValueError): Q.table_gates(tables, case, dict(stats, calls=39936))

    def test_50_physical_rows_recovery_and_final_refilter_sentinel(self):
        np, P, K = [self.modules[k] for k in ('np', 'P', 'K')]; g = P.G.Grid(4, 4, 4)
        rho = np.ones((4, 4, 4)); v = np.zeros((3, 4, 4, 4)); B = np.zeros_like(v); B[2] = 1.
        m = P.S3.Map(g, .01, dissip=None); u = m.state(*P.G.state_from_prim(g, .01, rho, v, B))
        mo = m.monitors(m.prim(m.filter_state(u))); row = np.asarray([m.cons_row(0., Q.DT, mo, mo['M'])]); scale = max(abs(mo['M']), abs(mo['E']), 1.)
        self.assertEqual(K.physical_rows(row, row, scale), 0.)
        bad = row.copy(); bad[0, 12] += 4*K.RTOL*(scale+abs(row[0, 12]))
        with self.assertRaises(ValueError): K.physical_rows(bad, row, scale)
        raw = u.copy(); raw[1, 2, 0, 0] = .01
        a, b = [np.asarray([m.cons_row(1., Q.DT, m.monitors(p), mo['M'])]) for p in (m.prim(raw), m.prim(m.filter_state(raw)))]
        with self.assertRaises(ValueError): K.physical_rows(a, b, scale)


class InputTests(TempTests):
    def copy_context(self):
        Q.verify_inputs(ARGS.extension_manifest, ARGS.extension_sha256, context=ARGS.context, context_sha256=ARGS.context_sha256, fresh=True)
        ctx = Q.pinned(ARGS.context, ARGS.context_sha256); d = Q.pinned(Q.REF/'manifest.json', ctx['reference_sha256'])
        root = self.root/'extend16_n128_test_copy'; root.mkdir(); sources = Q.pinned(ARGS.extension_manifest, ARGS.extension_sha256)
        names = set(sources)|{Q.CONTEXT, str(ARGS.extension_manifest.relative_to(Q.ROOT)), str(Q.REF.relative_to(Q.ROOT)/'manifest.json'), str(Q.REF.relative_to(Q.ROOT)/d['reference']['filename']), d['binary']['path']}
        names |= {str(Q.RUNS.relative_to(Q.ROOT)/n) for n in d['input_snapshot']}
        for name in sorted(names):
            source = Q.safe(Q.ROOT, name); target = root/name; target.parent.mkdir(parents=True, exist_ok=True); shutil.copyfile(source, target); target.chmod(source.stat().st_mode & 0o777)
        Q.write_json(root/'audit/extend16_n128_test_copy.json', dict(schema='srmhd-extend16-n128-test-copy-v1', original_root=str(Q.ROOT), copy_root=str(root), origin=ctx['origin'], context_sha256=ARGS.context_sha256, extension_sha256=ARGS.extension_sha256))
        return root, ctx, d

    def flags(self, root, pin=None):
        return ['--extension-manifest', str(root/ARGS.extension_manifest.relative_to(Q.ROOT)), '--extension-sha256', ARGS.extension_sha256,
                '--context', str(root/Q.CONTEXT), '--context-sha256', pin or ARGS.context_sha256]

    def verify(self, root, pin=None):
        return subprocess.run([sys.executable, '-I', '-B', str(root/'tests/SRMHD_COMP_ISOTH/stages/driven_extend16_n128.py'), 'verify', '--fresh', *self.flags(root, pin)], cwd=root, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=180)

    def test_real_copied_verifier_repin_input_source_and_origin_tamper(self):
        root, ctx, d = self.copy_context(); result = self.verify(root); self.assertEqual(result.returncode, 0, result.stdout.decode(errors='replace'))
        # Real old numerical bytes plus a synthetic non-RK tail test only the
        # prefix predicate, never operational/native acceptance.
        oldrun = Path(ctx['origin'])/Q.OLD_RUN/Q.OLD_CASE; bytefixture = self.root/'byte_prefix_only'; bytefixture.mkdir()
        for name in ('conservation.dat', 'budget.dat', 'cfl.dat', 'reg.dat'):
            lines = Q.numeric_lines(oldrun/name)
            (bytefixture/name).write_bytes(b''.join(lines)+lines[-1]*(Q.NSTEPS-Q.OLD_STEPS))
        self.assertTrue(Q.prefix_rows(oldrun, bytefixture)['pass_'])
        p = bytefixture/'conservation.dat'; lines = p.read_bytes().splitlines(keepends=True)
        lines[Q.OLD_STEPS] = b'0 0\n'; p.write_bytes(b''.join(lines))
        with self.assertRaises(ValueError): Q.prefix_rows(oldrun, bytefixture)
        context = root/Q.CONTEXT; rawctx = context.read_bytes()
        for key in ('old_transfer_sha256', 'old_context_sha256', 'old_summary_sha256', 'old_base_sha256'):
            changed = json.loads(rawctx); changed[key] = '0'*64; context.write_text(json.dumps(changed))
            with self.subTest(key=key): self.assertNotEqual(self.verify(root, Q.digest(context)).returncode, 0)
        context.write_bytes(rawctx)
        extra = root/Q.RUNS.relative_to(Q.ROOT)/Q.CASE/'ic/extra.dat'; extra.write_bytes(b'unapproved IC leaf')
        self.assertNotEqual(self.verify(root).returncode, 0); extra.unlink()
        manifest = root/Q.REF.relative_to(Q.ROOT)/'manifest.json'; rawref = manifest.read_bytes()
        inputfile = root/Q.RUNS.relative_to(Q.ROOT)/Q.CASE/'calliope.in'; original = inputfile.read_bytes(); inputfile.write_bytes(original+b'\n! unauthorized annotation\n')
        altered = json.loads(rawref); altered['input_snapshot'][Q.CASE+'/calliope.in'] = Q.digest(inputfile); manifest.write_text(json.dumps(altered))
        changed = json.loads(rawctx); changed['reference_sha256'] = Q.digest(manifest); context.write_text(json.dumps(changed))
        self.assertNotEqual(self.verify(root, Q.digest(context)).returncode, 0)
        context.write_bytes(rawctx); manifest.write_bytes(rawref); inputfile.write_bytes(original)
        casefile = root/Q.RUNS.relative_to(Q.ROOT)/Q.CASE/'case.json'; rawcase = casefile.read_bytes()
        changed_case = json.loads(rawcase); changed_case['unapproved_annotation'] = True; casefile.write_text(json.dumps(changed_case))
        changed_ref = json.loads(rawref); changed_ref['case'] = changed_case
        changed_ref['input_snapshot'][Q.CASE+'/case.json'] = Q.digest(casefile); manifest.write_text(json.dumps(changed_ref))
        changed_ctx = json.loads(rawctx); changed_ctx['reference_sha256'] = Q.digest(manifest); context.write_text(json.dumps(changed_ctx))
        self.assertNotEqual(self.verify(root, Q.digest(context)).returncode, 0)
        context.write_bytes(rawctx); manifest.write_bytes(rawref); casefile.write_bytes(rawcase)
        source = root/Q.SOURCE_PATHS[0]; source.write_bytes(source.read_bytes()+b'\n# source mutation\n')
        self.assertNotEqual(self.verify(root).returncode, 0)

    def test_actual_sharedrunner_copy_only_checker_failure_partial(self):
        root, ctx, d = self.copy_context(); stubs = root/'audit/stubs'; stubs.mkdir(); events = stubs/'events.jsonl'
        mpi = stubs/'mpirun'; mpi.write_text('#!'+sys.executable+'\nimport json,os\nfrom pathlib import Path\nwith Path(os.environ["NATIVE_TEST_EVENT_LOG"]).open("a") as f:f.write(json.dumps(dict(kind="mpi",case=Path.cwd().name))+"\\n")\n')
        checker = stubs/'checker'; checker.write_text('#!'+sys.executable+'\nimport json,os,subprocess,sys\nfrom pathlib import Path\na=sys.argv[1:];case=a[1];flags=a[2:]\n'
            'if "--out" in flags:\n i=flags.index("--out");del flags[i:i+2]\n'
            'r=subprocess.run([sys.executable,"-I","-B","tests/SRMHD_COMP_ISOTH/stages/driven_extend16_n128.py","verify",*flags],stdout=subprocess.PIPE,stderr=subprocess.STDOUT)\nsys.stdout.buffer.write(r.stdout)\n'
            'with Path(os.environ["NATIVE_TEST_EVENT_LOG"]).open("a") as f:f.write(json.dumps(dict(kind="check",case=Path(case).name,verified=r.returncode==0))+"\\n")\nraise SystemExit(1)\n')
        qsub = stubs/'qsub'; tripwire = stubs/'qsub_called'; qsub.write_text('#!/bin/sh\n: > "$EXTEND16_N128_QSUB_TRIPWIRE"\nexit 99\n')
        for p in (mpi, checker, qsub): p.chmod(0o700)
        env = dict(os.environ)
        for key in ('DRYRUN','MPIRUN','DRYRUN_CHECKER','CASES','CASEFILE','CONTEXT','CONTEXT_SHA256','ORIGIN','EXE','RESOURCE','PAR','H_RT','BUDGET','JOB_DEADLINE','RESUME_MANIFEST','RESUME_SHA256'): env.pop(key, None)
        env.update(EXTENSION_MANIFEST=str(root/ARGS.extension_manifest.relative_to(Q.ROOT)), EXTENSION_SHA256=ARGS.extension_sha256,
                   PY=sys.executable, EXTEND16_N128_QSUB_TRIPWIRE=str(tripwire), PATH=str(stubs)+os.pathsep+env.get('PATH',''))
        argv = ['bash','tests/SRMHD_COMP_ISOTH/stages/job-driven-extend16-n128.sh','--test-inside','--context',str(root/Q.CONTEXT),'--context-sha256',ARGS.context_sha256,'--mpirun',str(mpi),'--checker',str(checker),'--event-log',str(events)]
        result = subprocess.run(argv,cwd=root,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=240)
        self.assertEqual(result.returncode,1,result.stdout.decode(errors='replace'));self.assertFalse(tripwire.exists())
        rows=[json.loads(line) for line in events.read_text().splitlines()]
        self.assertEqual([r['case'] for r in rows if r['kind']=='mpi'],[Q.CASE]); checks=[r for r in rows if r['kind']=='check']
        self.assertEqual(len(checks),1);self.assertTrue(checks[0]['verified'])
        summary=json.loads((root/Q.RUNS.relative_to(Q.ROOT)/Q.SUMMARY).read_text());self.assertFalse(summary['pass_']);self.assertIsNone(summary['windows'])


def main(argv=None):
    global ARGS
    ap=argparse.ArgumentParser(description=__doc__);group=ap.add_mutually_exclusive_group(required=True)
    for flag in ('stdlib-only','analytic-only','inputs-only'):group.add_argument('--'+flag,action='store_true')
    ap.add_argument('--work-dir',type=Path,required=True);ap.add_argument('--report',type=Path,required=True)
    for flag in ('extension-manifest','context'):ap.add_argument('--'+flag,type=Path)
    for flag in ('extension-sha256','context-sha256'):ap.add_argument('--'+flag)
    ARGS=ap.parse_args(argv)
    if not ARGS.stdlib_only:Q.guard()
    if ARGS.inputs_only:Q.need(all(getattr(ARGS,k) for k in ('extension_manifest','extension_sha256','context','context_sha256')),'real input authorities required')
    Q.need(not Q.plain(ARGS.work_dir,file=False).exists(),'fresh test work required');ARGS.work_dir.mkdir(parents=True)
    tracked={p:Q.digest(p) for p in (Path(__file__),HERE/'driven_extend16_n128.py',HERE/'job-driven-extend16-n128.sh')}
    if not ARGS.stdlib_only:
        context = Q.pinned(ARGS.context, ARGS.context_sha256) if ARGS.inputs_only else None
        modules = Q.old_modules(context)
        tracked.update({Q.safe(modules['origin'], name): sha for name, sha in modules['old_sources'].items()})
        oldpaths = ['audit/transfer_manifest.json', 'audit/native_context.json', Q.OLD_RUN+'/summary_driven_common_dt_native.json']
        oldpaths += [Q.OLD_RUN+'/'+Q.OLD_CASE+'/'+name for name in ('conservation.dat','budget.dat','cfl.dat','reg.dat')]
        tracked.update({Q.safe(modules['origin'], name): Q.digest(Q.safe(modules['origin'], name)) for name in oldpaths})
    if ARGS.inputs_only:
        ctx=Q.pinned(ARGS.context,ARGS.context_sha256);d=Q.pinned(Q.REF/'manifest.json',ctx['reference_sha256']);sources=Q.pinned(ARGS.extension_manifest,ARGS.extension_sha256)
        paths=[Q.safe(Q.ROOT,n) for n in sources]+[Q.safe(Q.RUNS,n) for n in d['input_snapshot']]+[Q.REF/'manifest.json',Q.REF/d['reference']['filename'],Q.ROOT/d['binary']['path'],ARGS.context,ARGS.extension_manifest]
        tracked.update({p:Q.digest(p) for p in paths})
    cls,phase,expected=(StdlibTests,'stdlib',8) if ARGS.stdlib_only else ((AnalyticTests,'analytic',6) if ARGS.analytic_only else (InputTests,'inputs',2))
    result=unittest.TextTestRunner(verbosity=2,failfast=True).run(unittest.defaultTestLoader.loadTestsFromTestCase(cls))
    unchanged=all(Q.digest(p)==h for p,h in tracked.items());passed=result.wasSuccessful() and result.testsRun==expected and not result.skipped and unchanged
    Q.write_json(ARGS.report,dict(schema='srmhd-driven-extend16-n128-tests-v1',phase=phase,pass_=passed,tests=result.testsRun,expected_tests=expected,unexecuted_tests=expected-result.testsRun,
        skips=len(result.skipped),failures=len(result.failures),errors=len(result.errors),source_unchanged=unchanged,sources_unchanged=unchanged,
        actual_copy_verifier=bool(ARGS.inputs_only and passed),sharedrunner_stub_failfast=bool(ARGS.inputs_only and passed),native_solver_runs=0,qsub_calls=0,scientific_verdict='not_assessed'))
    return 0 if passed else 1


if __name__=='__main__':raise SystemExit(main())
