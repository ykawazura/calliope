#!/usr/bin/env python3
"""Sixteen metadata-only tests: never evaluate the toy oracle or integrate."""
import argparse
import ast
import copy
import hashlib
import importlib.abc
import importlib.util
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch


class ScientificImportTripwire(importlib.abc.MetaPathFinder):
    attempts = 0

    def find_spec(self, fullname, path=None, target=None):
        if fullname.split('.')[0] in ('numpy', 'scipy', 'sympy'):
            self.attempts += 1
            raise AssertionError('scientific import forbidden in metadata suite')
        return None


IMPORT_GUARD = ScientificImportTripwire()
HERE = Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location('_ifrk_pair_metadata', HERE / 'ifrk_density_pair.py')
D = importlib.util.module_from_spec(sp)
sys.meta_path.insert(0, IMPORT_GUARD)
try:
    sp.loader.exec_module(D)
finally:
    sys.meta_path.remove(IMPORT_GUARD)


class MetadataTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name).resolve()

    def rejected(self, fn, *args, **kwargs):
        with self.assertRaises((ValueError, OSError)):
            fn(*args, **kwargs)

    def test_01_spec_scope(self):
        s = D.read_spec()
        self.assertEqual(len(s['runtime_source_paths']), 6)
        self.assertEqual(len(set(s['runtime_source_paths'])), 6)
        self.assertFalse(s['candidate_adoption'])
        self.assertEqual(s['new_MHD_solver_runs'], 0)
        self.assertEqual((s['job_cap']['h_rt_s'], s['job_cap']['workflow_s'], s['job_cap']['compile_max'], s['job_cap']['native_max']), (300, 240, 1, 1))
        self.assertEqual(s['design']['formal_order_gate']['nsteps'], [64, 128, 256])
        self.assertEqual(s['design']['formal_order_gate']['inclusive_range'], [2.5, 3.5])
        self.assertEqual(s['design']['formal_order_gate']['require_resolution'], 'both errors > 256*epsilon*nstep*(1+lambda*T)*max(1,abs(m0_ref),abs(a0_ref)); pragmatic resolution screen, not a proved split roundoff bound')
        self.assertIn('actual modal RHS passed to stages', s['design']['semimass_convention'])

    def test_02_case_matrix_metadata(self):
        rows = D.case_rows()
        self.assertEqual([r['id'] for r in rows], list(range(1, 113)))
        self.assertEqual(sum(r['nstep'] for r in rows), 98176)
        self.assertEqual(len({tuple(r[k] for k in ('method_int', 'nstep', 'lambda_', 'delta', 'mean_D')) for r in rows}), 112)
        self.assertEqual(D.case_bytes().splitlines()[0], b'112')
        self.assertEqual(len(D.case_bytes().splitlines()), 113)

    def test_03_verbatim_source_extraction(self):
        s = D.read_spec()
        raw = (D.ROOT / s['old_source']).read_bytes()
        self.assertEqual(D.sha(raw), s['old_source_sha256'])
        inc = D.extract_methods(raw)
        self.assertEqual(D.sha(inc), s['include_sha256'])
        for name in D.METHODS:
            self.assertIn(('  subroutine ' + name + '(').encode(), inc)

    def test_04_extract_duplicate_missing_rejected(self):
        raw = (D.ROOT / D.read_spec()['old_source']).read_bytes()
        self.rejected(D.extract_methods, raw + raw)
        self.rejected(D.extract_methods, raw.replace(b'  subroutine eSSPIFRK1(', b'  subroutine renamed(', 1))

    def test_05_strict_json(self):
        p = self.root / 'j'
        for text in ('{"x":1,"x":2}', '{"x":NaN}', '{"x":Infinity}'):
            p.write_text(text)
            self.rejected(D.read_json, p)

    def test_06_pin_tamper(self):
        p = self.root / 'j'
        p.write_text('{"pass_":false}')
        pin = D.sha(p.read_bytes())
        self.assertFalse(D.pinned(p, pin)['pass_'])
        p.write_text('{"pass_":true}')
        self.rejected(D.pinned, p, pin)
        self.rejected(D.pinned, p, 'bad')

    def test_07_paths_alias(self):
        for name in ('', '../x', '/x', 'x//y', 'x/./y', 'x\\y'):
            self.rejected(D.relative, name)
        p = self.root / 'source'
        p.write_text('x')
        link = self.root / 'link'
        link.symlink_to(p)
        self.rejected(D.plain, link)
        self.rejected(D.plain, self.root / '..' / 'outside')

    def test_08_exclusive_finite_writes(self):
        p = self.root / 'report'
        D.write_json(p, {'pass_': False})
        self.rejected(D.write_json, p, {'pass_': True})
        self.assertFalse(D.read_json(p)['pass_'])
        q = self.root / 'nonfinite'
        self.rejected(D.write_json, q, {'value': math.inf})
        self.assertFalse(q.exists())
        b = self.root / 'bytes'
        D.write_bytes(b, b'original')
        self.rejected(D.write_bytes, b, b'new')
        self.assertEqual(b.read_bytes(), b'original')

    def test_09_compute_guard(self):
        root = Path(D.read_spec()['remote_root'])
        kw = dict(environ={'JOB_ID': '123', 'NSLOTS': '4', 'NHOSTS': '1'}, system='Linux', isolated=1, no_bytecode=True, root=root, cwd=root)
        D.compute_guard(**kw)
        for key, value in [('system', 'Darwin'), ('isolated', 0), ('no_bytecode', False), ('root', self.root), ('cwd', self.root)]:
            bad = copy.deepcopy(kw)
            bad[key] = value
            self.rejected(D.compute_guard, **bad)
        for key, value in [('JOB_ID', '0'), ('JOB_ID', ''), ('NSLOTS', '1'), ('NHOSTS', '2')]:
            bad = copy.deepcopy(kw)
            bad['environ'][key] = value
            self.rejected(D.compute_guard, **bad)

    def test_10_cli_denies_before_prepare(self):
        with patch.dict(D.os.environ, {}, clear=True), patch.object(D, 'prepare', side_effect=AssertionError('must not prepare')):
            self.rejected(D.main, ['prepare', '--source-manifest', str(self.root / 's'), '--source-sha256', 'a'*64, '--out-dir', str(self.root / 'out')])
        self.assertFalse((self.root / 'out').exists())

    def test_11_canonical_locations(self):
        self.rejected(D.locations, out_dir=self.root)
        self.rejected(D.locations, context=self.root / D.CONTEXT)
        old = D.ROOT / 'tests/SRMHD_COMP_ISOTH/runs/density_split_dt_20261214_r2'
        self.rejected(D.locations, out_dir=old)

    def test_12_source_manifest_false_authority(self):
        audit = self.root / 'audit'
        audit.mkdir()
        p = audit / 'source_sha256.json'
        p.write_text('{}')
        with patch.object(D, 'ROOT', self.root):
            self.rejected(D.source_authority, p, D.sha(p.read_bytes()))
            self.rejected(D.source_authority, p, '0'*64)
            self.rejected(D.source_authority, self.root / 'other', '0'*64)

    def test_13_parser_missing_header_rows(self):
        p = self.root / 'native'
        for text in ('', '# other\n', '# ifrk_density_pair_v1\n# bad\n' + '\n'.join(['0']*112)):
            p.write_text(text)
            self.rejected(D.parse_output, p)

    def test_14_parser_nonfinite_columns_identity(self):
        p = self.root / 'native'
        header = '# ifrk_density_pair_v1\n# real_bits 64 precision 15 epsilon 2.22044604925031308e-16\n'
        for first in ('0', ' '.join(['0']*24), '1 0 16 NaN ' + ' '.join(['0']*20), '1.0 ' + ' '.join(['0']*23)):
            p.write_text(header + first + '\n' + '\n'.join(['0']*111) + '\n')
            self.rejected(D.parse_output, p)

    def test_15_scientific_entries_guarded(self):
        tree = ast.parse((HERE / 'ifrk_density_pair.py').read_text(), feature_version=(3, 9))
        funcs = {n.name: n for n in tree.body if isinstance(n, ast.FunctionDef)}
        for name in ('prepare', 'verify', 'analyze', 'oracle'):
            body = funcs[name].body
            if isinstance(body[0], ast.Expr) and isinstance(body[0].value, ast.Constant) and isinstance(body[0].value.value, str):
                body = body[1:]
            self.assertEqual(ast.unparse(body[0]), 'compute_guard()')
        for node in tree.body:
            if isinstance(node, ast.Import):
                self.assertFalse(any(x.name.split('.')[0] in ('numpy', 'scipy', 'sympy') for x in node.names))
        self.assertFalse(any(isinstance(n, ast.Call) and ast.unparse(n.func) in ('subprocess.run', 'subprocess.Popen', 'os.system') for n in ast.walk(tree)))

    def test_16_no_false_success_or_oracle_test(self):
        text = (HERE / 'ifrk_density_pair.py').read_text()
        self.assertIn("result['pass_'] = all(result['gates'].values())", text)
        self.assertIn("result['pass_'] = False", text)
        self.assertIn("p is not None and 2.5 <= p <= 3.5", text)
        self.assertIn('json.dumps(result, allow_nan=False)', text)
        self.assertIn("'new_MHD_solver_runs'", text)
        tree = ast.parse(Path(__file__).read_text())
        self.assertFalse(any(isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and n.func.attr == 'oracle' for n in ast.walk(tree)))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stdlib-only', action='store_true', required=True)
    parser.add_argument('--report', type=Path, required=True)
    args = parser.parse_args(argv)
    guard = IMPORT_GUARD
    sys.meta_path.insert(0, guard)
    files = [HERE / n for n in ('ifrk_density_pair.py', 'ifrk_density_pair_spec.json', 'test_ifrk_density_pair.py')]
    before = {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    try:
        result = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(MetadataTests))
    finally:
        sys.meta_path.remove(guard)
    unchanged = before == {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    good = result.wasSuccessful() and result.testsRun == 16 and not result.skipped and guard.attempts == 0 and unchanged
    D.write_json(args.report, dict(schema='srmhd-ifrk-density-pair-metadata-v1', pass_=good, tests=result.testsRun,
        skips=len(result.skipped), errors=len(result.errors), failures=len(result.failures),
        python_version=list(sys.version_info[:3]), scientific_import_attempts=guard.attempts,
        source_unchanged=unchanged, source_sha256=before, scope='stdlib metadata only; no oracle evaluation, toy integration, NumPy, Fortran, native or SSH',
        scientific_calculations=0, native_programs=0, new_MHD_solver_runs=0))
    return 0 if good else 1


if __name__ == '__main__':
    raise SystemExit(main())
