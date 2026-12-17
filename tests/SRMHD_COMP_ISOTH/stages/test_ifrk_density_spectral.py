#!/usr/bin/env python3
"""Twenty metadata-only tests: never evaluate the toy oracle or integrate."""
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
sp = importlib.util.spec_from_file_location('_ifrk_spectral_metadata', HERE / 'ifrk_density_spectral.py')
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
        d = D.read_spec()
        self.assertEqual(len(d['runtime_source_paths']), 7)
        self.assertEqual((d['job_cap']['h_rt_s'], d['job_cap']['workflow_s'], d['job_cap']['compile_max'], d['job_cap']['native_max']), (300,240,1,1))
        self.assertEqual(d['design']['case_count'],58)
        self.assertFalse(d['candidate_adoption'])
        self.assertEqual(d['new_MHD_solver_runs'],0)

    def test_02_case_matrix_metadata(self):
        rows=D.case_rows()
        self.assertEqual(len(rows),58)
        self.assertEqual(sum(r['nstep'] for r in rows),25312)
        self.assertEqual(sum(r['method']==0 for r in rows),8)
        self.assertEqual([r['id'] for r in rows],list(range(1,59)))
        self.assertEqual(len(D.case_bytes().splitlines()),59)

    def test_03_verbatim_source_extraction(self):
        s=D.read_spec()
        for key,names in [('old_source',D.METHODS),('density_source',D.DENSITY_METHODS)]:
            raw=(D.ROOT/s[key]).read_bytes()
            self.assertEqual(D.sha(raw),s[key+'_sha256'])
            self.assertEqual(D.sha(D.extract_methods(raw,names)),s[key+'_include_sha256'])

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
        p=self.root/'native'
        for text in ('','# other\n','# ifrk_density_spectral_v1\n# bad\n'):
            p.write_text(text);self.rejected(D.parse_output,p)

    def fixture(self):
        # Synthetic protocol metadata, not computed scientific output.
        lines=['# ifrk_density_spectral_v1','# real_bits 64 precision 15 epsilon 2.22044604925031308e-16']
        for c in D.case_rows():
            lines.append('CASE %d %d %d %d %.17g 0 0 0 0 0 0 0 0 0 0 0' % tuple(c[k] for k in ('id','method','profile','nstep','rate')))
            lines.extend(label+' '+' '.join(['0']*16) for label in ('S0','S','D','N0'))
        return lines

    def test_14_valid_synthetic_parser(self):
        p=self.root/'native';p.write_text('\n'.join(self.fixture())+'\n')
        eps,rows=D.parse_output(p)
        self.assertEqual(len(rows),58)
        self.assertEqual(eps,sys.float_info.epsilon)
        self.assertEqual(rows[0]['case']['id'],1)

    def test_15_parser_nonfinite_identity_columns(self):
        p=self.root/'native';valid=self.fixture()
        for replacement in ('CASE 0 0 1 128 1 '+' '.join(['0']*11),valid[2].replace('CASE 1 ','CASE 1.0 ',1),valid[2]+' 0',valid[2].replace(' 1 0 0',' NaN 0 0',1)):
            lines=list(valid);lines[2]=replacement;p.write_text('\n'.join(lines)+'\n');self.rejected(D.parse_output,p)
        for replacement in ('S0 '+' '.join(['0']*15),'S0 '+' '.join(['NaN']*16),'D '+' '.join(['0']*16)):
            lines=list(valid);lines[3]=replacement;p.write_text('\n'.join(lines)+'\n');self.rejected(D.parse_output,p)

    def test_16_scientific_entries_guarded(self):
        tree=ast.parse((HERE/'ifrk_density_spectral.py').read_text(),feature_version=(3,9))
        funcs={n.name:n for n in tree.body if isinstance(n,ast.FunctionDef)}
        for name in ('prepare','verify','analyze','linear_action','exact_density'):
            body=funcs[name].body
            if isinstance(body[0],ast.Expr) and isinstance(body[0].value,ast.Constant) and isinstance(body[0].value.value,str):body=body[1:]
            self.assertEqual(ast.unparse(body[0]),'compute_guard()')
        self.assertFalse(any(isinstance(n,ast.Call) and ast.unparse(n.func) in ('subprocess.run','subprocess.Popen','os.system') for n in ast.walk(tree)))

    def test_17_profile_metadata(self):
        from decimal import Decimal
        s=D.read_spec()['design']
        for p in s['profiles']:
            self.assertEqual(sum(Decimal(str(a)) for k,a in p['modes']),Decimal('.7'))
        self.assertEqual(D.profile(3)['modes'],[[2,.4],[8,.3]])
        self.rejected(D.profile,99)

    def test_18_separate_sources_and_native(self):
        s=D.read_spec();paths=s['runtime_source_paths']
        self.assertEqual(len(set(paths)),7)
        self.assertEqual(D.sha((D.ROOT/s['native_source']).read_bytes()),s['native_source_sha256'])
        for path in paths:self.assertTrue((D.ROOT/path).is_file())
        self.assertNotIn('ifrk_density_pair.F90',paths)

    def test_19_kernel_extraction_tamper(self):
        raw=(D.ROOT/D.read_spec()['density_source']).read_bytes()
        self.rejected(D.extract_methods,raw+raw,D.DENSITY_METHODS)
        self.rejected(D.extract_methods,raw.replace(b'  subroutine add_density_diffusion_correction(',b'  subroutine changed(',1),D.DENSITY_METHODS)

    def test_20_science_never_invoked_in_metadata(self):
        with patch.object(D,'compute_guard',side_effect=ValueError('allocation denied')):
            self.rejected(D.exact_density,{},0.)
            self.rejected(D.linear_action,[],0.)
            self.rejected(D.analyze,self.root/'context','a'*64)
        tree=ast.parse(Path(__file__).read_text())
        # No evaluation bypass exists in the local suite: the three calls above
        # explicitly test refusal at the first allocation guard.
        self.assertEqual(IMPORT_GUARD.attempts,0)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stdlib-only', action='store_true', required=True)
    parser.add_argument('--report', type=Path, required=True)
    args = parser.parse_args(argv)
    guard = IMPORT_GUARD
    sys.meta_path.insert(0, guard)
    files = [HERE / n for n in ('ifrk_density_spectral.py', 'ifrk_density_spectral_spec.json', 'test_ifrk_density_spectral.py')]
    before = {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    try:
        result = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(MetadataTests))
    finally:
        sys.meta_path.remove(guard)
    unchanged = before == {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    good = result.wasSuccessful() and result.testsRun == 20 and not result.skipped and guard.attempts == 0 and unchanged
    D.write_json(args.report, dict(schema='srmhd-ifrk-density-spectral-metadata-v1', pass_=good, tests=result.testsRun,
        skips=len(result.skipped), errors=len(result.errors), failures=len(result.failures),
        python_version=list(sys.version_info[:3]), scientific_import_attempts=guard.attempts,
        source_unchanged=unchanged, source_sha256=before, scope='stdlib metadata only; no oracle evaluation, toy integration, NumPy, Fortran, native or SSH',
        scientific_calculations=0, native_programs=0, new_MHD_solver_runs=0))
    return 0 if good else 1


if __name__ == '__main__':
    raise SystemExit(main())
