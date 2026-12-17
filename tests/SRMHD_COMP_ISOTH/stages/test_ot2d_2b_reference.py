#!/usr/bin/env python3
"""Pinned-reference tests. Run on TSUBAME only; no solver/trajectory/job.

Fixtures use real tiny-grid IC generation. The binary preflight alone is
mocked. Reference loads are tested with Q.setup forbidden, and with actual
one-ulp/signed-zero regeneration differences confined to diagnose reports.
"""
import json
import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ot2d_2b_reference as A  # noqa: E402


def digest(path):
    return {A.Q.SR_EXE: A.Q.SR_EXE_MD5, A.Q.PARENT_EXE: A.Q.PARENT_EXE_MD5}.get(path)


class ReferenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.base_tmp = tempfile.TemporaryDirectory(prefix='reference_base_')
        cls.base = Path(cls.base_tmp.name)
        cls.inputs = cls.base/'inputs'
        with mock.patch.object(A.Q, 'binary_digest', side_effect=digest):
            _, paths = A.Q.generate(cls.inputs, grids=(16, 32))
        snapshot = {p: A.Q.md5(cls.inputs/p) for p in sorted(A._snapshot_names((16, 32)))}
        cls.input_manifest = cls.base/'input_manifest.json'
        cls.input_manifest.write_text(json.dumps(snapshot, indent=1)+'\n')
        cls.input_pin = A.sha256_file(cls.input_manifest)
        cls.manifest, cls.pin = A.build_reference(cls.inputs, cls.base/'reference', cls.input_manifest, cls.input_pin)

    @classmethod
    def tearDownClass(cls):
        cls.base_tmp.cleanup()

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='reference_check_')
        self.root = Path(self.tmp.name)
        self.runs = self.root/'inputs'
        shutil.copytree(self.inputs, self.runs)
        shutil.copytree(self.manifest.parent, self.root/'reference')
        self.path, self.sha = self.root/'reference/manifest.json', self.pin
        self.definition = A.read_reference_manifest(self.path, self.sha)
        self.name = A.Q.case_names((16, 32))[0]
        self.run = self.runs/self.name
        self.canonical = self.definition['cases'][self.name]['canonical']

    def tearDown(self):
        self.tmp.cleanup()

    def repin(self, mutate):
        data = json.loads(self.path.read_text())
        mutate(data)
        self.path.write_text(json.dumps(data, indent=1)+'\n')
        self.sha = A.sha256_file(self.path)

    def reference_file(self):
        return self.path.parent/self.definition['cases'][self.name]['reference']['filename']

    def load(self):
        return A.load_reference(self.run, self.canonical, self.path, self.sha)

    def test_manifest_full_snapshot_and_deduplication(self):
        self.assertEqual(self.definition['schema'], A.SCHEMA)
        self.assertEqual(len(self.definition['input_snapshot']), 194)
        self.assertEqual(len(self.definition['cases']), 16)
        self.assertTrue(A.verify_input_snapshot(self.runs, self.definition)['pass_'])
        self.assertEqual(self.definition['input_manifest']['sha256'], self.input_pin)
        refs = [e['reference']['filename'] for e in self.definition['cases'].values()]
        self.assertEqual(len(set(refs)), 6)  # two SR eps and one parent array per N
        self.assertEqual(len(list(self.path.parent.glob('array_*.npy'))), 6)
        parent_refs = {}
        for name, entry in self.definition['cases'].items():
            c = entry['canonical']
            if c['code'] == 'parent':
                parent_refs.setdefault(c['N'], set()).add(entry['reference']['filename'])
        self.assertTrue(all(len(v) == 1 for v in parent_refs.values()))

    def test_loader_never_regenerates_and_preserves_bytes(self):
        with mock.patch.object(A.Q, 'setup', side_effect=AssertionError('regeneration forbidden')):
            for name, entry in self.definition['cases'].items():
                u, initial, detail = A.load_reference(self.runs/name, entry['canonical'], self.path, self.sha)
                actual = A._actual_ic(self.runs/name, entry['canonical'])
                self.assertEqual(u.tobytes(), actual.tobytes())
                self.assertEqual(initial, entry['initial'])
                self.assertEqual(detail['mode'], 'fixed_reference')
                self.assertTrue(detail['bit_equal'])
                self.assertEqual(detail['manifest_sha256'], self.sha)
                self.assertEqual(u.dtype.str, entry['reference']['dtype'])
        initial['fails'].append('local copy')
        self.assertNotEqual(initial, self.definition['cases'][name]['initial'])

    def test_external_sha_mandatory_and_manifest_tamper(self):
        for pin in (None, '', 'x'*64, '0'*64):
            with self.assertRaises(ValueError):
                A.read_reference_manifest(self.path, pin)
        self.path.write_bytes(self.path.read_bytes()+b' ')
        with self.assertRaises(ValueError):
            self.load()

    def test_builder_requires_original_pin_and_exact_regeneration(self):
        out = self.root/'wrong_pin'
        with self.assertRaises(ValueError):
            A.build_reference(self.runs, out, self.input_manifest, '0'*64)
        self.assertFalse(out.exists())
        original = A.Q.setup

        def changed(*args):
            g, m, u, initial = original(*args)
            u = u.copy()
            u[0, 0, 0, 0] = np.nextafter(u[0, 0, 0, 0].real, np.inf)+1j*u[0, 0, 0, 0].imag
            return g, m, u, initial

        with mock.patch.object(A.Q, 'setup', side_effect=changed):
            with self.assertRaisesRegex(ValueError, 'differs bytewise'):
                A.build_reference(self.runs, out, self.input_manifest, self.input_pin)
        self.assertFalse(out.exists())

    def test_actual_case_input_and_ic_modification_rejected(self):
        for relative in ('case.json', 'calliope.in', 'nproc', 'exe', 'ic/bz.dat'):
            file = self.run/relative
            raw = file.read_bytes()
            if relative == 'ic/bz.dat':
                bits = np.frombuffer(raw, dtype='<u8').copy()
                self.assertEqual(bits[0], 0)
                bits[0] ^= np.uint64(1 << 63)  # value identical, signed zero differs
                file.write_bytes(bits.tobytes())
            else:
                file.write_bytes(raw+b' ')
            with self.assertRaises(ValueError):
                self.load()
            with self.assertRaises(ValueError):
                A.verify_input_snapshot(self.runs, self.definition)
            file.write_bytes(raw)

    def test_wrong_canonical_and_frozen_initial_binding(self):
        wrong = dict(self.canonical, dt=self.canonical['dt']*2)
        with self.assertRaises(ValueError):
            A.load_reference(self.run, wrong, self.path, self.sha)
        self.repin(lambda d: d['cases'][self.name]['initial'].update(dt=999.))
        with self.assertRaises(ValueError):
            self.load()

    def test_reference_file_and_array_hash_tamper(self):
        file = self.reference_file()
        raw = file.read_bytes()
        file.write_bytes(raw[:-1]+bytes([raw[-1] ^ 1]))
        with self.assertRaises(ValueError):
            self.load()
        file.write_bytes(raw)
        self.repin(lambda d: d['cases'][self.name]['reference'].update(file_sha256='0'*64))
        with self.assertRaises(ValueError):
            self.load()

    def test_array_byte_hash_rejects_repacked_one_ulp_file(self):
        file = self.reference_file()
        u = np.load(file, allow_pickle=False)
        value = u[0, 0, 0, 0]
        u[0, 0, 0, 0] = np.nextafter(value.real, np.inf)+1j*value.imag
        with file.open('wb') as handle:
            np.save(handle, u, allow_pickle=False)
        self.repin(lambda d: d['cases'][self.name]['reference'].update(file_sha256=A.sha256_file(file)))
        with self.assertRaisesRegex(ValueError, 'array byte SHA256'):
            self.load()

    def test_npy_dtype_shape_nonfinite_and_pickle_are_rejected(self):
        file = self.reference_file()
        u = np.load(file, allow_pickle=False)
        raw = file.read_bytes()
        invalid = [u.real.copy(), u[:, :-1].copy(), np.full(u.shape, np.nan, dtype=u.dtype),
                   np.full(u.shape, object(), dtype=object)]
        for bad in invalid:
            with file.open('wb') as handle:
                np.save(handle, bad, allow_pickle=bad.dtype.kind == 'O')
            self.repin(lambda d: d['cases'][self.name]['reference'].update(file_sha256=A.sha256_file(file)))
            with self.assertRaises(ValueError):
                self.load()
            file.write_bytes(raw)
        # Metadata dtype/shape is checked even before opening the NPY.
        self.repin(lambda d: d['cases'][self.name]['reference'].update(dtype='<f8'))
        with self.assertRaises(ValueError):
            self.load()

    def test_unsafe_reference_names_and_symlinks(self):
        self.repin(lambda d: d['cases'][self.name]['reference'].update(filename='../escape.npy'))
        with self.assertRaises(ValueError):
            self.load()
        shutil.copyfile(self.manifest, self.path)
        self.sha = self.pin
        file = self.reference_file()
        outside = self.root/'outside.npy'
        file.rename(outside)
        file.symlink_to(outside)
        with self.assertRaises(ValueError):
            self.load()
        link = self.root/'manifest_alias.json'
        link.symlink_to(self.path)
        with self.assertRaises(ValueError):
            A.read_reference_manifest(link, self.sha)

    def test_output_protection_and_snapshot_schema(self):
        for out in (self.path.parent, self.runs/'reference', self.run):
            with self.assertRaises(ValueError):
                A.build_reference(self.runs, out, self.input_manifest, self.input_pin)
        data = json.loads(self.input_manifest.read_text())
        data['../escape'] = data.pop(next(iter(data)))
        malformed = self.root/'bad_snapshot.json'
        malformed.write_text(json.dumps(data))
        with self.assertRaises(ValueError):
            A.build_reference(self.runs, self.root/'never', malformed, A.sha256_file(malformed))
        self.assertFalse((self.root/'never').exists())

    def test_diagnosis_reports_ulp_and_signed_zero_without_changing_gate(self):
        original = A.Q.setup
        for mode in ('ulp', 'zero'):
            def changed(*args):
                g, m, u, initial = original(*args)
                u = u.copy()
                if mode == 'ulp':
                    value = u[0, 0, 0, 0]
                    u[0, 0, 0, 0] = np.nextafter(value.real, np.inf)+1j*value.imag
                else:
                    u.view(np.uint64)[6, 0, 0, 0] ^= np.uint64(1 << 63)
                return g, m, u, initial

            out = self.root/('diagnostic_'+mode+'.json')
            with mock.patch.object(A.Q, 'setup', side_effect=changed):
                result = A.diagnose(self.run, self.path, self.sha, out)
            self.assertTrue(result['mandatory_reference_match'])
            self.assertFalse(result['comparisons']['reference_regenerated']['bit_equal'])
            self.assertEqual(result['comparisons']['reference_regenerated']['value_equal'], mode == 'zero')
            self.assertTrue(result['regenerated_is_report_only'])
            self.assertEqual(set(result['runtime']), {'python', 'numpy', 'architecture', 'operating_system', 'cpu_model', 'numpy_cpu_features'})
            with self.assertRaises(FileExistsError):
                A.diagnose(self.run, self.path, self.sha, out)
            if mode == 'zero':
                field = result['comparisons']['reference_regenerated']['fields']['bz']
                self.assertGreater(field['signed_zero_differences'], 0)
                self.assertEqual(field['a_value_sha256'], field['b_value_sha256'])
            else:
                field = result['comparisons']['reference_regenerated']['fields']['lnD']
                self.assertGreater(field['value_differences'], 0)

    def test_failed_diagnosis_still_writes_details(self):
        out = self.root/'failure.json'
        result = A.diagnose(self.run, self.path, '0'*64, out)
        self.assertFalse(result['mandatory_reference_match'])
        self.assertEqual(result['errors'][0]['stage'], 'mandatory_reference')
        self.assertTrue(out.is_file())
        file = self.run/'ic/bz.dat'
        bits = np.fromfile(file, dtype='<u8')
        bits[0] ^= np.uint64(1 << 63)
        bits.tofile(file)
        result = A.diagnose(self.run, self.path, self.sha, self.root/'actual_changed.json')
        self.assertFalse(result['mandatory_reference_match'])
        self.assertFalse(result['comparisons']['actual_reference']['bit_equal'])


if __name__ == '__main__':
    unittest.main(verbosity=2)
