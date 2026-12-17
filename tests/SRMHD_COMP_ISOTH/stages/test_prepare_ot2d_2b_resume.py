#!/usr/bin/env python3
"""Resume integrity checks with no native executable or scheduler."""
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent))
import prepare_ot2d_2b_resume as R


class ResumeTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.runs = self.root/'runs'
        self.runs.mkdir()
        self.names = [f'{c}_e{e}_N{n}_{r}' for n in (256, 128) for e in ('005', '01')
                      for c in ('sr', 'parent') for r in ('coarse', 'half')]
        for name in self.names:
            (self.runs/name).mkdir()
        self.ref = self.root/'reference.json'
        self.ref.write_text('{}\n')
        self.refsha = R.sha(self.ref)
        first = self.runs/self.names[0]
        (first/'postcheck_2b.json').write_text('{"pass_":false}\n')
        (first/'calliope.out.std').write_text('original raw output\n')
        self.record = dict(schema=R.SCHEMA, cases=self.names, completed=self.names[:1],
                           remaining=self.names[1:], source_job=9709723,
                           verification='completed_posthoc_remaining_prospective',
                           reference_manifest=str(self.ref), reference_manifest_sha256=self.refsha,
                           protocol_sha256='p', completed_files={})
        self.saved = dict(pass_=True, input=dict(reference=dict(manifest_sha256=self.refsha)))
        (first/R.POST).write_text(json.dumps(self.saved))
        self.record['completed_files'][self.names[0]] = R.snapshot(first)
        self.manifest = self.root/'resume.json'
        self.save()

    def tearDown(self):
        self.tmp.cleanup()

    def save(self):
        self.manifest.write_text(json.dumps(self.record))
        self.digest = R.sha(self.manifest)

    def verify(self):
        with mock.patch.object(R, '_bindings', return_value=(self.runs, {'protocol_sha256': 'p'}, self.names)), \
                mock.patch('analyze_ot2d_2b_runs.check_run', return_value=self.saved):
            return R.verify_resume(self.runs, self.manifest, self.digest, self.ref, self.refsha)

    def test_valid_skip_one_and_original_false_unchanged(self):
        before = R.snapshot(self.runs/self.names[0])
        self.assertEqual(self.verify(), [str(self.runs/n) for n in self.names[1:]])
        self.assertEqual(before, R.snapshot(self.runs/self.names[0]))
        self.assertFalse(json.loads((self.runs/self.names[0]/'postcheck_2b.json').read_text())['pass_'])

    def test_wrong_pin_and_manifest_alias_reject(self):
        for digest in ('0'*64, 'no-sha', None):
            with self.assertRaises(ValueError):
                R.read_resume_manifest(self.manifest, digest)
        alias = self.root/'alias'
        alias.symlink_to(self.manifest)
        with self.assertRaises(ValueError):
            R.read_resume_manifest(alias, self.digest)

    def test_prefix_order_and_empty_or_duplicate_reject(self):
        for completed, remaining in (([], self.names), (self.names, []),
                                     (self.names[:1], list(reversed(self.names[1:])))):
            changed = dict(self.record, completed=completed, remaining=remaining)
            self.manifest.write_text(json.dumps(changed))
            with self.assertRaises(ValueError):
                R.read_resume_manifest(self.manifest, R.sha(self.manifest))

    def test_completed_raw_change_or_addition_reject(self):
        first = self.runs/self.names[0]
        for p in (first/'calliope.out.std', first/'new_output'):
            old = p.read_bytes() if p.exists() else None
            p.write_text('changed\n')
            with self.assertRaisesRegex(ValueError, 'raw outputs changed'):
                self.verify()
            if old is None:
                p.unlink()
            else:
                p.write_bytes(old)

    def test_remaining_partial_or_dangling_alias_reject(self):
        run = self.runs/self.names[1]
        for name in R.OUTPUTS:
            p = run/name
            p.symlink_to(run/'absent')
            with self.assertRaisesRegex(ValueError, 'execution output'):
                self.verify()
            p.unlink()

    def test_completed_reference_recheck_failure_reject(self):
        with mock.patch.object(R, '_bindings', return_value=(self.runs, {'protocol_sha256': 'p'}, self.names)), \
                mock.patch('analyze_ot2d_2b_runs.check_run', return_value={'pass_': False}):
            with self.assertRaisesRegex(ValueError, 'no longer holds'):
                R.verify_resume(self.runs, self.manifest, self.digest, self.ref, self.refsha)

    def test_reference_binding_and_protocol_reject(self):
        for key, value in (('reference_manifest_sha256', 'f'*64), ('protocol_sha256', 'changed'),
                           ('cases', list(reversed(self.names)))):
            old = self.record[key]
            self.record[key] = value
            self.save()
            with self.assertRaises(ValueError):
                self.verify()
            self.record[key] = old

    def test_prepare_refuses_original_or_existing_sidecar_before_writing(self):
        with mock.patch.object(R, '_bindings', return_value=(self.runs, {'protocol_sha256': 'p'}, self.names)):
            with self.assertRaisesRegex(ValueError, 'already exists'):
                R.prepare_resume(self.runs, self.ref, self.refsha, self.root/'new.json', 9709723)
        self.assertFalse((self.root/'new.json').exists())

    def test_prepare_adds_only_new_sidecar_and_manifest(self):
        first = self.runs/self.names[0]
        (first/R.POST).unlink()
        before = R.snapshot(first)
        def writer(result, run, out=None, **kwargs):
            with Path(out).open('x') as handle:
                handle.write(json.dumps(result))
        with mock.patch.object(R, '_bindings', return_value=(self.runs, {'protocol_sha256': 'p'}, self.names)), \
                mock.patch('analyze_ot2d_2b_runs.check_run', return_value=self.saved), \
                mock.patch('analyze_ot2d_2b_runs.write_postcheck', side_effect=writer):
            record, digest = R.prepare_resume(self.runs, self.ref, self.refsha, self.root/'new.json', 9709723)
        self.assertEqual(record['completed'], self.names[:1])
        self.assertEqual(record['remaining'], self.names[1:])
        self.assertEqual(digest, R.sha(self.root/'new.json'))
        self.assertEqual(set(R.snapshot(first))-set(before), {R.POST})
        self.assertTrue(all(R.sha(first/p)==h for p,h in before.items()))

    def test_orphan_table_rejects_freshness(self):
        (self.runs/self.names[1]/'cfl.dat').write_text('partial table')
        with self.assertRaisesRegex(ValueError, 'noninput'):
            self.verify()

    def test_missing_manifest_parent_cannot_create_sidecar(self):
        first = self.runs/self.names[0]
        (first/R.POST).unlink()
        before = R.snapshot(first)
        with mock.patch.object(R, '_bindings', return_value=(self.runs, {'protocol_sha256': 'p'}, self.names)), \
                mock.patch('analyze_ot2d_2b_runs.check_run') as checker:
            with self.assertRaisesRegex(ValueError, 'parent directory'):
                R.prepare_resume(self.runs, self.ref, self.refsha, self.root/'absent'/'resume.json', 9709723)
        checker.assert_not_called()
        self.assertEqual(R.snapshot(first), before)


if __name__ == '__main__':
    unittest.main()
