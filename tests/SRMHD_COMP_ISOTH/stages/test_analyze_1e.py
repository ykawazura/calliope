#!/usr/bin/env python3
"""Tests of stage 1e with fabricated tables and fields; no Calliope runs.

Run on TSUBAME: python -I test_analyze_1e.py. Checks strict printed-row
comparison, the sole omitted column, first differences, restart validity,
all E3 branches, periodic hole widths and cell ordering, record joins,
filtered RHS decomposition and its density counterpart, zero regularization,
unchanged RegMap evolution, R1 failure gates and the H2/H4 sentence rules.
"""
import json
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_1e as A         # noqa: E402
import diag_stop_a6 as D       # noqa: E402
import gen_ic as G             # noqa: E402
import srmhd_reg as R          # noqa: E402
import srmhd_rhs3d as S3       # noqa: E402


class TableTests(unittest.TestCase):
    def test_strict_strings(self):
        self.assertTrue(A.compare_lines([' 1.0 2'], [' 1.0 2'])['pass_'])
        self.assertFalse(A.compare_lines([' 1.0 2'], [' 1.00 2'])['pass_'])
        self.assertFalse(A.compare_lines(['1.0 2'], [' 1.0 2'])['pass_'])
        r = A.compare_lines(['1 2', '3 4'], ['1 2', '3 5'])
        self.assertEqual((r['row'], r['column']), (2, 2))
        self.assertEqual(r['actual'], '4')
        self.assertEqual(r['expected'], '5')

    def test_only_column_four_omitted(self):
        a = ['0 1 2 100 4 5']
        self.assertTrue(A.compare_lines(a, ['0 1 2 999 4 5'], omit=(4,))['pass_'])
        for col in (1, 2, 3, 5, 6):
            b = a[0].split()
            b[col - 1] = '888'
            r = A.compare_lines(a, [' '.join(b)], omit=(4,))
            self.assertFalse(r['pass_'])
            self.assertEqual(r['column'], col)

    def test_row_count_and_columns(self):
        self.assertFalse(A.compare_lines(['1'], ['1', '2'])['pass_'])
        self.assertFalse(A.compare_lines(['1 2'], ['1'])['pass_'])
        self.assertEqual(A.differing_columns('1 2 3', '1 4 3 5'), [2, 4])

    def test_failure_rows_unordered(self):
        a = ['25 3 1 1 1 0.123', '25 3 2 2 2 0.456']
        b = ['755 3 2 2 2 0.456', '755 3 1 1 1 0.123']
        self.assertTrue(A.compare_lines(a, b, omit=(1,), unordered=True)['pass_'])
        b[0] = b[0].replace('0.456', '0.457')
        self.assertFalse(A.compare_lines(a, b, omit=(1,), unordered=True)['pass_'])

    def test_header_and_md5_prefix(self):
        with tempfile.TemporaryDirectory(prefix='stage1e_test_') as td:
            p = Path(td)
            f = p / 'table'
            f.write_text('# a\n# b\n1 2\n3 4\n')
            h, rows = A.read_text_table(f)
            self.assertEqual(h, ['# a', '# b'])
            self.assertEqual(rows, ['1 2', '3 4'])
            (p / 'a').write_bytes(b'abcdef')
            (p / 'b').write_bytes(b'abcdefghi')
            self.assertEqual(A.md5(p / 'a'), A.md5(p / 'b', 6))
            self.assertIsNone(A.md5(p / 'a', 7))

    def test_restart_gate(self):
        def gate(**kw):
            a = dict(exit_a='exit 0', exit_b='exit 1', tr=7.3, tb=7.3, tref=7.3, dt=0.1,
                     hashes_a={'a': 'same'}, hashes_b={'a': 'same'})
            a.update(kw)
            return A.valid_restart(**a)
        self.assertTrue(gate()['pass_'])
        self.assertFalse(gate(exit_a='exit 1')['pass_'])
        self.assertFalse(gate(tr=7.31)['pass_'])
        self.assertFalse(gate(tb=7.31)['pass_'])
        self.assertFalse(gate(hashes_b={'a': 'different'})['pass_'])
        self.assertFalse(gate(hashes_a={}, hashes_b={})['pass_'])
        self.assertFalse(gate(tr=np.nan)['pass_'])
        r = gate(exit_b='exit 0', hashes_b={'a': 'overwritten'})
        self.assertTrue(r['pass_'])
        self.assertFalse(r['hashes_checked'])

    def test_e2_restart_file_format_and_missing_files(self):
        with tempfile.TemporaryDirectory(prefix='stage1e_test_') as td:
            root = Path(td)
            source, first, second = (root / n for n in ('source', 'ii_a', 'ii_b'))
            for p in (source, first, second):
                p.mkdir()
            dt = 0.1
            for name in ('conservation.dat', 'cfl.dat', 'reg.dat', 'budget.dat'):
                n = 754 if name == 'budget.dat' else 755
                rows = ['%.17e 1 2 3 4 5' % (i*dt) for i in range(n)]
                (source / name).write_text('# header\n' + '\n'.join(rows) + '\n')
                (second / name).write_text('# header\n' + '\n'.join(rows[730:]) + '\n')
            for p, ex in ((first, 'exit 0'), (second, 'exit 1')):
                (p / 'exit_status').write_text(ex)
                (p / 'restart').mkdir()
                (p / 'restart/time.dat').write_text('   tt                            tst\n'
                                                   ' 7.300000000000000000000E+01  7.300000000000000000000E+01\n')
                (p / 'restart/lnD.dat').write_bytes(b'unchanged')
            r = A.check_e2(source, first, second, dt)
            self.assertTrue(r['valid']['pass_'])
            self.assertTrue(all(v['pass_'] for v in r['tables'].values()))
            self.assertFalse(r['pass_'])  # no recovery-failure notice in this fabricated case
            (second / 'restart/lnD.dat').write_bytes(b'different')
            self.assertFalse(A.check_e2(source, first, second, dt)['valid']['pass_'])
            (second / 'reg.dat').unlink()
            self.assertFalse(A.check_e2(source, first, second, dt)['valid']['pass_'])
            self.assertFalse(A.check_e1(source, first)['pass_'])

    def test_e1_prefix_includes_headers_but_not_terminal_rows(self):
        with tempfile.TemporaryDirectory(prefix='stage1e_test_') as td:
            source, first = (Path(td) / n for n in ('source', 'ii_a'))
            for p in (source, first):
                (p / 'out3d').mkdir(parents=True)
            (first / 'exit_status').write_text('exit 0')
            for name in ('conservation.dat', 'cfl.dat', 'reg.dat', 'budget.dat'):
                n = 754 if name == 'budget.dat' else 755
                rows = ['%.17e 1 2 3 4 5' % (i*0.1) for i in range(n)]
                (source / name).write_text('# header\n' + '\n'.join(rows) + '\n')
                count = 731 if name == 'conservation.dat' else 730
                (first / name).write_text('# header\n' + '\n'.join(rows[:count]) + '\n')
            for name in G.NAMES:
                (source / 'out3d' / (name + '.dat')).write_bytes(b'firsttwo')
                (first / 'out3d' / (name + '.dat')).write_bytes(b'firsttwofinal')
            (source / 'out3d/time.dat').write_text('0 0\n41.6 41.6\n')
            (first / 'out3d/time.dat').write_text('0 0\n41.6 41.6\n73.0 73.0\n')
            self.assertTrue(A.check_e1(source, first)['pass_'])
            for name in ('conservation.dat', 'budget.dat'):
                p = first / name
                lines = p.read_text().splitlines()
                lines[-1] = lines[-1].replace(' 3 ', ' 300 ')
                p.write_text('\n'.join(lines) + '\n')
            res = A.check_e1(source, first)
            self.assertTrue(res['pass_'])
            self.assertEqual(res['terminal_differing_columns']['budget.dat']['columns'], [4])
            p = first / 'reg.dat'
            lines = p.read_text().splitlines()
            lines[101] = lines[101].replace(' 1 ', ' 100 ')
            p.write_text('\n'.join(lines) + '\n')
            res = A.check_e1(source, first)
            self.assertFalse(res['pass_'])
            self.assertEqual(res['checks']['reg.dat']['prefix']['row'], 101)
            self.assertEqual(res['checks']['reg.dat']['prefix']['column'], 2)

    def test_e3(self):
        xs = 754/1664
        self.assertEqual(A.classify_e3('exit 1', 'recovery', xs)['class_'], 'same_stop_time')
        self.assertEqual(A.classify_e3('exit 1', 'recovery', xs + 0.009)['class_'], 'same_stop_time')
        self.assertEqual(A.classify_e3('exit 1', 'recovery', xs + 0.011)['class_'], 'unclassified')
        self.assertEqual(A.classify_e3('exit 0', 'other', 0.5)['class_'], 'dt_dependent')
        self.assertEqual(A.classify_e3('exit 0', 'other', 0.49)['class_'], 'unclassified')
        self.assertEqual(A.classify_e3('exit 1', 'closure', xs)['class_'], 'unclassified')
        self.assertEqual(A.classify_e3('timeout', 'other', 0.5)['class_'], 'unclassified')

    def test_relative_pair_matching(self):
        c1 = np.ones((4, 25))
        c1[:, 0] = np.arange(4)*0.1
        c2 = np.ones((7, 25))
        c2[:, 0] = np.arange(7)*0.05
        c2[:, A.CS.COLS['rho_min']] *= 2
        p = A.relative_pairs(c1, c2, 0.1)
        self.assertEqual(p['n_matched'], 4)
        self.assertEqual(p['rho_min_max_rel'], 1)
        self.assertEqual(p['W_max_max_rel'], 0)


class SpatialTests(unittest.TestCase):
    def test_periodic_width(self):
        self.assertEqual(A.hole_width([1, 1, 20, 20, 1], 0, 10), 3)
        self.assertEqual(A.hole_width([1, 1, 1], 0, 10), 3)
        self.assertEqual(A.hole_width([1, 20, 20], 0, 10), 1)
        self.assertEqual(A.hole_width([20, 1, 1], 0, 10), 0)
        self.assertEqual(A.hole_width([20, 1, 1, 20], 1, 10), 2)

    def test_width_axes(self):
        rho = np.full((7, 9, 11), 20.)
        # cell x=0, y=5, z=3: widths x=3 (wrap), y=2, z=1.
        rho[0, 3, 5] = 1
        rho[6, 3, 5] = rho[1, 3, 5] = 2
        rho[0, 3, 6] = 2
        self.assertEqual(A.hole_widths(rho, (0, 5, 3)), [3, 2, 1])

    def test_join(self):
        a = np.array([0., 416., 730.])*0.1
        b = np.arange(730, 756)*0.1
        rows = A.join_records(a, b, 0.1)
        self.assertEqual(len(rows), 25)
        self.assertEqual(rows[0], (730, 0, 2))
        self.assertEqual(rows[1], (731, 1, 1))
        self.assertEqual(rows[-1], (754, 1, 24))
        self.assertEqual(A.join_records([], [], 0.1), [])
        with self.assertRaises(ValueError):
            A.join_records([], [73.1001], 0.1)
        self.assertEqual([r[0] for r in A.join_records([73.0], [73.2], 0.1)], [730, 732])

    def test_h2(self):
        row = dict(interpret=True, dist_rho=2, widths=[3, 3, 3])
        self.assertTrue(A.classify_h2(row)['matches'])
        self.assertFalse(A.classify_h2(dict(row, dist_rho=3))['matches'])
        self.assertFalse(A.classify_h2(dict(row, widths=[3, 4, 3]))['matches'])
        self.assertFalse(A.classify_h2(dict(row, interpret=False))['interpret'])
        self.assertFalse(A.classify_h2(None)['interpret'])

    def test_h4(self):
        self.assertEqual(A.classify_h4([0.1, 2, 0.3, 0.2], True)['dominant'], 'heat')
        self.assertIn('矛盾しない', A.classify_h4([0.1, 2, 0.3, 0.2], True)['sentence'])
        self.assertIn('1 以下', A.classify_h4([0.1, 1, 0.3, 0.2], True)['sentence'])
        self.assertIn('矛盾する', A.classify_h4([0.1, 2, 0.3, -3], True)['sentence'])
        self.assertIn('再現しなかった', A.classify_h4([0.1, 2, 0.3, 0.2], False)['sentence'])
        self.assertIsNone(A.classify_h4([np.nan]*4, True)['dominant'])

    def test_r1_gate(self):
        target = dict(cause='recovery', step=755, stage=3,
                      cells=np.array([[1, 2, 3], [2, 3, 4]]), n_points=2, n_listed=2)
        stop = dict(step=755, stage=3)
        fail = dict(kind='recovery', cells=target['cells'][::-1] - 1)
        self.assertTrue(A.r1_matches(stop, fail, target))
        self.assertFalse(A.r1_matches(dict(step=754, stage=3), fail, target))
        self.assertFalse(A.r1_matches(dict(step=755, stage=2), fail, target))
        self.assertFalse(A.r1_matches(stop, dict(fail, cells=np.array([[1, 2, 3]])), target))
        self.assertFalse(A.r1_matches(stop, dict(fail, kind='closure'), target))
        self.assertFalse(A.r1_matches(None, fail, target))


class DecompositionTests(unittest.TestCase):
    def setUp(self):
        self.g = G.Grid(12, 12, 12)
        g = self.g
        z = np.zeros((g.nlx, g.nlz, g.nly))
        rho = np.exp(1.2*np.cos(g.X) + 0.8*np.sin(g.Y))
        v = (0.10 + 0.03*np.sin(g.Z), 0.08*np.cos(g.X), 0.02*np.sin(g.Y))
        B = (0.1*np.sin(g.Z), 0.1*np.cos(g.X), z + 1)
        lk, sk, bk = G.state_from_prim(g, 0.01, rho, v, B)
        self.u = np.array([lk] + list(sk) + list(bk))
        self.foci = [(0, 1, 2), (3, 4, 5)]

    def test_decomposition_closes(self):
        m = A.RegDiagMap(self.g, 0.01, S3.hyper(0.02), foci=self.foci, **R.parse_cand('RJD'))
        p = m.prim(m.filter_state(self.u))
        r = m.rhs(p)
        v = m.log[-1]['vals']
        self.assertEqual(v.shape, (3, len(A.RV)))
        self.assertGreater(np.abs(r['reg']).max(), 0)
        for j, c in enumerate(m.log[-1]['cells']):
            vv = np.array([D.at(x, c) for x in p['v']])
            n = vv/np.linalg.norm(vv)
            exp = sum(D.at(self.g.ifft((m.mask if m.filt_on[i + 1] else 1)*r['exp'][i + 1]), c)*n[i]
                      for i in range(3))
            fields = [A.RV.index(k + '_par') for k in A.PARTS if k != 'diss']
            self.assertAlmostEqual(float(v[j, fields].sum()), exp, delta=1e-12*max(1, abs(exp)))
            total_ln = D.at(self.g.ifft(m.lfilt*r['exp'][0]), c)
            self.assertAlmostEqual(v[j, A.RV.index('dlnD')] + v[j, A.RV.index('dlnD_reg')],
                                   total_ln, delta=1e-12*max(1, abs(total_ln)))
        parts, lnd = A.normalized(v, 0.01)
        self.assertEqual(parts.shape, (3, 4))
        self.assertEqual(lnd.shape, (3, 3))
        np.testing.assert_allclose(parts.sum(-1), 0.01*(v[:, A.RV.index('flux_par')]
                                   + v[:, A.RV.index('heat_par')] + v[:, A.RV.index('diss_par')]
                                   + v[:, A.RV.index('reg_par')])/v[:, A.RV.index('Spar')], rtol=1e-14, atol=1e-14)

    def test_zero_regularization(self):
        a = A.RegDiagMap(self.g, 0.01, S3.hyper(0.02), foci=self.foci)
        b = D.DiagMap(self.g, 0.01, S3.hyper(0.02), foci=self.foci)
        pa, pb = a.prim(self.u), b.prim(self.u)
        ra, rb = a.rhs(pa), b.rhs(pb)
        np.testing.assert_array_equal(ra['exp'], rb['exp'])
        np.testing.assert_array_equal(a.log[-1]['vals'][:, :-2], b.log[-1]['vals'])
        np.testing.assert_array_equal(a.log[-1]['vals'][:, -2:], 0)

    def test_evolution_is_regmap(self):
        a = A.RegDiagMap(self.g, 0.01, S3.hyper(0.02), foci=self.foci, **R.parse_cand('RJD'))
        b = R.RegMap(self.g, 0.01, S3.hyper(0.02), **R.parse_cand('RJD'))
        ua = a.filter_state(self.u)
        ub = b.filter_state(self.u)
        pa, pb = a.prim(ua), b.prim(ub)
        na, _ = a.step(pa, 0.0, 1e-4, budget=False)
        nb, _ = b.step(pb, 0.0, 1e-4, budget=False)
        np.testing.assert_array_equal(na, nb)
        self.assertEqual([e['stage'] for e in a.log], [1, 2, 3])

    def test_series_schema(self):
        arr = dict(a=np.array([np.nan, 1, 2]), b=np.empty((0, 2, 4)), c=np.array([True, False]))
        checks = A.series_checks(arr)
        self.assertEqual(checks['a'], dict(shape=[3], finite=2, min=1., max=2.))
        self.assertEqual(checks['b']['shape'], [0, 2, 4])
        self.assertIsNone(checks['b']['min'])
        self.assertEqual(checks['c']['finite'], 2)
        json.dumps(A.V.jf(checks), allow_nan=False)
        q = A.log_arrays([], 3, 0.1)
        self.assertEqual(q['parts'].shape, (0, 3, 4))
        self.assertEqual(q['cells'].shape, (0, 3, 3))


if __name__ == '__main__':
    unittest.main(verbosity=2)
