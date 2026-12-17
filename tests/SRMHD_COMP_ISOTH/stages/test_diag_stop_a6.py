#!/usr/bin/env python3
"""Check diag_stop_a6.py on fabricated fields and a fabricated run (no Calliope run).

    python3 test_diag_stop_a6.py WORK        (WORK: an empty or absent directory)

Checked:
  calibration  the values of the README (#### 停止の原因の切り分け) through RecordDiag, on states of
               gen_ic.state_from_prim on a 64^3 grid (k_c = 21) with v = 0 and B = (0, 0, 1), so that rho = D and
               ln rho = ln D varies along one axis only: J, N_ext and HP_lnD of the seven fields of the README (to the
               3 decimals written there), each varied along x, y and z with the focus at a cell whose ix, iy and iz
               differ; the axis of the largest J_rho is the axis of the variation, and J and N_ext are 0 on the
               others;
  rules        the Gaussian hole of width 4 and depth 5 (rho_min = e^-5): (b0) and (b), not (a) or (c); the tanh front
               of width 0.25 with v_x = -0.05 tanh((x - x_c)/2) (compressive at the front, B = (0, 0, 10)): (a), not (b0)
               or (c); the step cut at k_c: (c), not (a);
  cells        at and cell_of on an array (nx, nz, ny) = (6, 5, 7) that encodes (ix, iy, iz); cut and cube against
               direct periodic indexing; chebyshev; clusters (a periodic wrap, a chain, a duplicate, the order);
  parsing      fabricated calliope.out.std and failure files (recovery on two ranks, closure, invalid state) parsed
               by failure_points as analyze_a6.stop_info parses them (step, stage, n_points, n_listed, cells, D, W);
  DiagMap      one step of DiagMap equals one step of Map bitwise (the second step of the run below); its log has the stages 1, 2, 3 with finite values,
               q at the focus equals Map.rhs q at the array index, and den at the focus equals den on the grid; a
               uniform D = 1, B = 0 with S_x = 1e10 at one cell stops the recovery at that cell only (kind
               recovery: at theta = 1, W = 2e9 and the recovered v_x rounds to 1);
  run          a fabricated hot_A1_N32_f1 (theta = 1, A = 1, dt = T_A/(13 N)): records of Map at the time indices
               0..7 (chunk_1/out3d has 0..3, out3d has 3..7, so one duplicate), conservation.dat of the rows of Map
               (0..6), and a stop of the code at step 8 by check_state with s_abort set between the largest |ln D|
               of the stages before (8, k) and that of (8, k), with its "invalid state" lines. diag_run with that
               s_abort: 8 records, the judged ones are those with max |ln D| <= s_abort; glob (rho_min, W_max, D_min)
               equals Map.monitors; the first focus is argmax W; the replay starts from n = 4, its states equal the
               records bitwise, its rows equal conservation.dat (1e-15), it stops at step 8 stage k with the points
               of the map, which equal the points of the code (same = near = their number).
Exit code 0 only if every check passes. Imports analyze_a6 (mpmath), so it runs on macmini.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_a6 as AN           # noqa: E402
import check_stop_a6 as CS        # noqa: E402
import diag_stop_a6 as DS         # noqa: E402
import gen_a6 as G6               # noqa: E402
import gen_ic as G                # noqa: E402
import srmhd_rhs3d as S3          # noqa: E402
import test_analyze_a4a5 as TA    # noqa: E402

FAILS = []


def check(name, ok, detail=''):
    print('%s  %s  %s' % ('PASS' if ok else 'FAIL', name, detail), flush=True)
    if not ok:
        FAILS.append(name)


# ---------------------------------------------------------------- calibration and rules

NC = 64
KC = 21
TOL3 = 5e-4 + 1e-12      # the README values have 3 decimals (2.0625 is written 2.062)
CAL = [  # (name, profile, focus, J, N_ext or None, HP) of the README
    ('Gauss width 4', lambda x: -5*np.exp(-0.5*((x - 32)/4)**2), 32, 0.742, 1, 0.000),
    ('Gauss width 2', lambda x: -5*np.exp(-0.5*((x - 32)/2)**2), 32, 1.409, None, 0.006),
    ('Gauss width 1', lambda x: -5*np.exp(-0.5*((x - 32)/1)**2), 32, 2.356, None, 0.189),
    ('tanh width 1', lambda x: 1.5*np.tanh((x - 32.5)/1), 32, 1.386, 0, 0.022),
    ('tanh width 0.25', lambda x: 1.5*np.tanh((x - 32.5)/0.25), 32, 2.892, 0, 0.112),
    ('step cut at k_c', lambda x: trunc(np.where((x >= 16) & (x < 48), 1.5, -1.5), KC), 16, 2.062, 4, 0.088),
    ('step cut at 13', lambda x: trunc(np.where((x >= 16) & (x < 48), 1.5, -1.5), 13), 16, 1.313, 2, 0.027),
]


def trunc(f, kmax):
    k = np.fft.fftfreq(len(f), 1/len(f))
    fk = np.fft.fft(f)
    fk[np.abs(k) > kmax] = 0
    return np.real(np.fft.ifft(fk))


def along(g, prof, axis):
    """A real array (nlx, nlz, nly) equal to prof(index) along x (0), y (1) or z (2)."""
    p = prof(np.arange(g.nlx, dtype=float))
    if axis == 0:
        return np.broadcast_to(p[:, None, None], (g.nlx, g.nlz, g.nly)).copy()
    if axis == 1:
        return np.broadcast_to(p[None, None, :], (g.nlx, g.nlz, g.nly)).copy()
    return np.broadcast_to(p[None, :, None], (g.nlx, g.nlz, g.nly)).copy()


def focus_cell(c, axis):
    other = (5, 9)
    cell = [other[0], other[1]]
    cell.insert(axis, c)
    return tuple(cell)


def test_calibration():
    g = G.Grid(NC, NC, NC)
    th = 0.01
    rd = DS.RecordDiag(g, th, KC)
    zero = np.zeros((g.nlx, g.nlz, g.nly))
    res = {}
    for name, prof, c, J, nx, hp in CAL:
        for axis in range(3):
            lnr = along(g, prof, axis)
            lk, sk, bk = G.state_from_prim(g, th, np.exp(lnr), (zero, zero, zero), (zero, zero, zero + 1.0))
            u = np.array([lk] + list(sk) + list(bk))
            f = rd.fields(u)
            cell = focus_cell(c, axis)
            pv, cuts, Jm, NX, HP, ratio, dev = rd.focus(f, cell)
            others = [a for a in range(3) if a != axis]
            ok = (f['judged'] and abs(Jm[axis, 0] - J) <= TOL3 and abs(Jm[axis, 1] - J) <= TOL3
                  and (nx is None or NX[axis] == nx) and abs(HP[0] - hp) <= TOL3
                  and int(np.argmax(Jm[:, 0])) == axis and all(Jm[a, 0] < 1e-12 and NX[a] == 0 for a in others)
                  and np.abs(cuts[axis, 0] - DS.cut(lnr, cell, axis)).max() <= 1e-12)
            check('calibration %s along %s' % (name, 'xyz'[axis]), ok,
                  'J %.4f (%.3f), N_ext %d (%s), HP %.4f (%.3f), J others %s' % (
                      Jm[axis, 0], J, NX[axis], nx, HP[0], hp, Jm[others, 0]))
            res[name, axis] = (Jm, NX, HP, ratio, pv)
    return res


def test_rules(res):
    Jm, NX, HP, ratio, pv = res['Gauss width 4', 1]
    r = DS.rules(Jm, NX, HP, ratio, pv[2])
    check('rules Gauss hole: (b0), (b), not (a), not (c)', r['b0'] and r['b'] and not r['a'] and not r['c'],
          'rho %.3e %s' % (pv[2], r))
    Jm, NX, HP, ratio, pv = res['step cut at k_c', 2]
    r = DS.rules(Jm, NX, HP, ratio, pv[2])
    check('rules step cut at k_c: (c), not (a)', r['c'] and not r['a'] and not r['b0'], str(r))
    # tanh front with a compressive v
    g = G.Grid(NC, NC, NC)
    th = 0.01
    rd = DS.RecordDiag(g, th, KC)
    zero = np.zeros((g.nlx, g.nlz, g.nly))
    lnr = along(g, lambda x: 1.5*np.tanh((x - 32.5)/0.25), 0)
    vx = along(g, lambda x: -0.05*np.tanh((x - 32.5)/2), 0)
    lk, sk, bk = G.state_from_prim(g, th, np.exp(lnr), (vx, zero, zero), (zero, zero, zero + 10.0))
    f = rd.fields(np.array([lk] + list(sk) + list(bk)))
    cell = focus_cell(32, 0)
    pv, cuts, Jm, NX, HP, ratio, dev = rd.focus(f, cell)
    r = DS.rules(Jm, NX, HP, ratio, pv[2])
    check('rules tanh front with compression: (a), not (b0), not (c)', f['judged'] and r['a'] and not r['b0']
          and not r['c'], 'ratio %.3f J_rho %.3f N_ext %s %s' % (ratio, r['J_rho'], NX, r))


# ---------------------------------------------------------------- cells and clusters

def test_cells():
    nx, ny, nz = 6, 7, 5
    ix, iz, iy = np.meshgrid(np.arange(nx), np.arange(nz), np.arange(ny), indexing='ij')
    f = ix + 100*iy + 10000*iz
    cells = [(0, 0, 0), (5, 6, 4), (2, 3, 1), (4, 0, 3)]
    check('at', all(DS.at(f, c) == c[0] + 100*c[1] + 10000*c[2] for c in cells))
    check('cell_of', all(DS.cell_of(int(np.argmax(f == c[0] + 100*c[1] + 10000*c[2])), f.shape) == c for c in cells))
    o = np.arange(-8, 9)
    c = (2, 3, 1)
    ok = (np.array_equal(DS.cut(f, c, 0), (c[0] + o) % nx + 100*c[1] + 10000*c[2])
          and np.array_equal(DS.cut(f, c, 1), c[0] + 100*((c[1] + o) % ny) + 10000*c[2])
          and np.array_equal(DS.cut(f, c, 2), c[0] + 100*c[1] + 10000*((c[2] + o) % nz)))
    check('cut along x, y, z (periodic)', ok)
    q = DS.cube(f, c, 2)
    oc = np.arange(-2, 3)
    want = (((c[0] + oc) % nx)[:, None, None] + 100*((c[1] + oc) % ny)[None, None, :]
            + 10000*((c[2] + oc) % nz)[None, :, None])
    check('cube (periodic)', np.array_equal(q, want))
    d = DS.chebyshev([(0, 0, 0)], [(5, 6, 4), (3, 0, 0), (1, 2, 2)], (nx, ny, nz))
    check('chebyshev (periodic)', d.tolist() == [[1, 3, 2]], str(d))
    sh = (32, 32, 32)
    pts = [(20, 20, 20), (10, 10, 13), (0, 5, 5), (31, 5, 5), (1, 6, 4), (10, 10, 10), (12, 10, 10), (14, 11, 10),
           (20, 20, 20)]
    gr = DS.clusters(np.array(pts), sh)
    want = [[(0, 5, 5), (1, 6, 4), (31, 5, 5)], [(10, 10, 10), (12, 10, 10), (14, 11, 10)], [(10, 10, 13)],
            [(20, 20, 20)]]
    check('clusters (wrap, chain, duplicate, order)', [[tuple(x) for x in a] for a in gr] == want,
          str([a.tolist() for a in gr]))


# ---------------------------------------------------------------- parsing

HEAD_REC = '# step t ix iy iz x y z status nit res D Sx Sy Sz Bx By Bz y(=W^2-1 at the end)\n'
HEAD_CLO = '# step t ix iy iz x y z den q D rho W vabs\n'


def rec_row(step, t, c, D, S, B, y):
    return ('%8d %.15e %6d %6d %6d %.6e %.6e %.6e superluminal %4d %.6e %.15e %.6e %.6e %.6e %.6e %.6e %.6e %.6e\n'
            % (step, t, c[0], c[1], c[2], 0.1, 0.2, 0.3, 7, 1e-3, D, S[0], S[1], S[2], B[0], B[1], B[2], y))


def test_parsing(work):
    run = work / 'parse_rec'
    run.mkdir(parents=True)
    (run / 'calliope.out.std').write_text(
        'some output\n[proc      1] ABORT: recovery failed at        3 points (step       56, stage  2)\n'
        '[proc      0] ABORT: recovery failed at        3 points (step       56, stage  2)\n')
    (run / 'recovery_fail_p0.dat').write_text(
        HEAD_REC + rec_row(56, 0.43, (34, 58, 40), 0.1142, (4e7, 1e6, 0), (1, 2, 3), 6.09e15)
        + rec_row(56, 0.43, (35, 58, 40), 0.2, (1e7, 0, 0), (1, 0, 3), 1e14)
        + '#          2 failures on this rank (at most 100 listed)\n')
    (run / 'recovery_fail_p1.dat').write_text(
        HEAD_REC + rec_row(56, 0.43, (3, 4, 5), 0.3, (0, 2e7, 0), (0, 0, 3), 4e14)
        + '#          1 failures on this rank (at most 100 listed)\n')
    fp = DS.failure_points(run)
    found, notes, info = AN.stop_info(run, 'aborted')
    ok = (found and fp['cause'] == info['cause'] == 'recovery' and fp['step'] == info['step'] == 56
          and fp['stage'] == info['stage'] == 2 and fp['n_points'] == info['n_points'] == 3
          and fp['n_listed'] == info['n_listed'] == 3
          and fp['cells'].tolist() == [x['cell'] for x in info['rows']]
          and np.allclose(fp['vals'][:, 0], [x['D'] for x in info['rows']], rtol=1e-15, atol=0)
          and np.allclose(fp['vals'][:, 3], [x['W'] for x in info['rows']], rtol=1e-15, atol=0)
          and abs(fp['vals'][0, 1] - math.hypot(4e7, 1e6)) <= 1e-8*4e7 and abs(fp['vals'][0, 2] - math.sqrt(14)) < 1e-12)
    check('parsing recovery (two ranks) as analyze_a6', ok, '%s %s' % (fp['cells'].tolist(), notes))

    run = work / 'parse_clo'
    run.mkdir()
    (run / 'calliope.out.std').write_text('[proc      0] ABORT: closure of q failed at        1 points (step      9, '
                                          'stage  3)\n')
    (run / 'closure_fail_p0.dat').write_text(HEAD_CLO + '%8d %.15e %6d %6d %6d 0.1 0.2 0.3 %.6e %.6e %.6e %.6e %.6e %.6e\n'
                                             % (9, 0.1, 7, 8, 9, -0.5, 3.0, 0.01, 0.02, 50.0, 0.9998)
                                             + '#          1 failures on this rank (at most 100 listed)\n')
    fp = DS.failure_points(run)
    found, notes, info = AN.stop_info(run, 'aborted')
    ok = (found and fp['cause'] == info['cause'] == 'closure' and fp['step'] == 9 and fp['stage'] == 3
          and fp['cells'].tolist() == [[7, 8, 9]] and fp['vals'].tolist() == [[0.01, -0.5, 3.0, 50.0]])
    check('parsing closure as analyze_a6', ok, '%s %s' % (fp['vals'].tolist(), notes))

    run = work / 'parse_bad'
    run.mkdir()
    lines = ''.join('[proc      4] invalid state at t =   3.9760936215397193E+00, step        252, stage  2: '
                    'lnD(ix, iy, iz) = (%8d,%8d,%8d) =  %.16E\n' % (c + (v,))
                    for c, v in (((21, 2, 7), -202.87), ((21, 3, 7), -150.0), ((22, 2, 7), -101.0)))
    (run / 'calliope.out.std').write_text(lines + '[proc      4]          3 invalid values on this rank (at most 20 '
                                          'printed)\n[proc      4] ABORT: non-finite value or |ln D| > s_abort\n')
    fp = DS.failure_points(run)
    found, notes, info = AN.stop_info(run, 'aborted')
    ok = (found and fp['cause'] == info['cause'] == 'invalid_state' and fp['step'] == info['step'] == 252
          and fp['stage'] == info['stage'] == 2 and fp['n_points'] == info['n_points'] == 3
          and fp['cells'].tolist() == [x['cell'] for x in info['rows']] == [[21, 2, 7], [21, 3, 7], [22, 2, 7]]
          and fp['vals'][:, 0].tolist() == [x['value'] for x in info['rows']] and fp['fields'] == ['lnD'])
    check('parsing invalid state as analyze_a6', ok, str(fp['cells'].tolist()))


# ---------------------------------------------------------------- DiagMap and a fabricated run

N, TH, A = 32, 1.0, 1.0


class Probe(S3.Map):
    """Map that keeps the real ln D of every stage."""

    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self.lnD = []

    def prim(self, u):
        self.lnD.append(self.real(u)[0])
        return super().prim(u)


def test_diagmap(g, u0, info, dt):
    """From the state after one step of Map (v = 0 in u0 leaves v/|v| undefined)."""
    m = S3.Map(g, TH, S3.hyper(info['c_h']))
    foc = (3, 7, 11)
    dm = DS.DiagMap(g, TH, S3.hyper(info['c_h']), foci=[foc])
    ua, _ = m.step(m.prim(u0), 0.0, dt, budget=False)
    p = m.prim(ua)
    u1, _ = m.step(p, dt, dt, budget=False)
    dm.stage = 0
    pd = dm.prim(ua)
    u1d, _ = dm.step(pd, dt, dt, budget=False)
    check('DiagMap.step equals Map.step bitwise', np.array_equal(u1, u1d))
    lg = dm.log
    ok = ([e['stage'] for e in lg] == [1, 2, 3] and all(e['ok'] for e in lg)
          and all(np.isfinite(e['vals']).all() for e in lg) and all(e['cells'][0] == foc for e in lg))
    check('DiagMap log: stages 1, 2, 3, finite values at the foci', ok)
    r = m.rhs(p)
    _, rS, _ = S3.drho_dU(m.h, p['rho'], p['v'], p['B'], p['W'])
    v = p['v']
    den = 1.0 + TH*p['W']**2*(v[0]*rS[0] + v[1]*rS[1] + v[2]*rS[2])
    i = (foc[0], foc[2], foc[1])
    e = lg[0]['vals'][0]
    iw = np.unravel_index(np.argmax(p['W']), p['W'].shape)
    ok = (abs(e[DS.RV.index('q')] - r['q'][i]) <= 1e-14*abs(r['q']).max()
          and abs(e[DS.RV.index('den')] - den[i]) <= 1e-14 and e[DS.RV.index('W')] == p['W'][i]
          and lg[0]['cells'][1] == (int(iw[0]), int(iw[2]), int(iw[1])))
    check('DiagMap values: q and den at the focus, argmax W cell', ok,
          'q %.6e/%.6e den %.15f/%.15f' % (e[DS.RV.index('q')], r['q'][i], e[DS.RV.index('den')], den[i]))
    # A controlled unmagnetized state: the original turbulent B and transverse S
    # can round |v| just below 1 even at S_x = 1e10, so they do not force failure.
    w = np.zeros_like(m.real(ua))
    w[1][i] = 1e10
    u = np.array([g.fft(x) for x in w])
    dm2 = DS.DiagMap(g, TH, S3.hyper(info['c_h']))
    try:
        dm2.prim(u)
        stopped = False
    except S3.MapError:
        stopped = True
    f = dm2.fail
    check('DiagMap recovery stop at the cell (3, 7, 11) only', stopped and f['kind'] == 'recovery'
          and f['cells'].tolist() == [list(foc)] and abs(f['vals'][0, 1] - 1e10) < 1e3,
          str(f['cells'].tolist() if f else None))


def test_run(work, g, u0, info, dt):
    run = work / 'hot_A1_N32_f1'
    run.mkdir()
    pr = Probe(g, TH, S3.hyper(info['c_h']))
    states, rows, ts = [u0], [], [0.0]
    u, tt, M0 = u0, 0.0, None
    for n in range(8):
        p = pr.prim(u)
        mo = pr.monitors(p)
        M0 = mo['M'] if M0 is None else M0
        rows.append(pr.cons_row(tt, dt, mo, M0))
        u, _ = pr.step(p, tt, dt, budget=False)
        tt = tt + dt
        states.append(u)
        ts.append(tt)
    pr.prim(u)                                   # stage 1 of step 9
    mx = [float(np.abs(x).max()) for x in pr.lnD]
    k = next((s for s in (1, 2, 3) if mx[3*7 + s - 1] > max(mx[:3*7 + s - 1])), None)
    if k is None:
        check('fabricated run: a stage of step 8 with the largest max |ln D| so far', False, str(mx))
        return
    j = 3*7 + k - 1
    s_abort = 0.5*(max(mx[:j]) + mx[j])
    lnD = pr.lnD[j]
    idx = np.argwhere(np.abs(lnD) > s_abort)
    code = [(int(a[0]), int(a[2]), int(a[1])) for a in idx]
    for d, a, b in ((run / 'chunk_1' / 'out3d', 0, 4), (run / 'out3d', 3, 8)):
        TA.write_out3d(d, ts[a:b], states[a:b])
        np.savetxt(d / 'time.dat', np.column_stack([ts[a:b], ts[a:b]]), fmt='%30.21E')     # tsc = t (Probe.step)
    np.savetxt(run / 'conservation.dat', np.array(rows[:7]), fmt='%.17e', header='h1\nh2')
    cj = dict(info, grid=[N, N, N], dt=dt, nstep=26*N, case=run.name, state='hot', N=N, f=1)
    (run / 'case.json').write_text(json.dumps(cj, default=lambda x: x.item()))
    (run / 'calliope.out.std').write_text(''.join(
        '[proc      0] invalid state at t =   %.16E, step %10d, stage %2d: lnD(ix, iy, iz) = (%8d,%8d,%8d) =  %.16E\n'
        % (7*dt, 8, k, c[0] + 1, c[1] + 1, c[2] + 1, lnD[c[0], c[2], c[1]]) for c in code[:20])
        + '[proc      0] %10d invalid values on this rank (at most 20 printed)\n' % len(code)
        + '[proc      0] ABORT: non-finite value or |ln D| > s_abort\n')
    meta, o = DS.diag_run(run, s_abort=s_abort)
    check('fabricated run: stop of the code parsed (step 8, stage %d, %d points)' % (k, len(code)),
          meta['cause'] == 'invalid_state' and meta['S'] == 8 and meta['stage'] == k and meta['n_points'] == len(code))
    jd = [mx[3*n] <= s_abort for n in range(8)]
    check('records: 8, judged where max |ln D| <= s_abort', len(o['t']) == 8 and o['judged'].tolist() == jd
          and o['n'].tolist() == list(range(8)), '%s %s' % (o['judged'].tolist(), jd))
    ok = True
    for n in range(8):
        if not jd[n]:
            continue
        p = pr.prim(states[n])
        mo = pr.monitors(p)
        ok &= (o['glob'][n, 0] == mo['rho_min'] and o['glob'][n, 1] == mo['W_max'] and o['glob'][n, 2] == mo['D_min'])
        iw = np.unravel_index(np.argmax(p['W']), p['W'].shape)
        ok &= tuple(o['idx'][n, 0]) == (iw[0], iw[2], iw[1])
    check('records: glob equals Map.monitors, first focus is argmax W', ok)
    st = meta['rp_stop']
    ok = (meta['n_start'] == 4 and st is not None and st['step'] == 8 and st['stage'] == k
          and o['rp_rec_n'].tolist() == [n for n in range(5, 8)] and np.all(o['rp_rec_err'] == 0))
    check('replay: from n = 4, states equal the records bitwise, stop at step 8 stage %d' % k, ok,
          'n_start %s stop %s rec_n %s max err %s' % (meta['n_start'], st, o['rp_rec_n'].tolist(),
                                                     np.abs(o['rp_rec_err']).max() if o['rp_rec_err'].size else None))
    rel = o['rp_rel']
    fin = np.isfinite(rel[:, 0])
    check('replay: rows equal conservation.dat (1e-15) at t_4..t_6', fin.sum() == 3 and np.nanmax(rel) <= 1e-15,
          'rows %d, matched %d, max rel %.2e' % (len(rel), fin.sum(), np.nanmax(rel)))
    fc = o.get('rp_fail_cells')
    ov = meta['rp_overlap']
    ok = (meta.get('rp_fail_kind') == 'check_state' and fc is not None
          and sorted(map(tuple, fc.tolist())) == sorted(code) and ov is not None
          and ov['same'] == ov['near'] == ov['n_code'] == min(len(code), 20) and ov['n_map'] == len(code))
    check('replay: failing points of the map equal those of the code', ok, '%s %s' % (ov, meta.get('rp_fail_kind')))
    lg = o['rp_stage'].tolist()
    check('replay: log of the stages up to the stop', lg[-1] == k and o['rp_step'][-1] == 8 and not o['rp_ok'][-1]
          and o['rp_ok'][:-1].all() and o['rp_vals'].shape[1] == len(meta['reps']) + 1, str(lg))
    o2 = dict(np.load(run / 'diag_stop_a6.npz'))
    m2 = json.loads(str(o2['meta']))
    check('npz written and read back', m2['S'] == 8 and np.array_equal(o2['rp_rec_err'], o['rp_rec_err'])
          and o2['cons'].shape == (7, 27))


def main():
    work = Path(sys.argv[1]).resolve()
    if work.exists() and any(work.iterdir()):
        sys.exit('%s exists and is not empty' % work)
    work.mkdir(parents=True, exist_ok=True)
    res = test_calibration()
    test_rules(res)
    test_cells()
    test_parsing(work)
    g, m, u0, info = G6.setup(N, TH, A, G6.base_field())
    dt = info['T_A']/(G6.DIV*N)
    test_diagmap(g, u0, info, dt)
    test_run(work, g, u0, info, dt)
    print('%d failed' % len(FAILS))
    sys.exit(1 if FAILS else 0)


if __name__ == '__main__':
    main()
