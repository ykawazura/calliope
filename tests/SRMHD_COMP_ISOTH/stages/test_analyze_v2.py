#!/usr/bin/env python3
"""Checks of analyze_v2 (the judgement of T1-T5 of v2) on fabricated runs.

1. Comparison of two runs: equal files pass byte for byte; one ulp in a binary file of out3d fails byte equality
   and passes REL; a relative change 1e-10 fails REL; a missing file, an extra file and a changed header line
   fail; calliope.out.std, exit_status and the inputs are not compared.
2. T1: bitwise controls and v2 equal to v1a pass (controls bitwise for all cases); one ulp in v2 fails in byte
   mode; a control that differs by one ulp switches the case to relative mode with the note, where v2 with one
   ulp passes; a run without exit 0 or a continued run fails.
3. budget.dat of reg_on T and F: rows equal in the first 20 entries with 2 zero entries more pass (byte and
   relative mode); a nonzero entry 21, a changed entry 5, a missing row fail.
4. T4: reg.dat of nstep zero rows and equal files pass; nu_max > 0 in one row, reg.dat with fewer rows, a
   changed cfl.dat fail; in relative mode a one-ulp change passes.
5. T3: four reg_selftest.dat written in the loop order of the code from RegMap('RJD') on t3_field pass; the
   order of the lines does not matter; nu + 2e-14 C2 Delta at one point, a different file at one split and a
   missing line fail.
6. T2 on a 8x8x4 grid with a fabricated reference: outputs written from the reference pass; the state with
   1e-11 of its scale, conservation.dat with a relative 1e-11, reg.dat with a changed row, budget.dat column 22
   with 1e-9 D_s and a missing row fail; judge_t2 without runs fails.
7. T5 (stop_of_code replaced): a complete copy and code with |de| 5e-7 pass and the wall time is summed over a
   chunk and the run; |de| 2e-6 at a row with W_max <= 10 fails; |de| = 1 at a row with W_max > 10 passes; a
   stopped code against a complete copy fails (class); stopped both at the same step pass; no copy fails.
8. main on an empty directory: every test fails, summary_v2.json is written and the exit status is 1; with
   --stage 1b, T1 and T4 fail, only summary_v2_1b.json is written and the exit status is 1.
9. T1 of stage 1b (byte only): equal runs pass; one ulp in v2 fails with the first file, byte offset and word;
   a control that differs by one ulp gives 判定不能 without a relative criterion; 判定不能 in one case and a
   failure in another give FAIL; a changed text entry is recorded by line (header counted) and entry; a run
   without exit 0 or a continued run fails.
10. T4 of stage 1b (off, off2, on): equal runs with zero reg.dat entries 4-6 pass; max|R_lnD| > 0 and nu_max > 0
   in one row fail with the row and entry; reg.dat with fewer rows, a changed cfl.dat, budget.dat entry 21
   nonzero and entry 5 changed fail with the file, row or line, and entry; an off2 that differs by one ulp gives
   判定不能 before 'on' is checked; 'on' without exit 0 and a file missing in 'on' fail.
Exit status 0 if all pass.
"""
import contextlib
import io
import json
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'ref'))
import analyze_v2 as AV       # noqa: E402
import gen_ic as G            # noqa: E402
import gen_v2 as GV           # noqa: E402
import srmhd_reg as RG        # noqa: E402

results = []
FMT = '%26.17E'


def ok(name, cond):
    results.append(bool(cond))
    print('%-4s %s' % ('OK' if cond else 'FAIL', name))


def write_table(path, rows, header=('# 1:a 2:b',)):
    with open(path, 'w') as f:
        for h in header:
            f.write(h + '\n')
        for r in np.atleast_2d(rows):
            f.write(''.join(FMT % v for v in r) + '\n')


def ulp(path, k=3):
    """Add one ulp to the k-th float64 of a binary file."""
    a = np.fromfile(path, '<f8')
    a[k] = np.nextafter(a[k], np.inf)
    a.tofile(path)


def fake_run(d, seed=0, exit='exit 0', reg=False, nstep=5):
    """A run with conservation.dat, cfl.dat, budget.dat, out3d/ (binary) and restart/ (binary + time.dat)."""
    d = Path(d)
    rng = np.random.default_rng(seed)
    (d / 'out3d').mkdir(parents=True)
    (d / 'restart').mkdir()
    write_table(d / 'conservation.dat', 1.0 + rng.random((nstep + 1, 6)))
    write_table(d / 'cfl.dat', 1.0 + rng.random((nstep + 1, 4)))
    bud = 1.0 + rng.random((nstep, AV.NBGT))
    if reg:
        bud = np.hstack([bud, np.zeros((nstep, 2))])
    write_table(d / 'budget.dat', bud, header=('# budget', '# reg_on') if reg else ('# budget',))
    (1.0 + rng.random(32)).astype('<c16').tofile(d / 'out3d' / 'ux.dat')
    (1.0 + rng.random(32)).astype('<c16').tofile(d / 'restart' / 'lnD.dat')
    (d / 'restart' / 'time.dat').write_text('   tt   tst\n  1.0E+00  1.0E+00\n')
    (d / 'calliope.out.std').write_text('run %d\nwall 7 s\n' % seed)
    (d / 'calliope.in').write_text('&x\n/\n')
    (d / 'exit_status').write_text(exit + '\n')
    if reg:
        write_table(d / 'reg.dat', np.column_stack([np.arange(nstep), np.full(nstep, 0.01), np.full(nstep, 0.03),
                                                     np.zeros(nstep), np.zeros(nstep), np.full(nstep, 1e-3)]))
    return d


def copy(a, b):
    shutil.copytree(a, b)
    return Path(b)


# ---------------------------------------------------------------- 1

def test_compare(tmp):
    a = fake_run(tmp / 'c' / 'a')
    b = copy(a, tmp / 'c' / 'b')
    (b / 'calliope.out.std').write_text('other\n')
    (b / 'exit_status').write_text('exit 0 \n')
    (b / 'calliope.in').write_text('&y\n/\n')
    r = AV.compare_runs(a, b)
    ok('1. equal runs: byte ok, %d files, outputs and inputs not compared' % r['n_files'],
       r['ok'] and r['n_files'] == 6 and not r['differ'])
    ulp(b / 'out3d' / 'ux.dat')
    r, rr = AV.compare_runs(a, b), AV.compare_runs(a, b, rel=True)
    ok('1. one ulp in out3d: byte fails, REL passes (max_rel %.2e)' % rr['max_rel'],
       not r['ok'] and r['differ'] == ['out3d/ux.dat'] and rr['ok'] and 0 < rr['max_rel'] <= AV.REL)
    c = copy(a, tmp / 'c' / 'c')
    x = np.fromfile(c / 'restart' / 'lnD.dat', '<c16')
    x[2] *= 1 + 1e-10
    x.tofile(c / 'restart' / 'lnD.dat')
    rr = AV.compare_runs(a, c, rel=True)
    ok('1. relative 1e-10 in restart: REL fails (max_rel %.2e, %s)' % (rr['max_rel'], rr['worst']),
       not rr['ok'] and rr['worst'] == 'restart/lnD.dat')
    d = copy(a, tmp / 'c' / 'd')
    (d / 'out3d' / 'ux.dat').unlink()
    (d / 'out3d' / 'uy.dat').write_bytes(b'')
    r = AV.compare_runs(a, d, rel=True)
    ok('1. missing and extra file fail', not r['ok'] and r['missing'] == ['out3d/ux.dat'] and r['extra'] == ['out3d/uy.dat'])
    e = copy(a, tmp / 'c' / 'e')
    t = (e / 'cfl.dat').read_text().replace('# 1:a 2:b', '# 1:a 2:c')
    (e / 'cfl.dat').write_text(t)
    r = AV.compare_runs(a, e, rel=True)
    ok('1. changed header line fails REL', not r['ok'] and r['max_rel'] == float('inf'))


# ---------------------------------------------------------------- 2

def t1_tree(v2, ulp_v2=False, ulp_ctrl=False, bad=None):
    for i, name in enumerate(GV.T1):
        base = v2 / 't1' / name
        a = fake_run(base / 'v1a', seed=i)
        copy(a, base / 'v1b')
        copy(a, base / 'v2')
        if ulp_v2 and i == 0:
            ulp(base / 'v2' / 'out3d' / 'ux.dat')
        if ulp_ctrl and i == 0:
            ulp(base / 'v1b' / 'out3d' / 'ux.dat', 5)
    if bad == 'exit':
        (v2 / 't1' / list(GV.T1)[1] / 'v2' / 'exit_status').write_text('incomplete\n')
    if bad == 'chunk':
        (v2 / 't1' / list(GV.T1)[2] / 'v1b' / 'chunk_1').mkdir()


def test_t1(tmp):
    v = tmp / 't1a'
    t1_tree(v)
    s = AV.judge_t1(v)
    ok('2. T1 all equal: pass, controls bitwise', s['pass_'] and s['control_byte_all'])
    v = tmp / 't1b'
    t1_tree(v, ulp_v2=True)
    s = AV.judge_t1(v)
    c = s['cases'][list(GV.T1)[0]]
    ok('2. T1 one ulp in v2 (byte mode) fails', not s['pass_'] and c['mode'] == 'byte' and not c['pass_'])
    v = tmp / 't1c'
    t1_tree(v, ulp_v2=True, ulp_ctrl=True)
    s = AV.judge_t1(v)
    c = s['cases'][list(GV.T1)[0]]
    ok('2. T1 control differs: relative mode with the note, one ulp passes, controls not all bitwise',
       s['pass_'] and c['mode'] == 'relative' and AV.NOBIT in c['notes'] and not c['v2_byte']
       and not s['control_byte_all'])
    for bad in ('exit', 'chunk'):
        v = tmp / ('t1_' + bad)
        t1_tree(v, bad=bad)
        s = AV.judge_t1(v)
        ok('2. T1 %s fails' % bad, not s['pass_'])


# ---------------------------------------------------------------- 3

def test_budget(tmp):
    off = fake_run(tmp / 'b' / 'off', seed=3)
    on = fake_run(tmp / 'b' / 'on', seed=3, reg=True)
    for rel in (False, True):
        okb, info = AV.budget_on_off(off / 'budget.dat', on / 'budget.dat', rel)
        ok('3. budget on/off equal (rel %s): pass, header prefix %s' % (rel, info['header_prefix']), okb)
    lines = (on / 'budget.dat').read_text().splitlines()
    t = lines[3].split()
    for name, mod in (('entry 21 nonzero', lambda t: t[:20] + ['1.0E-30', t[21]]),
                      ('entry 5 changed', lambda t: t[:4] + ['%26.17E' % (float(t[4])*(1 + 1e-9))] + t[5:])):
        p = tmp / 'b' / ('on_%s.dat' % name.replace(' ', '_'))
        p.write_text('\n'.join(lines[:3] + [' '.join(mod(t))] + lines[4:]) + '\n')
        okb = [AV.budget_on_off(off / 'budget.dat', p, rel)[0] for rel in (False, True)]
        ok('3. budget %s fails (byte, rel)' % name, not any(okb))
    p = tmp / 'b' / 'on_short.dat'
    p.write_text('\n'.join(lines[:-1]) + '\n')
    ok('3. budget missing row fails', not AV.budget_on_off(off / 'budget.dat', p, False)[0])


# ---------------------------------------------------------------- 4

def t4_tree(v2, mod=None, nstep=5):
    for i, name in enumerate(GV.T4):
        base = v2 / 't4' / name
        off = fake_run(base / 'off', seed=10 + i, nstep=nstep)
        on = fake_run(base / 'on', seed=10 + i, reg=True, nstep=nstep)
        for d in (off, on):
            (d / 'case.json').write_text(json.dumps(dict(nstep=nstep)))
        if mod and i == 1:
            mod(on)


def test_t4(tmp):
    v = tmp / 't4a'
    t4_tree(v)
    s = AV.judge_t4(v, True)
    ok('4. T4 equal, byte mode: pass', s['pass_'])

    def nu_pos(on):
        a = G.read_table(on / 'reg.dat')
        a[2, 3] = 1e-3
        write_table(on / 'reg.dat', a)

    def short(on):
        a = G.read_table(on / 'reg.dat')
        write_table(on / 'reg.dat', a[:-1])

    def cfl(on):
        a = G.read_table(on / 'cfl.dat')
        a[1, 2] *= 1 + 1e-9
        write_table(on / 'cfl.dat', a)

    for name, mod in (('nu_max > 0 in one row', nu_pos), ('reg.dat short', short), ('cfl.dat changed', cfl)):
        v = tmp / ('t4_' + name.split()[0])
        t4_tree(v, mod)
        s = AV.judge_t4(v, True)
        ok('4. T4 %s fails' % name, not s['pass_'] and not s['cases'][list(GV.T4)[1]]['pass_'])
    v = tmp / 't4u'
    t4_tree(v, lambda on: ulp(on / 'out3d' / 'ux.dat'))
    ok('4. T4 one ulp: byte mode fails, relative mode passes',
       not AV.judge_t4(v, True)['pass_'] and AV.judge_t4(v, False)['pass_'])


# ---------------------------------------------------------------- 5

def write_selftest(path, lr, nu, order=None):
    nlx, nlz, nly = lr.shape
    idx = [(i, k, j) for i in range(nlx) for k in range(nlz) for j in range(nly)]
    if order is not None:
        idx = [idx[n] for n in order]
    with open(path, 'w') as f:
        f.write('# 1:i 2:j 3:k 4:ln rho 5:nu\n')
        for i, k, j in idx:
            f.write('%6d%6d%6d%25.17E%25.17E\n' % (i + 1, j + 1, k + 1, lr[i, k, j], nu[i, k, j]))


def t3_tree(v2, nu_mod=None, order=None, drop=False, odd=None):
    g = G.Grid(*GV.T3_GRID, lx=GV.T3_LX)
    lr = GV.t3_field(g)
    m = RG.RegMap(g, 1.0, None, **RG.parse_cand(GV.CAND))
    nu = m.viscosity(dict(rho=np.exp(lr)))
    if nu_mod:
        nu = nu.copy()
        nu_mod(nu, m)
    for s in GV.T3_SPLITS:
        d = v2 / 't3' / s
        d.mkdir(parents=True)
        (d / 'exit_status').write_text('exit 0\n')
        write_selftest(d / 'reg_selftest.dat', lr, nu, order)
        if drop:
            ls = (d / 'reg_selftest.dat').read_text().splitlines()
            (d / 'reg_selftest.dat').write_text('\n'.join(ls[:-1]) + '\n')
    if odd:
        p = v2 / 't3' / odd / 'reg_selftest.dat'
        p.write_text(p.read_text().replace('E-01', 'e-01', 1))
    return g, nu


def test_t3(tmp):
    g, nu = t3_tree(tmp / 't3a')
    s = AV.judge_t3(tmp / 't3a')
    ok('5. T3 from RegMap: pass, err_nu %.2e, frac %.4f, field %.2e' % (s['err_nu'], s['frac'], s['err_field']),
       s['pass_'] and s['err_nu'] <= AV.TOL_NU and 0 < s['frac'] < 1 and s['err_field'] < 1e-15)
    order = np.random.default_rng(1).permutation(g.ntot)
    t3_tree(tmp / 't3b', order=order)
    s = AV.judge_t3(tmp / 't3b')
    ok('5. T3 lines in another order: pass', s['pass_'] and s['complete'])

    def bump(n, m):
        n[3, 2, 1] += 2e-14*m.C2*m.Delta
    t3_tree(tmp / 't3c', nu_mod=bump)
    s = AV.judge_t3(tmp / 't3c')
    ok('5. T3 nu + 2e-14 C2 Delta: fails (err_nu %.2e)' % s['err_nu'], not s['pass_'] and s['err_nu'] > AV.TOL_NU)
    t3_tree(tmp / 't3d', odd='n4')
    s = AV.judge_t3(tmp / 't3d')
    ok('5. T3 one split differs: fails', not s['pass_'] and not s['byte_equal']['n4'])
    t3_tree(tmp / 't3e', drop=True)
    s = AV.judge_t3(tmp / 't3e')
    ok('5. T3 missing line: fails as incomplete', not s['pass_'] and s['complete'] is False)


# ---------------------------------------------------------------- 6

def t2_ref(g, nstep, dt, seed=2):
    rng = np.random.default_rng(seed)
    u = rng.standard_normal((7, g.nkx, g.nkz, g.nky)) + 1j*rng.standard_normal((7, g.nkx, g.nkz, g.nky))
    cons = 1.0 + rng.random((nstep + 1, 27))
    cons[:, 0] = dt*np.arange(nstep + 1)
    cons[:, 1] = dt
    bud = rng.standard_normal((nstep, 22))
    stats = np.abs(rng.standard_normal((nstep, len(RG.STATS)))) + 0.1
    meta = dict(grid=list(g.nl), theta=0.01, dt=dt, nstep=nstep, scales=[1.0, 2.0, 1.5], C2=0.5, Delta=2*np.pi/8,
                dt_reg=0.03, stats_names=list(RG.STATS))
    return dict(u=u, cons=cons, budget=bud, stats=stats, t=dt*nstep, meta=meta)


def t2_run(d, g, ref, mod=None):
    d.mkdir(parents=True)
    mt = ref['meta']
    (d / 'case.json').write_text(json.dumps(dict(grid=mt['grid'], scales=mt['scales'], nstep=mt['nstep'], dt=mt['dt'])))
    (d / 'exit_status').write_text('exit 0\n')
    u = ref['u'].copy()
    cons, reg, bud = ref['cons'].copy(), AV.ref_reg_rows(ref), ref['budget'].copy()
    if mod:
        u, cons, reg, bud = mod(u, cons, reg, bud)
    G.write_restart(str(d / 'restart'), g, u[0], u[1:4], u[4:7], tt=ref['t'])
    write_table(d / 'conservation.dat', cons)
    write_table(d / 'reg.dat', reg)
    write_table(d / 'budget.dat', bud, header=('# b', '# reg_on'))
    return d


def test_t2(tmp):
    g = G.Grid(8, 8, 4)
    ref = t2_ref(g, 6, 0.02)
    x = AV.check_t2(t2_run(tmp / 't2' / 'ok', g, ref), ref)
    ok('6. T2 outputs of the reference: pass (u %.1e, cons %.1e, reg %.1e, budget %s)'
       % (x['err_u'], x['err_cons'], x['err_reg'], max(x['err_bud'].values())), x['pass_'])
    ok('6. ref_reg_rows: t of the conservation rows, dt_reg, nu_max/(C2 Delta)',
       np.array_equal(AV.ref_reg_rows(ref)[:, 0], ref['cons'][:6, 0]) and
       np.all(AV.ref_reg_rows(ref)[:, 2] == 0.03) and
       np.allclose(AV.ref_reg_rows(ref)[:, 3], ref['stats'][:, 0]/(0.5*2*np.pi/8), rtol=0, atol=0))

    def m_u(u, c, r, b):
        u[4, 1, 2, 3] += 1e-11*1.5
        return u, c, r, b

    def m_c(u, c, r, b):
        c[3, 14] *= 1 + 1e-11
        return u, c, r, b

    def m_r(u, c, r, b):
        r[2, 4] *= 1 + 1e-9
        return u, c, r, b

    def m_b(u, c, r, b):
        b[1, 21] += 1e-9*c[0, 2]/(6*0.02)
        return u, c, r, b

    def m_n(u, c, r, b):
        return u, c, r, b[:-1]

    for name, mod, key in (('state + 1e-11 scale', m_u, 'err_u'), ('conservation 1e-11', m_c, 'err_cons'),
                           ('reg.dat row', m_r, 'err_reg'), ('budget 22 + 1e-9 D_s', m_b, 'err_bud'),
                           ('budget missing row', m_n, None)):
        x = AV.check_t2(t2_run(tmp / 't2' / name.replace(' ', '_'), g, ref, mod), ref)
        ok('6. T2 %s: fails (%s)' % (name, x.get(key) if key else x['notes']), not x['pass_'])
    s = AV.judge_t2(tmp / 'nothing')
    ok('6. judge_t2 without runs fails', not s['pass_'] and len(s['cases']) == 6)


# ---------------------------------------------------------------- 7

THETA, DT = 0.01, 0.015


def cons_rows(n, W):
    rng = np.random.default_rng(7)
    a = np.zeros((n, 27))
    a[:, 0] = DT*np.arange(n)
    a[:, 1] = DT
    a[:, 2] = 100.0 + 1e-3*rng.standard_normal(n)
    a[:, 7] = 200.0 + rng.standard_normal(n)
    a[:, 11] = 50.0
    a[:, 21] = W
    return a


def t5_pair(tmp, name, n=6, W=(1, 1, 1, 1, 1, 1), de=None, stop_copy=None, stop_code=None, chunk=False):
    grp = name
    run = tmp / 'v2' / 't5' / ('%s_N32_f1' % grp)
    ref = tmp / 'reg' / ('%s_N32_m1' % grp)
    run.mkdir(parents=True)
    rows = cons_rows(n, np.array(W, float))
    cons = rows.copy()
    if de is not None:
        k, val = de
        ef0 = rows[0, 7] - rows[0, 2]*(1 + 3*THETA) - rows[0, 11]
        cons[k, 7] += val*ef0
    nc = n if stop_code is None else stop_code['step']
    (run / 'case.json').write_text(json.dumps(dict(theta=THETA, dt=DT, nstep=n - 1)))
    (run / 'exit_status').write_text(('exit 0' if stop_code is None else 'exit 1') + '\n')
    hdr = ('# 1:t',)
    if chunk:
        c1 = run / 'chunk_1'
        c1.mkdir()
        write_table(c1 / 'conservation.dat', cons[:3], hdr)
        write_table(run / 'conservation.dat', cons[2:nc], hdr)
        (c1 / 'calliope.out.std').write_text('wall 11 s\n')
    else:
        write_table(run / 'conservation.dat', cons[:nc], hdr)
    (run / 'calliope.out.std').write_text('x\nwall 5 s\n')
    write_table(run / 'reg.dat', np.column_stack([rows[:nc - 1, 0], np.full(nc - 1, DT), np.full(nc - 1, 0.03),
                                                   np.linspace(0, 0.4, nc - 1), np.linspace(0, 0.1, nc - 1),
                                                   np.full(nc - 1, 1e-3)]))
    write_table(run / 'budget.dat', np.hstack([np.ones((nc - 1, 20)), np.full((nc - 1, 1), -1e-3),
                                               np.full((nc - 1, 1), 1e-15)]))
    st = np.zeros((n - 1, len(RG.STATS)))
    st[:, 0] = 0.1
    rr = rows if stop_copy is None else rows[:stop_copy['step']]
    RG.save(dict(rows=rr, stats=st[:len(rr) - 1], meta=dict(
        n=n - 1, steps_done=n - 1 if stop_copy is None else stop_copy['step'] - 1, stop=stop_copy, Delta=0.2,
        theta=THETA)), ref)
    return run, ref


def test_t5(tmp):
    stops = {}
    AV.stop_of_code = lambda run: stops.get(Path(run).name)
    run, ref = t5_pair(tmp / 'a', 'cold_A0.1', de=(3, 5e-7), chunk=True)
    x = AV.check_t5(run, ref)
    ok('7. T5 complete, |de| 5e-7: pass, wall 11 + 5 = %s s, rows %s' % (x['wall'], x['rows_code']),
       x['pass_'] and x['wall'] == 16 and x['rows_code'] == 6 and abs(x['max_de'] - 5e-7) < 1e-12
       and x['class_code'] == x['class_copy'] == 'complete')
    ok('7. T5 records: reg nu_max 0.4, budget eps_reg, copy nu_max/(C2 Delta) = 1',
       abs(x['reg']['nu_max_over_C2Delta'] - 0.4) < 1e-15 and x['budget_reg']['eps_reg'] == [-1e-3, -1e-3]
       and abs(x['reg_copy']['nu_max_over_C2Delta'] - 1.0) < 1e-15)
    run, ref = t5_pair(tmp / 'b', 'cold_A0.1', de=(3, 2e-6))
    x = AV.check_t5(run, ref)
    ok('7. T5 |de| 2e-6 at W <= 10: fails', not x['pass_'] and not x['pass_e'])
    run, ref = t5_pair(tmp / 'c', 'cold_A0.1', W=(1, 1, 1, 1, 30, 30), de=(4, 1.0))
    x = AV.check_t5(run, ref)
    ok('7. T5 |de| 1 at W > 10: pass, max_de_all %.2g' % x['max_de_all'], x['pass_'] and x['max_de_all'] > 0.5)
    sc = dict(cause='recovery', step=4, stage=3, t=3*DT, n_points=1)
    stops['hot_A1_N32_f1'] = sc
    run, ref = t5_pair(tmp / 'd', 'hot_A1', stop_code=sc)
    x = AV.check_t5(run, ref)
    ok('7. T5 code stopped, copy complete: fails by the class', not x['pass_'] and not x['same_class'])
    run, ref = t5_pair(tmp / 'e', 'hot_A1', stop_code=sc,
                       stop_copy=dict(step=4, stage=3, t=3*DT, reason='recovery failed at 1 points'))
    x = AV.check_t5(run, ref)
    ok('7. T5 stopped both at step 4 stage 3: pass, same step and stage',
       x['pass_'] and x['same_step_stage'] and x['class_code'] == 'stopped')
    x = AV.check_t5(run, tmp / 'none' / 'x')
    ok('7. T5 without the copy: fails', not x['pass_'] and x['notes'])


# ---------------------------------------------------------------- 9

def test_t1_1b(tmp):
    names = list(GV.T1)
    v = tmp / 't1b_a'
    t1_tree(v)
    s = AV.judge_t1_1b(v)
    ok('9. T1 1b all equal: PASS', s['verdict'] == AV.PASS and s['pass_']
       and all(c['verdict'] == AV.PASS and c['v2']['first'] is None for c in s['cases'].values()))
    v = tmp / 't1b_u'
    t1_tree(v, ulp_v2=True)
    s = AV.judge_t1_1b(v)
    f = s['cases'][names[0]]['v2']['first']
    ok('9. T1 1b one ulp in v2: FAIL, first out3d/ux.dat offset %s word %s' % (f['offset'], f['word']),
       s['verdict'] == AV.FAIL and s['cases'][names[0]]['verdict'] == AV.FAIL
       and f['file'] == 'out3d/ux.dat' and f['kind'] == 'binary' and f['word'] == 3 and 24 <= f['offset'] < 32
       and f['a'] != f['b'] and all(s['cases'][n]['verdict'] == AV.PASS for n in names[1:]))
    v = tmp / 't1b_c'
    t1_tree(v, ulp_v2=True, ulp_ctrl=True)
    s = AV.judge_t1_1b(v)
    c = s['cases'][names[0]]
    ok('9. T1 1b control differs: 判定不能 (case and test), no relative criterion, control first word 5',
       s['verdict'] == AV.UNDECIDED and not s['pass_'] and c['verdict'] == AV.UNDECIDED and 'v2' not in c
       and c['control']['first']['word'] == 5)
    ulp(v / 't1' / names[1] / 'v2' / 'out3d' / 'ux.dat')
    s = AV.judge_t1_1b(v)
    ok('9. T1 1b 判定不能 in one case and FAIL in another: FAIL', s['verdict'] == AV.FAIL)
    v = tmp / 't1b_t'
    t1_tree(v)
    p = v / 't1' / names[2] / 'v2' / 'cfl.dat'
    a = G.read_table(p)
    a[2, 1] *= 1 + 1e-15
    write_table(p, a)
    f = AV.judge_t1_1b(v)['cases'][names[2]]['v2']['first']
    ok('9. T1 1b text: first cfl.dat line %s entry %s (row 3 of the data under one header line, entry 2)'
       % (f['line'], f['entry']), f['file'] == 'cfl.dat' and f['line'] == 4 and f['entry'] == 2)
    for bad in ('exit', 'chunk'):
        v = tmp / ('t1b_' + bad)
        t1_tree(v, bad=bad)
        s = AV.judge_t1_1b(v)
        ok('9. T1 1b %s: FAIL' % bad, s['verdict'] == AV.FAIL)


# ---------------------------------------------------------------- 10

def t4b_tree(v2, mod=None, ctrl=None, nstep=5):
    for i, name in enumerate(GV.T4_1B):
        base = v2 / 't4' / name
        off = fake_run(base / 'off', seed=20 + i, nstep=nstep)
        on = fake_run(base / 'on', seed=20 + i, reg=True, nstep=nstep)
        a = G.read_table(on / 'reg.dat')
        a[:, 5] = 0.0
        write_table(on / 'reg.dat', a)
        for d in (off, on):
            (d / 'case.json').write_text(json.dumps(dict(nstep=nstep)))
        off2 = copy(off, base / 'off2')
        if mod and i == 1:
            mod(on)
        if ctrl and i == 1:
            ctrl(off2)


def test_t4_1b(tmp):
    name = list(GV.T4_1B)[1]
    v = tmp / 't4b_a'
    t4b_tree(v)
    s = AV.judge_t4_1b(v)
    ok('10. T4 1b equal: PASS', s['verdict'] == AV.PASS and s['pass_'])

    def reg_set(r, c, x):
        def m(on):
            a = G.read_table(on / 'reg.dat')
            a[r, c] = x
            write_table(on / 'reg.dat', a)
        return m

    def short(on):
        write_table(on / 'reg.dat', G.read_table(on / 'reg.dat')[:-1])

    def cfl(on):
        a = G.read_table(on / 'cfl.dat')
        a[1, 2] *= 1 + 1e-15
        write_table(on / 'cfl.dat', a)

    def bud(j, x):
        def m(on):
            lines = (on / 'budget.dat').read_text().splitlines()
            t = lines[4].split()
            t[j] = x(t[j])
            (on / 'budget.dat').write_text('\n'.join(lines[:4] + [' '.join(t)] + lines[5:]) + '\n')
        return m

    cases = (('max|R_lnD| > 0 in row 3', reg_set(2, 5, 1e-300), 'reg', dict(row=3, entry=6)),
             ('nu_max > 0 in row 4', reg_set(3, 3, 1e-3), 'reg', dict(row=4, entry=4)),
             ('reg.dat short', short, 'reg', None),
             ('cfl.dat changed', cfl, 'files', dict(file='cfl.dat', line=3, entry=3)),
             ('budget entry 21 nonzero', bud(20, lambda x: '1.0E-30'), 'files',
              dict(file='budget.dat', row=3, entry=21)),
             ('budget entry 5 changed', bud(4, lambda x: '%26.17E' % (float(x)*(1 + 1e-9))), 'files',
              dict(file='budget.dat', row=3, entry=5)))
    for k, (label, mod, part, want) in enumerate(cases):
        v = tmp / ('t4b_%d' % k)
        t4b_tree(v, mod)
        s = AV.judge_t4_1b(v)
        c = s['cases'][name]
        got = c['reg']['first_nonzero'] if part == 'reg' else c['files']['first']
        hit = want is None or (got is not None and all(got.get(k) == w for k, w in want.items()))
        ok('10. T4 1b %s: FAIL, recorded %s' % (label, None if got is None else {k: got.get(k) for k in want or {}}),
           s['verdict'] == AV.FAIL and c['verdict'] == AV.FAIL and hit
           and all(s['cases'][n]['verdict'] == AV.PASS for n in GV.T4_1B if n != name))
    v = tmp / 't4b_c'
    t4b_tree(v, mod=cfl, ctrl=lambda d: ulp(d / 'out3d' / 'ux.dat'))
    s = AV.judge_t4_1b(v)
    c = s['cases'][name]
    ok('10. T4 1b control off2 differs by one ulp: 判定不能 before the check of on',
       s['verdict'] == AV.UNDECIDED and c['verdict'] == AV.UNDECIDED and 'files' not in c
       and c['control']['first']['file'] == 'out3d/ux.dat')
    v = tmp / 't4b_x'
    t4b_tree(v, mod=lambda on: (on / 'exit_status').write_text('incomplete\n'))
    ok('10. T4 1b on without exit 0: FAIL', AV.judge_t4_1b(v)['verdict'] == AV.FAIL)
    v = tmp / 't4b_m'
    t4b_tree(v, mod=lambda on: (on / 'restart' / 'lnD.dat').unlink())
    f = AV.judge_t4_1b(v)['cases'][name]['files']['first']
    ok('10. T4 1b file missing in on: FAIL, first %s' % f, f['file'] == 'restart/lnD.dat' and 'missing' in f['note'])


# ---------------------------------------------------------------- 8

def test_main(tmp):
    v = tmp / 'empty'
    v.mkdir()
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = AV.main(['--v2', str(v), '--reg', str(tmp / 'noreg')])
    s = json.loads((v / 'summary_v2.json').read_text())
    ok('8. main on an empty directory: exit 1, every test fails',
       rc == 1 and not s['pass_'] and not any(s[t]['pass_'] for t in ('T1', 'T2', 'T3', 'T4', 'T5'))
       and buf.getvalue().rstrip().endswith('all FAIL'))
    v = tmp / 'empty1b'
    v.mkdir()
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = AV.main(['--stage', '1b', '--v2', str(v)])
    s = json.loads((v / 'summary_v2_1b.json').read_text())
    ok('8. main --stage 1b on an empty directory: exit 1, T1 and T4 FAIL, summary_v2_1b.json only',
       rc == 1 and s['verdict'] == AV.FAIL and s['T1']['verdict'] == AV.FAIL and s['T4']['verdict'] == AV.FAIL
       and not (v / 'summary_v2.json').exists() and buf.getvalue().rstrip().endswith('all FAIL'))


def main():
    tmp = Path(tempfile.mkdtemp(prefix='test_analyze_v2_'))
    try:
        for f in (test_compare, test_t1, test_budget, test_t4, test_t3, test_t2, test_t5, test_t1_1b, test_t4_1b,
                  test_main):
            f(tmp)
    finally:
        shutil.rmtree(tmp)
    print('%d of %d checks pass' % (sum(results), len(results)))
    return 0 if all(results) else 1


if __name__ == '__main__':
    sys.exit(main())
