#!/usr/bin/env python3
"""Dry run of analyze_a4a5.py and reduce_out3d.py on fabricated output (no Calliope run): the checks must pass on
output that follows the predictions and fail on output that is broken on purpose.

    python3 test_analyze_a4a5.py WORK [--gen DIR]     (WORK: an empty or absent directory; DIR: the inputs of
                                                       gen_a4a5.py, default tests/SRMHD_COMP_ISOTH/runs/a4a5)

gen_a4a5.py takes about 35 min, so its output is copied (without ic/) instead of made again. Each run gets the
output files of a run that follows prediction.npz:
  SRMHD_COMP_ISOTH   restart/ = the predicted final state, budget.dat and conservation.dat = the predicted tables,
                     cfl.dat with dt;
  MHD_COMP_ISOTH     restart/ = the predicted final state, cfl.dat with the predicted dt_adv and speeds;
  A5b, N = 32        out3d/ = the predicted states at record_steps and the final state once more, reduced on the spot
                     by reduce_out3d.py; N32_f1 is split at step 300 into chunk_1/ (exit_status incomplete; out3d
                     ends with a record at step 300, which the continuation writes again) and the run directory,
                     N32_f2 is written without the gaps between the records;
  A5b, N = 64, 128   no prediction: reduced.npz is made by reduce_out3d.Reducer from the N = 32 states put on the
                     larger grid plus E (N = 64) and E + E/4 (N = 128), E = 1e-6 s_lnD at k = (1, 1, 0); restart/ holds
                     only time.dat; the tables are those of N32_f1 (same dt and nstep); lnD gets 1e-4 s_lnD at
                     k = (k_c//2, 0, 0) and 1e-7 s_lnD at (k_c, 0, 0), so that both layers of the pile-up criterion
                     hold energy on the larger grid.
sr_checks is also called on copies of the passing hot_N32_f1 (A4a) with reg_on in case.json (v2, stage 1c): it
passes with budget.dat of 22 columns (the predicted 20 and two of zeros) and fails with a note on 20 columns, and
fails on the 22 columns without reg_on.
The broken copy adds 1e-9 s_S to one mode of S_x of hot_N32_f1 (A4a), multiplies m of the parent runs by 1 + eps
(A4b: Delta becomes O(eps)), sets int qWv of hot_a0.1 to zero (A5a), lifts the layer |k|_inf = k_c of the record at
step 296 of N32_f2 to 5e-2 of the layer k_c//2 (A5b), and sets the N = 128 perturbation to 2E (A5b: no
convergence).
"""
import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
import analyze_a4a5 as A        # noqa: E402
import gen_ic as G              # noqa: E402
import isoth_rhs3d as IR        # noqa: E402
import reduce_out3d as RO       # noqa: E402

SPLIT = 300         # A5b N32_f1: last step of chunk_1
E_LOW = 1e-6        # A5b N = 64, 128: perturbation of the low modes, in units of s_lnD
LIFT = 5e-2         # A5b broken copy: layer k_c over layer k_c//2


def savetab(path, a):
    np.savetxt(path, a, header='fake', fmt='%26.17e')


def write_tt(path, tt):
    path.mkdir(parents=True, exist_ok=True)
    with open(path / 'time.dat', 'w') as f:
        f.write('   tt                            tst\n%30.21E%30.21E\n' % (tt, 0.0))


def sr_cfl(t, dt):
    rows = np.zeros((len(t), 7))
    rows[:, 0] = t
    rows[:, 1] = dt
    rows[:, 2:7] = (0.06, 1.2, 0.5, 4, 3.5)
    return rows


def fake_sr(run, tables=None):
    """exit_status, restart/, cfl.dat, budget.dat, conservation.dat of a run that follows prediction.npz (or the
    tables of another run, without restart/ but its time.dat)."""
    cj = json.load(open(run / 'case.json'))
    n, dt = cj['nstep'], cj['dt']
    (run / 'exit_status').write_text('exit 0\n')
    if tables is None:
        pr = np.load(run / 'prediction.npz')
        g = G.Grid(*cj['grid'])
        u = pr['u']
        G.write_restart(run / 'restart', g, u[0], tuple(u[1:4]), tuple(u[4:7]), tt=n*dt)
        bud, cons = pr['budget'], pr['cons']
    else:
        write_tt(run / 'restart', n*dt)
        bud, cons = tables
    savetab(run / 'budget.dat', bud)
    savetab(run / 'conservation.dat', cons)
    savetab(run / 'cfl.dat', sr_cfl(dt*np.arange(n), dt))
    return bud, cons


def fake_parent(run, bad):
    cj = json.load(open(run / 'case.json'))
    n, dt, eps = cj['nstep'], cj['dt'], cj['eps']
    g = G.Grid(*cj['grid'])
    pr = np.load(run / 'prediction.npz')
    u = pr['u'].copy()
    if bad:
        u[1:4] *= 1 + eps
    (run / 'exit_status').write_text('exit 0\n')
    IR.PG.write_restart(str(run / 'restart'), g, u[0], tuple(u[1:4]), tuple(u[4:7]), tt=n*dt)
    cfl = np.zeros((n, 7))
    cfl[:, 0] = dt*np.arange(n)
    cfl[:, 1] = dt
    cfl[:, 2] = pr['dt_adv'][:-1]
    cfl[:, 3] = 1e300
    cfl[:, 4:7] = pr['speeds'][0]
    savetab(run / 'cfl.dat', cfl)
    cons = np.zeros((n + 1, 20))
    cons[:, 0] = dt*np.arange(n + 1)
    cons[:, 2] = (2*np.pi)**3
    cons[:, 18:20] = 1e-17
    savetab(run / 'conservation.dat', cons)


def write_out3d(d, t, states, gaps=True):
    """out3d/ of the records (time.dat rows tt tsc; one file per field with a zero record after each record but the
    last, as mpiio_write_var leaves them, if gaps)."""
    d.mkdir(parents=True, exist_ok=True)
    np.savetxt(d / 'time.dat', np.column_stack([t, np.zeros(len(t))]), fmt='%30.21E')
    for n, name in enumerate(G.NAMES):
        recs = []
        for i, u in enumerate(states):
            recs.append(u[n].transpose(2, 1, 0).ravel())
            if gaps and i < len(states) - 1:
                recs.append(np.zeros_like(recs[-1]))
        np.concatenate(recs).astype('<c16').tofile(d / (name + '.dat'))


def lift_layer(g, u, sc, kc):
    """u with the lnD mode k = (k_c, 0, 0) set so that the layer k_c holds LIFT times the energy of the layer
    k_c//2 (scaled as in analyze_a4a5)."""
    import srmhd_rhs3d as S3
    u = u.copy()
    le = S3.layer_energy(g, u, sc)
    w = S3.hermitian_weight(g)[kc, 0, 0]
    u[0, kc, 0, 0] += sc[0]*np.sqrt(LIFT*le[kc//2]/w)
    return u


def fake_a5b32(run, bad):
    cj = json.load(open(run / 'case.json'))
    g = G.Grid(*cj['grid'])
    n, dt = cj['nstep'], cj['dt']
    pr = np.load(run / 'prediction.npz')
    ks = [int(x) for x in pr['kept_steps']]
    st = {s: pr['kept'][i] for i, s in enumerate(ks)}
    bud, cons = fake_sr(run)
    rs = cj['record_steps']
    if run.name == 'N32_f1':
        # chunk_1: steps 0 .. SPLIT - 1, records at the record steps up to SPLIT and a final one at SPLIT
        c1 = run / 'chunk_1'
        c1.mkdir()
        (c1 / 'exit_status').write_text('incomplete\n')
        savetab(c1 / 'budget.dat', bud[:SPLIT])
        savetab(c1 / 'conservation.dat', cons[:SPLIT + 1])
        savetab(c1 / 'cfl.dat', sr_cfl(dt*np.arange(SPLIT), dt))
        r1 = [s for s in rs if s <= SPLIT]
        write_out3d(c1 / 'out3d', [s*dt for s in r1] + [SPLIT*dt], [st[s] for s in r1] + [st[r1[-1]]])
        savetab(run / 'budget.dat', bud[SPLIT:])
        savetab(run / 'conservation.dat', cons[SPLIT:])
        savetab(run / 'cfl.dat', sr_cfl(dt*np.arange(SPLIT, n), dt))
        r2 = [s for s in rs if s > SPLIT]
        write_out3d(run / 'out3d', [SPLIT*dt] + [s*dt for s in r2] + [n*dt],
                    [st[r1[-1]]] + [st[s] for s in r2] + [st[n]])
    else:
        recs = [st[s] for s in rs]
        if bad:
            j = rs.index(296)
            recs[j] = lift_layer(g, recs[j], cj['scales'], cj['k_c'])
        write_out3d(run / 'out3d', [s*dt for s in rs] + [n*dt], recs + [st[n]], gaps=False)
    RO.reduce_run(run)


def embed(u, g1, g2):
    """The Fourier coefficients u of the grid g1 on the larger grid g2 (same signed wavenumbers)."""
    v = np.zeros((u.shape[0], g2.nkx, g2.nkz, g2.nky), complex)
    ix = np.asarray(g1.ikx) % g2.nkx
    iz = np.asarray(g1.ikz) % g2.nkz
    v[np.ix_(range(u.shape[0]), ix, iz, range(g1.nky))] = u
    return v


def fake_a5b_big(run, src, bad):
    cj = json.load(open(run / 'case.json'))
    g2 = G.Grid(*cj['grid'])
    cs = json.load(open(src / 'case.json'))
    g1 = G.Grid(*cs['grid'])
    pr = np.load(src / 'prediction.npz')
    ks = [int(x) for x in pr['kept_steps']]
    fake_sr(run, tables=(pr['budget'], pr['cons']))
    red = RO.Reducer(g2)
    amp = {64: 1.0, 128: 2.0 if bad else 1.25}[cj['N']]
    t, recs = [], []
    kc = cj['k_c']
    for s in cj['record_steps'] + [cj['nstep']]:
        u = embed(pr['kept'][ks.index(s)], g1, g2)
        u[0, 1, 0, 1] += amp*E_LOW*cs['scales'][0]
        u[0, kc//2, 0, 0] += 1e-4*cj['scales'][0]
        u[0, kc, 0, 0] += 1e-7*cj['scales'][0]
        t.append(s*cj['dt'])
        recs.append(red(u))
    np.savez_compressed(run / 'reduced.npz', **RO.pack(t, recs))


def build(gen, root, bad):
    shutil.copytree(gen, root, ignore=shutil.ignore_patterns('ic', 'summary.json'))
    for p in sorted((root / 'a4a').glob('*/case.json')):
        run = p.parent
        fake_sr(run)
        if bad and run.name == 'hot_N32_f1':
            cj = json.load(open(p))
            g = G.Grid(*cj['grid'])
            lk, sk, bk, tt = G.read_restart(run / 'restart', g)
            sk = tuple(c.copy() for c in sk)
            sk[0][1, 1, 1] += 1e-9*cj['scales'][1]
            G.write_restart(run / 'restart', g, lk, sk, bk, tt=tt)
    for p in sorted((root / 'a4b').glob('*/case.json')):
        if json.load(open(p))['code'] == 'SR':
            fake_sr(p.parent)
        else:
            fake_parent(p.parent, bad)
    for p in sorted((root / 'a5a').glob('*/case.json')):
        bud, _ = fake_sr(p.parent)
        if bad and p.parent.name == 'hot_a0.1':
            bud = bud.copy()
            bud[:, 15:18] = 0.0
            savetab(p.parent / 'budget.dat', bud)
    for c in ('N32_f1', 'N32_f2'):
        fake_a5b32(root / 'a5b' / c, bad)
    for c in ('N64_f1', 'N128_f1'):
        fake_a5b_big(root / 'a5b' / c, root / 'a5b' / 'N32_f1', bad)


def failing(s):
    return {t: sorted(r['case'] for r in s[t] if r.get('judged', True) and not r['pass_'])
            for t in ('a4a', 'a4b', 'a5a', 'a5b')}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('work')
    ap.add_argument('--gen', default=str(REPO / 'tests/SRMHD_COMP_ISOTH/runs/a4a5'))
    args = ap.parse_args()
    work, gen = Path(args.work).resolve(), Path(args.gen).resolve()
    if work.exists() and any(work.iterdir()):
        sys.exit('%s is not empty' % work)
    ok, bad = work / 'ok', work / 'bad'
    build(gen, ok, False)
    build(gen, bad, True)
    fails = []
    # reduce_out3d on its own: records, chunks, gaps, the duplicate final record, against the predicted states
    import srmhd_rhs3d as S3
    for c, nd, extra in (('N32_f1', 2, 1), ('N32_f2', 1, 0)):
        run = ok / 'a5b' / c
        cj = json.load(open(run / 'case.json'))
        g = G.Grid(*cj['grid'])
        r = np.load(run / 'reduced.npz')
        pr = np.load(run / 'prediction.npz')
        want = sorted(set(cj['record_steps'] + ([SPLIT] if c == 'N32_f1' else [])))
        if not np.array_equal(r['t'], np.array(want)*cj['dt']) or int(r['n_dropped']) != nd:
            fails.append('reduce %s: t %s, n_dropped %d' % (c, r['t']/cj['dt'], int(r['n_dropped'])))
            continue
        s2 = A.svec(cj['scales'])[:, 0, 0, 0]**2
        for j, s in enumerate(int(x) for x in pr['kept_steps']):
            i = want.index(s)
            le = (r['layer'][i]/s2[:, None]).sum(0)
            ref = S3.layer_energy(g, pr['kept'][j], cj['scales'])
            if not np.allclose(le, ref, rtol=1e-12, atol=1e-14*ref.sum()):
                fails.append('reduce %s: layers at step %d' % (c, s))
            full = RO.low_to_full(r['low'][i], g)
            ix, iz, iy = RO.index_low(g)
            if not np.array_equal(full[np.ix_(range(7), ix, iz, iy)], pr['kept'][j][np.ix_(range(7), ix, iz, iy)]):
                fails.append('reduce %s: low modes at step %d' % (c, s))
            if not np.isclose(r['spec2d'][i].sum(), r['layer'][i].sum(), rtol=1e-13):
                fails.append('reduce %s: spec2d and layer sums at step %d' % (c, s))
    p_ok = subprocess.run([sys.executable, str(HERE / 'analyze_a4a5.py'), '--runs', str(ok), '--old'])
    p_bad = subprocess.run([sys.executable, str(HERE / 'analyze_a4a5.py'), '--runs', str(bad), '--old'])
    s_ok = json.load(open(ok / 'summary.json'))
    s_bad = json.load(open(bad / 'summary.json'))
    if p_ok.returncode != 0:
        fails.append('ok: exit %d' % p_ok.returncode)
    if p_bad.returncode != 1:
        fails.append('bad: exit %d' % p_bad.returncode)
    f_ok = failing(s_ok)
    if any(f_ok.values()):
        fails.append('ok: FAIL in %s' % f_ok)
    want_bad = dict(a4a=['hot_N32_f1'], a4b=sorted(['limit'] + ['parent_e%g' % e for e in (0.2, 0.1, 0.05, 0.025)]),
                    a5a=['hot_a0.1'], a5b=sorted(['N32_f2', 'convergence']))
    f_bad = failing(s_bad)
    if f_bad != want_bad:
        fails.append('bad: FAIL in %s, expected %s' % (f_bad, want_bad))
    notes = {(t, r['case']): ' '.join(r.get('notes', [])) for t in want_bad for r in s_bad[t]}
    for key, word in ((('a4a', 'hot_N32_f1'), 'final state against the prediction'), (('a4b', 'limit'), 'r1'),
                      (('a5a', 'hot_a0.1'), 'P:'), (('a5b', 'N32_f2'), 'layer ratio'),
                      (('a5b', 'convergence'), 'delta_low')):
        if word not in notes.get(key, ''):
            fails.append('bad: %s notes %r lack %r' % (key, notes.get(key), word))
    # values of the passing copy against the predictions
    gates = json.load(open(gen / 'gates.json'))
    ok_res = {t: {r['case']: r for r in s_ok[t]} for t in ('a4a', 'a4b', 'a5a', 'a5b')}
    lim = ok_res['a4b']['limit']
    for e in ('0.2', '0.1', '0.05', '0.025'):
        if not abs(lim['delta'][e]/lim['delta_numpy'][e] - 1) < 1e-12:
            fails.append('ok: A4b Delta(%s) %r, numpy %r' % (e, lim['delta'][e], lim['delta_numpy'][e]))
    for r in gates['a5b']:
        o = ok_res['a5b'].get(r['case'])
        if o is None or 'layer' not in o or 'layer_ratio' not in r:
            continue
        cj = json.load(open(ok / 'a5b' / r['case'] / 'case.json'))
        tr = np.array(o['t_records'])
        got = [o['layer'][int(np.argmin(np.abs(tr - s*cj['dt'])))] for s in cj['record_steps']]
        if not np.allclose(got, r['layer_ratio'], rtol=1e-10):
            fails.append('ok: A5b %s layer ratios %s, prediction %s' % (r['case'], got, r['layer_ratio']))
        if max(o.get('low_vs_kept', [1.0])) != 0.0:
            fails.append('ok: A5b %s low modes against the kept states %s' % (r['case'], o.get('low_vs_kept')))
    cv = ok_res['a5b']['convergence']
    if not abs(cv['ratio'] - 4) < 1e-6:
        fails.append('ok: A5b convergence ratio %.6f, expected 4' % cv['ratio'])
    for r in gates['a5a']:
        if 'rho' not in r:
            continue
        o = ok_res['a5a'][r['case']]
        if not all(abs(o['rho'][a]/r['rho'][a] - 1) < 1e-10 for a in r['rho']):
            fails.append('ok: A5a %s rho %s, prediction %s' % (r['case'], o['rho'], r['rho']))
    # v2 (stage 1c): 22 columns of budget.dat with reg_on in case.json, 20 without
    src = ok / 'a4a' / 'hot_N32_f1'
    for name, reg, ncol, want in (('reg22', True, 22, True), ('reg20', True, 20, False),
                                  ('noreg22', False, 22, False)):
        run = work / 'v2' / name
        shutil.copytree(src, run)
        cj = json.load(open(run / 'case.json'))
        if reg:
            cj['reg'] = dict(reg_on=True)
            (run / 'case.json').write_text(json.dumps(cj, indent=1))
        bud = G.read_table(run / 'budget.dat')
        if ncol == 22:
            savetab(run / 'budget.dat', np.hstack([bud, np.zeros((len(bud), 2))]))
        okv, nv, _, _ = A.sr_checks(run, cj)
        if okv != want or (not want and not any('%d columns' % (22 if reg else 20) in x for x in nv)):
            fails.append('v2 %s: sr_checks %s, notes %s' % (name, okv, nv))
    print('test_analyze_a4a5: %s' % ('OK' if not fails else 'FAILED: ' + '; '.join(fails)))
    sys.exit(1 if fails else 0)


if __name__ == '__main__':
    main()
