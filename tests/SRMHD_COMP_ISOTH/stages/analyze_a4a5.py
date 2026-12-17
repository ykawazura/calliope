#!/usr/bin/env python3
"""Check A4 and A5 of SRMHD_COMP_ISOTH against the criteria of tests/SRMHD_COMP_ISOTH/README.md (### A4、A5（TSUBAME）,
written before the runs).

    python3 analyze_a4a5.py [--runs DIR] [--out FILE] [--tests a4a,a4b,a5a,a5b] [--old DIR ...]
        (default tests/SRMHD_COMP_ISOTH/runs/a4a5, DIR/summary.json, all four tests, runs/a1a3 and runs/a3b)

Reads, for each run directory made by gen_a4a5.py: case.json (with "pred") and prediction.npz where they exist,
exit_status, ic/ and restart/ (the final state), cfl.dat, conservation.dat, budget.dat and, for A5b, reduced.npz
(written on TSUBAME by reduce_out3d.py from out3d/). A run that job-tsubame-cpu.sh split into chunks is read as one:
the tables of chunk_1/, chunk_2/, ... and of the run directory are concatenated, and a row of conservation.dat
whose t equals that of the row before it (the final row of a chunk and the first of the next) is dropped.
The budget.dat files of the directories given by --old (A1-A3, A3b, A3c) are judged on P and M as a record only.
Only numpy (and gen_ic, srmhd_rhs3d, isoth_rhs3d of this folder, which loads tests/MHD_COMP_ISOTH/stages) is
needed, so it runs on ps1 as well. Prints one line per case and writes the summary; the exit code is 0 only if
every case of the tests checked passes.
"""
import argparse
import glob
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
import gen_ic as G            # noqa: E402
import isoth_rhs3d as IR      # noqa: E402
import srmhd_rhs3d as S3      # noqa: E402

TOL_T = 1e-11           # |tt/(nstep dt) - 1|
TOL_CONS = 1e-12        # P and the nonlinear mass change per row, div B
TOL_PRED = 1e-10        # final state and the first and last rows of budget.dat against prediction.npz
TOL_DTADV = 1e-10       # A4b parent: dt_adv of cfl.dat against the prediction (relative)
A4A_RATIO = (6.5, 9.5)  # A4a, N = 32: max|col 6|, max|col 12| at dt/dt2, dt2/dt4
A4A_TAIL = 1e-6         # A4a, N >= 32 (the user limited it to N >= 32 on 2026-12-03); A5a
A4B_R2 = (3.6, 4.4)     # A4b: Delta(0.05)/Delta(0.025)
A4B_R1 = (3.0, 5.0)     # A4b: Delta(0.1)/Delta(0.05)
A5A_RHO = 0.6           # A5a: |rho(a/2)| <= 0.6 |rho(a)|
A5B_INT = (5.0, 11.0)   # A5b, N = 32: int|col 6| dt, int|col 12| dt at dt and dt/2
A5B_LAYER = 1e-2        # A5b: layer k_c <= 1e-2 layer k_c//2 at every record
A5B_LOW = 3             # A5b: delta_low over |k|_inf <= 3
TOL_REC_T = 1e-11       # A5b: |t_record - step dt| <= TOL_REC_T max(step dt, dt)
TH_HAT = 0.5            # A4b: Theta^ (gen_a4a5.TH_HAT)


# ---------------------------------------------------------------- common

def svec(sc):
    return np.array([sc[0]] + [sc[1]]*3 + [sc[2]]*3)[:, None, None, None]


def kmax_of(g):
    """Largest kept |k_x| of the 2/3 mask (cutoff.kmax_of, copied so that cutoff, which needs mpmath, is not
    imported)."""
    return int(round(np.max(np.abs(g.kx[:, 0, 0])[g.mask[:, 0, 0] > 0])))


def tail(g, u, sc):
    """gen_a4a5.tail: energy fraction at |k|_inf >= k_c over |k|_inf >= 1."""
    le = S3.layer_energy(g, u, sc)
    return float(le[kmax_of(g):].sum()/le[1:].sum())


def layer_ratio(g, u, sc):
    """gen_a4a5.layer_ratio: layer |k|_inf = k_c over layer k_c//2."""
    le = S3.layer_energy(g, u, sc)
    kc = kmax_of(g)
    return float(le[kc]/le[kc//2])


def in_range(x, lohi):
    return lohi[0] <= x <= lohi[1]


def chunk_dirs(run):
    return sorted(run.glob('chunk_*'), key=lambda p: int(p.name.split('_')[1])) + [run]


def cat_table(run, name):
    """The rows of name over chunk_1, chunk_2, ... and the run directory (None if there is none)."""
    parts = []
    for d in chunk_dirs(run):
        if (d / name).exists():
            a = G.read_table(d / name)
            if a.size:
                parts.append(a)
    return np.concatenate(parts) if parts else None


def dedup_t(a):
    """Drop a row whose t equals that of the row before it. Returns (rows, number dropped)."""
    keep = np.concatenate([[True], a[1:, 0] != a[:-1, 0]])
    return a[keep], int((~keep).sum())


def read_state(path, g, parent=False):
    lk, mk, bk, tt = (IR.PG if parent else G).read_restart(str(path), g)
    return np.stack((lk,) + tuple(mk) + tuple(bk)), tt


def read_tt(path):
    """tt of restart/time.dat (a header line, then tt tsc)."""
    with open(path / 'time.dat') as f:
        f.readline()
        return float(f.readline().split()[0])


def base_checks(run, cj, parent=False, state=True):
    """exit status, failure files, final time, cfl.dat (rows and dt); the final state U1 is read only if state is
    true. Returns (ok, notes, data or None)."""
    notes = []
    st = (run / 'exit_status').read_text().strip() if (run / 'exit_status').exists() else 'missing'
    if st != 'exit 0':
        return False, ['exit_status: %s' % st], None
    ok = True
    fails = []
    for d in chunk_dirs(run):
        fails += glob.glob(str(d / 'recovery_fail_p*.dat')) + glob.glob(str(d / 'closure_fail_p*.dat'))
    if fails:
        ok = False
        notes.append('failure files: %s' % ' '.join(os.path.relpath(f, run) for f in fails))
    g = G.Grid(*cj['grid'])
    n, dt = cj['nstep'], cj['dt']
    tt = read_tt(run / 'restart')
    U1 = read_state(run / 'restart', g, parent)[0] if state else None
    if not abs(tt/(n*dt) - 1) <= TOL_T:
        ok = False
        notes.append('tt = %.17g, nstep dt = %.17g' % (tt, n*dt))
    cfl = cat_table(run, 'cfl.dat')
    if cfl is None or cfl.shape[0] != n:
        ok = False
        notes.append('cfl.dat has %s rows, nstep = %d' % ('no' if cfl is None else cfl.shape[0], n))
    elif not np.all(cfl[:, 1] == dt):
        ok = False
        notes.append('dt of cfl.dat is not %r' % dt)
    chunks = [d.name + ': ' + (d / 'exit_status').read_text().strip() for d in chunk_dirs(run)[:-1]
              if (d / 'exit_status').exists()]
    return ok, notes, dict(g=g, U1=U1, tt=tt, cfl=cfl, chunks=chunks)


def sr_checks(run, cj, state=True):
    """base_checks and, for SRMHD_COMP_ISOTH: rows of budget.dat and conservation.dat, P, the nonlinear mass change,
    div B, and the agreement with prediction.npz where it exists (the final state is read if state is true or the
    prediction exists). Returns (ok, notes, rec, data)."""
    pp = run / 'prediction.npz'
    ok, notes, d = base_checks(run, cj, state=state or pp.exists())
    rec = dict(chunks=d['chunks']) if d else {}
    if d is None:
        return False, notes, rec, None
    if d['cfl'] is None or d['cfl'].shape[0] != cj['nstep']:
        return False, notes, rec, None
    g, n, dt = d['g'], cj['nstep'], cj['dt']
    V = g.Lx*g.Ly*g.Lz
    sc = cj['scales']
    bud = cat_table(run, 'budget.dat')
    cons = cat_table(run, 'conservation.dat')
    ncol = 22 if (cj.get('reg') or {}).get('reg_on') else 20     # v2: columns 21-22 with reg_on (stage 1c)
    if bud is None or bud.shape != (n, ncol):
        notes.append('budget.dat: %s rows, nstep = %d, %d columns' % ('no' if bud is None else bud.shape, n, ncol))
        return False, notes, rec, None
    if cons is None:
        notes.append('no conservation.dat')
        return False, notes, rec, None
    cons, ndup = dedup_t(cons)
    rec['cons_rows_dropped'] = ndup
    if cons.shape != (n + 1, 27):
        notes.append('conservation.dat: %s rows after dropping %d, nstep + 1 = %d' % (cons.shape, ndup, n + 1))
        return False, notes, rec, None
    M0, Ed0 = cons[0, 2], cons[0, 7] - cons[0, 2]
    PS = V*sc[1]
    errP = float(np.abs(bud[:, 12:15] - bud[:, 15:18]).max()*dt/PS)
    errMN = float(np.abs(bud[:, 3]).max()*dt/M0)
    div = float(cons[:, 25:27].max())
    rec.update(err_P=errP, err_MN=errMN, divb=div)
    for name, val in (('P', errP), ('M (col 4)', errMN), ('div B', div)):
        if not val <= TOL_CONS:
            ok = False
            notes.append('%s: %.3g' % (name, val))
    cfl = d['cfl']
    rec.update(M_diss=float(bud[:, 4].sum()*dt/M0), err_M=float(np.abs(bud[:, 5]).max()*dt/M0),
               max6=float(np.abs(bud[:, 5]).max()), max12=float(np.abs(bud[:, 11]).max()),
               int6=float(np.abs(bud[:, 5]).sum()*dt), int12=float(np.abs(bud[:, 11]).sum()*dt),
               max_resN=float(np.abs(bud[:, 9]).max()/Ed0), eps_diss_int=float(bud[:, 10].sum()*dt/Ed0),
               E_fl=[float(cons[0, 8]), float(cons[-1, 8])], W_max=float(cfl[:, 3].max()),
               v_max=float(cfl[:, 4].max()), rho_min=float(cons[:, 17].min()), nit_max=int(cfl[:, 5].max()),
               nit_mean=float(cfl[:, 6].mean()))
    if pp.exists():
        pr = np.load(pp)
        dU = float((np.abs(d['U1'] - pr['u'])/svec(sc)).max())
        cs = {3: M0, 4: M0, 7: Ed0, 8: Ed0, 10: Ed0, 15: PS, 16: PS, 17: PS}
        pb = pr['budget']
        dB = max(abs(bud[i, c] - pb[i, c])/s for i in (0, n - 1) for c, s in cs.items())
        rec.update(pred_dU=dU, pred_budget=float(dB))
        if not dU <= TOL_PRED:
            ok = False
            notes.append('final state against the prediction: %.3g' % dU)
        if not dB <= TOL_PRED:
            ok = False
            notes.append('budget rows against the prediction: %.3g' % dB)
    d.update(bud=bud, cons=cons, V=V)
    return ok, notes, rec, d


def line(tag, ok, rec, keys, notes):
    parts = []
    for k in keys:
        v = rec.get(k)
        if v is None:
            continue
        parts.append('%s %s' % (k, ('%.3g' % v) if isinstance(v, float) else v))
    print('  %-22s %s  %s%s' % (tag, 'PASS' if ok else 'FAIL', ' '.join(parts),
                                ('  [' + '; '.join(notes) + ']') if notes else ''), flush=True)


def cases_of(root, sub):
    return sorted((root / sub).glob('*/case.json'))


# ---------------------------------------------------------------- A4a

def check_a4a(root):
    out, res = [], {}
    keys = ('err_P', 'err_MN', 'divb', 'pred_dU', 'pred_budget', 'tail', 'max6', 'max12', 'M_diss', 'W_max',
            'nit_max')
    for p in cases_of(root, 'a4a'):
        run = p.parent
        cj = json.load(open(p))
        ok, notes, rec, d = sr_checks(run, cj)
        if d is not None:
            rec['tail'] = tail(d['g'], d['U1'], cj['scales'])
            if cj['N'] >= 32 and not rec['tail'] <= A4A_TAIL:
                ok = False
                notes.append('tail %.3g' % rec['tail'])
        res[cj['state'], cj['N'], cj['f']] = rec
        out.append(dict(case=cj['case'], pass_=ok, notes=notes, **rec))
        line(cj['case'], ok, rec, keys, notes)
    for st in sorted({k[0] for k in res}):
        for N in sorted({k[1] for k in res if k[0] == st}):
            fs = sorted(k[2] for k in res if k[:2] == (st, N))
            if len(fs) < 3 or any('max6' not in res[st, N, f] for f in fs):
                if N == 32:
                    out.append(dict(case='%s_N%d ratios' % (st, N), pass_=False, notes=['runs missing or failed']))
                    print('  %s_N%d ratios: FAIL (runs missing or failed)' % (st, N))
                continue
            rat = {c: [res[st, N, fs[i]][c]/res[st, N, fs[i + 1]][c] for i in range(2)] for c in ('max6', 'max12')}
            notes = []
            ok = True
            if N == 32:
                ok = all(in_range(x, A4A_RATIO) for r in rat.values() for x in r)
                if not ok:
                    notes.append('ratios outside %s' % (A4A_RATIO,))
            out.append(dict(case='%s_N%d ratios' % (st, N), pass_=ok, notes=notes, judged=(N == 32),
                            ratio6=rat['max6'], ratio12=rat['max12']))
            print('  %-22s %s  max|col 6| ratios %.3f %.3f, max|col 12| ratios %.3f %.3f'
                  % ('%s_N%d ratios' % (st, N), ('PASS' if ok else 'FAIL') if N == 32 else 'record',
                     *rat['max6'], *rat['max12']), flush=True)
    return out


# ---------------------------------------------------------------- A4b

def check_a4b(root):
    out, prim = [], {}
    for p in cases_of(root, 'a4b'):
        run = p.parent
        cj = json.load(open(p))
        eps = cj['eps']
        if cj['code'] == 'SR':
            ok, notes, rec, d = sr_checks(run, cj)
            keys = ('err_P', 'err_MN', 'divb', 'pred_dU', 'pred_budget', 'tail', 'layer_ratio', 'M_diss', 'W_max')
            if d is not None:
                g = d['g']
                m = S3.Map(g, cj['theta'], None)
                prim['SR', eps] = (m.prim(d['U1']), m.prim(np.load(run / 'prediction.npz')['u']), g)
        else:
            ok, notes, d = base_checks(run, cj, parent=True)
            rec = dict(chunks=d['chunks']) if d else {}
            keys = ('pred_dU', 'dt_adv', 'tail', 'layer_ratio', 'parent_dM', 'parent_divb')
            if d is not None:
                g = d['g']
                pr = np.load(run / 'prediction.npz')
                dU = float(np.abs(d['U1'] - pr['u']).max())
                cfl = d['cfl']
                ddt = math.inf
                if cfl is not None and cfl.shape[0] == cj['nstep']:
                    ddt = max(float(np.abs(cfl[:, 2]/pr['dt_adv'][:-1] - 1).max()),
                              float(np.abs(cfl[0, 4:7]/pr['speeds'][0] - 1).max()))
                rec.update(pred_dU=dU, dt_adv=ddt,
                           dt_over_dt_adv=float(cj['dt']/cfl[:, 2].min()) if cfl is not None else None)
                if not dU <= TOL_PRED:
                    ok = False
                    notes.append('final state against the prediction: %.3g' % dU)
                if not ddt <= TOL_DTADV:
                    ok = False
                    notes.append('dt_adv or the speeds of cfl.dat against the prediction: %.3g' % ddt)
                cons = cat_table(run, 'conservation.dat')
                if cons is not None:
                    cons, _ = dedup_t(cons)
                    rec.update(parent_dM=float(np.abs(cons[:, 2]/cons[0, 2] - 1).max()),
                               parent_divb=float(cons[:, 18:20].max()))
                m = IR.ParentMap(g, TH_HAT, None)
                prim['parent', eps] = (m.prim(d['U1']), m.prim(pr['u']), g)
        if d is not None:
            rec['tail'] = tail(d['g'], d['U1'], cj['scales'])
            rec['layer_ratio'] = layer_ratio(d['g'], d['U1'], cj['scales'])
        out.append(dict(case=cj['case'], pass_=ok, notes=notes, **rec))
        line(cj['case'], ok, rec, keys, notes)
    eps_all = sorted({e for _, e in prim}, reverse=True)
    delta, delta_np = {}, {}
    for e in eps_all:
        if ('SR', e) in prim and ('parent', e) in prim:
            s, pa = prim['SR', e], prim['parent', e]
            delta[e] = IR.prim_diff(s[2], s[0], pa[0], e)[0]
            delta_np[e] = IR.prim_diff(s[2], s[1], pa[1], e)[0]
    notes = []
    rec = dict(delta={str(e): delta[e] for e in delta}, delta_numpy={str(e): delta_np[e] for e in delta_np})
    if all(e in delta for e in (0.1, 0.05, 0.025)):
        r1, r2 = delta[0.1]/delta[0.05], delta[0.05]/delta[0.025]
        rec.update(r1=r1, r2=r2)
        ok = in_range(r2, A4B_R2) and in_range(r1, A4B_R1)
        if not ok:
            notes.append('r1 %.4f r2 %.4f' % (r1, r2))
    else:
        ok = False
        notes.append('Delta missing for eps in %s' % sorted(set((0.1, 0.05, 0.025)) - set(delta)))
    out.append(dict(case='limit', pass_=ok, notes=notes, **rec))
    print('  %-22s %s  Delta %s  (numpy %s)  r1 %s r2 %s%s'
          % ('limit', 'PASS' if ok else 'FAIL', ' '.join('%.4e' % delta[e] for e in delta),
             ' '.join('%.4e' % delta_np[e] for e in delta_np), '%.4f' % rec['r1'] if 'r1' in rec else '-',
             '%.4f' % rec['r2'] if 'r2' in rec else '-', ('  [' + '; '.join(notes) + ']') if notes else ''))
    return out


# ---------------------------------------------------------------- A5a

def mode110(u, sc):
    """gen_a4a5.mode110: the coefficients of k = (1, 1, 0) in units of the scales."""
    return u[:, 1, 0, 1]/svec(sc)[:, 0, 0, 0]


def check_a5a(root):
    out, cs = [], {}
    keys = ('err_P', 'err_MN', 'divb', 'pred_dU', 'pred_budget', 'tail', 'c110', 'W_max', 'nit_max')
    for p in cases_of(root, 'a5a'):
        run = p.parent
        cj = json.load(open(p))
        ok, notes, rec, d = sr_checks(run, cj)
        if d is not None:
            rec['tail'] = tail(d['g'], d['U1'], cj['scales'])
            c = mode110(d['U1'], cj['scales'])
            cs[cj['state'], cj['a']] = c
            rec['c110'] = float(np.linalg.norm(c))
            if not rec['tail'] <= A4A_TAIL:
                ok = False
                notes.append('tail %.3g' % rec['tail'])
        out.append(dict(case=cj['case'], pass_=ok, notes=notes, **rec))
        line(cj['case'], ok, rec, keys, notes)
    for st in sorted({k[0] for k in cs} | {json.load(open(p))['state'] for p in cases_of(root, 'a5a')}):
        amps = sorted((a for s, a in cs if s == st), reverse=True)
        if len(amps) < 3:
            out.append(dict(case='%s amplitude scaling' % st, pass_=False, notes=['runs missing or failed']))
            print('  %s amplitude scaling: FAIL (runs missing or failed)' % st)
            continue
        rho = {}
        for a1, a2 in zip(amps[:-1], amps[1:]):
            x1, x2 = cs[st, a1]/a1**2, cs[st, a2]/a2**2
            rho[a1] = float(np.linalg.norm(x1 - x2)/np.linalg.norm(x2))
        ok = abs(rho[amps[1]]) <= A5A_RHO*abs(rho[amps[0]])
        notes = [] if ok else ['rho(%g) %.3g > %.1f rho(%g) %.3g' % (amps[1], rho[amps[1]], A5A_RHO, amps[0],
                                                                     rho[amps[0]])]
        out.append(dict(case='%s amplitude scaling' % st, pass_=ok, notes=notes,
                        rho={str(k): v for k, v in rho.items()}, ratio=rho[amps[1]]/rho[amps[0]]))
        print('  %-22s %s  rho(%g) %.4e rho(%g) %.4e ratio %.4f'
              % ('%s amplitude scaling' % st, 'PASS' if ok else 'FAIL', amps[0], rho[amps[0]], amps[1],
                 rho[amps[1]], rho[amps[1]]/rho[amps[0]]))
    return out


# ---------------------------------------------------------------- A5b

def low_k(K):
    """Signed wavenumbers of the axes of reduce_out3d.index_low: kx, kz = 0..K, -K..-1 and ky = 0..K."""
    ik = np.concatenate([np.arange(0, K + 1), np.arange(-K, 0)])
    return ik, ik, np.arange(0, K + 1)


def spectral_means(spec2d, sc):
    """Energy-weighted means of k_perp and k_par (k = 0 left out) per record."""
    s2 = svec(sc)[:, 0, 0, 0]**2
    e = (spec2d/s2[None, :, None, None]).sum(1)
    e[:, 0, 0] = 0.0
    kpe = np.arange(e.shape[1])[None, :, None]
    kpa = np.arange(e.shape[2])[None, None, :]
    tot = e.sum((1, 2))
    return (e*kpe).sum((1, 2))/tot, (e*kpa).sum((1, 2))/tot


def check_a5b(root):
    out, red = [], {}
    keys = ('err_P', 'err_MN', 'divb', 'pred_dU', 'pred_budget', 'layer_max', 'max6', 'max12', 'W_max', 'rho_min',
            'nit_max')
    for p in cases_of(root, 'a5b'):
        run = p.parent
        cj = json.load(open(p))
        ok, notes, rec, d = sr_checks(run, cj, state=False)
        rp = run / 'reduced.npz'
        if not rp.exists():
            ok = False
            notes.append('no reduced.npz')
        else:
            r = np.load(rp)
            t, dt = r['t'], cj['dt']
            idx = []
            for st in cj['record_steps']:
                ts = st*dt
                j = np.nonzero(np.abs(t - ts) <= TOL_REC_T*max(ts, dt))[0]
                if len(j) != 1:
                    ok = False
                    notes.append('%d records at step %d' % (len(j), st))
                else:
                    idx.append(int(j[0]))
            s2 = svec(cj['scales'])[:, 0, 0, 0]**2
            le = (r['layer']/s2[None, :, None]).sum(1)
            kc = cj['k_c']
            lay = [float(x) for x in le[:, kc]/le[:, kc//2]]
            kpe, kpa = spectral_means(r['spec2d'], cj['scales'])
            rec.update(t_records=[float(x) for x in t], extra_records=len(t) - len(idx),
                       n_dropped=int(r['n_dropped']), layer=lay, layer_max=max(lay[i] for i in idx) if idx else None,
                       kperp_mean=[float(x) for x in kpe], kpar_mean=[float(x) for x in kpa])
            if not all(lay[i] <= A5B_LAYER for i in idx):      # a nan (layer k_c//2 empty) fails as well
                ok = False
                notes.append('layer ratio %.3g > %.0e' % (max(lay[i] for i in idx), A5B_LAYER))
            if len(idx) == len(cj['record_steps']):
                red[cj['N'], cj['f']] = (r['low'][idx[-1]], int(r['K']), cj['scales'])
            pp = run / 'prediction.npz'
            if pp.exists() and len(idx) == len(cj['record_steps']):
                pr = np.load(pp)
                g = G.Grid(*cj['grid'])
                import reduce_out3d as RO
                ix, iz, iy = RO.index_low(g)
                sv = svec(cj['scales'])
                ks = [int(x) for x in pr['kept_steps']]
                dk = [float((np.abs(r['low'][i] - pr['kept'][ks.index(st)][np.ix_(range(S3.NF), ix, iz, iy)])/sv).max())
                      for st, i in zip(cj['record_steps'], idx) if st in ks]
                rec['low_vs_kept'] = dk
        out.append(dict(case=cj['case'], pass_=ok, notes=notes, **rec))
        line(cj['case'], ok, rec, keys, notes)
    # O(dt^3) at N = 32
    res = {(o['case']): o for o in out}
    a, b = res.get('N32_f1', {}), res.get('N32_f2', {})
    if 'int6' in a and 'int6' in b:
        rat = [a['int6']/b['int6'], a['int12']/b['int12']]
        ok = all(in_range(x, A5B_INT) for x in rat)
        out.append(dict(case='N32 ratios', pass_=ok, notes=[] if ok else ['outside %s' % (A5B_INT,)],
                        int6_ratio=rat[0], int12_ratio=rat[1]))
        print('  %-22s %s  int|col 6| ratio %.3f, int|col 12| ratio %.3f' % ('N32 ratios', 'PASS' if ok else 'FAIL',
                                                                             *rat))
    else:
        out.append(dict(case='N32 ratios', pass_=False, notes=['runs missing or failed']))
        print('  N32 ratios: FAIL (runs missing or failed)')
    # convergence of |k|_inf <= 3 at t_end (the scales of N = 32, f = 1)
    if all((N, 1) in red for N in (32, 64, 128)):
        K = red[32, 1][1]
        kx, kz, ky = low_k(K)
        sel = (np.abs(kx)[:, None, None] <= A5B_LOW) & (np.abs(kz)[None, :, None] <= A5B_LOW) & \
              (ky[None, None, :] <= A5B_LOW)
        sv = svec(red[32, 1][2])

        def dl(n1, n2):
            return float((np.abs(red[n1, 1][0] - red[n2, 1][0])/sv).max(0)[sel].max())
        d1, d2 = dl(32, 64), dl(64, 128)
        ok = d2 <= d1/2
        out.append(dict(case='convergence', pass_=ok, notes=[] if ok else ['delta_low(64,128) > delta_low(32,64)/2'],
                        delta_32_64=d1, delta_64_128=d2, ratio=d1/d2))
        print('  %-22s %s  delta_low(32,64) %.4e delta_low(64,128) %.4e ratio %.3f'
              % ('convergence', 'PASS' if ok else 'FAIL', d1, d2, d1/d2))
    else:
        out.append(dict(case='convergence', pass_=False, notes=['records of N = 32, 64, 128 at f = 1 missing']))
        print('  convergence: FAIL (records of N = 32, 64, 128 at f = 1 missing)')
    return out


# ---------------------------------------------------------------- earlier runs (record only)

def old_record(dirs):
    """P and the nonlinear mass change of every budget.dat under dirs (record only)."""
    rows = []
    for top in dirs:
        for bp in sorted(Path(top).rglob('budget.dat')):
            run = bp.parent
            if not (run / 'case.json').exists() or not (run / 'conservation.dat').exists():
                continue
            cj = json.load(open(run / 'case.json'))
            bud = G.read_table(bp)
            cons = G.read_table(run / 'conservation.dat')
            if not bud.size or not cons.size:
                continue
            g = G.Grid(*cj['grid'])
            V = g.Lx*g.Ly*g.Lz
            dt = cj['dt']
            rows.append(dict(run=os.path.relpath(run, REPO),
                             err_P=float(np.abs(bud[:, 12:15] - bud[:, 15:18]).max()*dt/(V*cj['scales'][1])),
                             err_MN=float(np.abs(bud[:, 3]).max()*dt/cons[0, 2])))
    if rows:
        nP = sum(r['err_P'] <= TOL_CONS for r in rows)
        nM = sum(r['err_MN'] <= TOL_CONS for r in rows)
        print('earlier runs (record): %d budget.dat; P <= %.0e in %d, M (col 4) <= %.0e in %d; max P %.3g, max M %.3g'
              % (len(rows), TOL_CONS, nP, TOL_CONS, nM, max(r['err_P'] for r in rows),
                 max(r['err_MN'] for r in rows)))
    return rows


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--runs', default=str(REPO / 'tests/SRMHD_COMP_ISOTH/runs/a4a5'))
    ap.add_argument('--out')
    ap.add_argument('--tests', default='a4a,a4b,a5a,a5b')
    ap.add_argument('--old', nargs='*', default=[str(REPO / 'tests/SRMHD_COMP_ISOTH/runs' / x) for x in
                                                  ('a1a3', 'a3b')])
    args = ap.parse_args()
    root = Path(args.runs).resolve()
    fn = dict(a4a=check_a4a, a4b=check_a4b, a5a=check_a5a, a5b=check_a5b)
    summary, npass, ntot = {}, 0, 0
    for t in args.tests.split(','):
        print(t.upper(), flush=True)
        res = fn[t](root)
        summary[t] = res
        judged = [r for r in res if r.get('judged', True)]
        npass += sum(r['pass_'] for r in judged)
        ntot += len(judged)
        print('%s: %d/%d PASS' % (t.upper(), sum(r['pass_'] for r in judged), len(judged)), flush=True)
    summary['earlier'] = old_record([d for d in args.old if Path(d).exists()])
    out = Path(args.out) if args.out else root / 'summary.json'
    out.write_text(json.dumps(summary, indent=1, default=float))
    print('total: %d/%d PASS' % (npass, ntot))
    sys.exit(0 if npass == ntot else 1)


if __name__ == '__main__':
    main()
