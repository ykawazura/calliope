#!/usr/bin/env python3
"""Check A6 of SRMHD_COMP_ISOTH (decaying turbulence) against the criteria of tests/SRMHD_COMP_ISOTH/README.md
(### A6 減衰乱流（TSUBAME）, written before the runs) and record its diagnostics.

    python3 analyze_a6.py [--runs DIR] [--out FILE] [--batch 1|2]
        (default tests/SRMHD_COMP_ISOTH/runs/a6 and DIR/summary.json; the time series go to series_a6.npz next to
        FILE; --batch b checks only the cases of DIR/cases_<b>.txt)

Reads, for each run directory made by gen_a6.py: case.json, exit_status, calliope.out.std, the failure files,
restart/time.dat, cfl.dat, conservation.dat and budget.dat (the tables of chunk_1/, chunk_2/, ... and of the run
directory concatenated, as analyze_a4a5.py reads them) and reduced_a6.npz (written on TSUBAME by reduce_a6.py).

Class of a run (one of):
  complete_resolved    完走・解像     exit 0; every step of record_steps has a record, the layer ratio (layer k_c over
                                      layer k_c//2 of the conserved fields over the scales of case.json, as A5b) is
                                      <= LAYER at every record (layer_ratio), and |int res_N dt| and |int err_t dt|
                                      (budget.dat columns 10 and 12) are <= RES E_dB0
  complete_unresolved  完走・未解像   exit 0 otherwise
  stopped              停止           the code stopped the run: exit /= 0 with an "ABORT:" line in calliope.out.std
                                      (failed recovery, failed closure of q, non-finite value or |ln D| > s_abort),
                                      or exit_status dt_stop or dt_changed (reset_dt; this cannot occur in A6,
                                      since dt_cfl depends only on the grid)
  run_failure          実行の失敗     any other end: incomplete (wall time or the file terminate), exit /= 0 without
                                      an ABORT line, any other exit_status, or output without exit_status
  not_run              未実行         no exit_status and no output
A run passes if it is complete_* and passes the identities, or if it is stopped and its cause is found.
  identities: analyze_a4a5.sr_checks (exit 0, no failure files, tt = nstep dt, the rows and dt of cfl.dat, err_P,
              err_MN and div B <= 1e-12); |sum of col 7 dt - (E_end - E_0)| <= TOL_ECLOSE (E_0 - M_0) (the energy
              budget closes over the concatenated tables); reduced_a6.npz with nfail = 0 at every record.
  cause:      recovery or closure: the files recovery_fail_p*.dat or closure_fail_p*.dat, whose counts add up to
              the number of the ABORT line; non-finite: at least one "invalid state" line; dt_stop, dt_changed: the
              status itself.
The exit code is 0 only if every case checked passes (run_failure and not_run fail).

Recorded without a pass/fail:
  series_a6.npz, arrays "<case>/<name>":
    rows of conservation.dat: t; sigma_b = int b^2/(h int rho); beta = 2 Theta int rho/int b^2;
      dB = sqrt(E_dB/E_Bmean) (= dB_rms/B0); v_rms = sqrt(int v^2/V) and u_rms = sqrt(int u^2/V) (volume means,
      u = W v, c = 1); M_s = v_rms/a; M_f = v_rms/c_f with c_f = srmhd_ref.magnetosonic_speeds at sigma_b(t)
      and 90 degrees; e = E_fluc/E_fluc(t = 0), E_fluc = E - M (1 + 3 Theta) - E_Bmean; rho_min, rho_max,
      W_max, v_max, nit_max, nit_mean, divb_rms, divb_max, dM = (M - M0)/M0;
    rows of budget.dat (t_b = t + dt, the end of the step): the integrals I_qW (heat bath, col 9), I_diss
      (col 11), I_resN (col 10), I_errt (col 12) over E_dB0, and I_Mdiss (col 5) over M0; with the 22 columns of
      v2 (reg_on, stage 1c) also I_reg (col 21, contained in cols 8 and 10) and I_resN_noreg (col 10 - col 21)
      over E_dB0, and I_Mreg (col 22, contained in col 4) over M0.
  per record of reduced_a6.npz:
    chi_all, chi_hi: E_vc/(E_vc + E_vs) over |k|_inf >= 1 and over |k|_inf >= k_c//2 (play);
    r_lnrho, r_Bperp: play layer k_c over layer k_c//2 of ln rho and of B_perp (layer_ratio);
    shock judgement: (i) chi_hi > chi_all; (ii) r_lnrho >= STEEP (r_Bperp is recorded only); (iii) among the NSHK
      cells of smallest div v that have a direction n (n /= 0), at least SHK_MIN have a converging fast or slow
      family: lambda_k(cell - o) - lambda_k(cell + o) > TOL_LAM, the eigenvalues of srmhd_ref.char_speeds along
      n sorted by the real part (k = 0, 5 fast, 1, 4 Alfven, 2, 3 slow). A record is a shock candidate only if
      (i), (ii) and (iii) hold; the Mach numbers are recorded but not used. (i) and (iii) also hold in smooth
      compressive flow (at every record t > 0 of the decaying run of test_analyze_a6.py), so they are necessary
      conditions only, and (ii) decides;
    the exact speeds of the NTOP cells of largest bound: max |Re lambda| along x, y, z and v/|v| against the
      bound (|v| + c_f)/(1 + |v| c_f) and against 1, and max |Im lambda|;
    the pointwise extremes (pt), the layer ratio, and the monitors of the record against the row of
      conservation.dat at the same step (relative to M0, E0, int b^2 at t = 0 and V; div B absolute).
  convergence: max |e_1 - e_2| over the common times of N = 32 and 64, and of N = 64 and 128 at f = 1, and of
    f = 1 and 2 at N = 64, with I_errt at the end of both runs and the last layer energies.
  stopped runs: the cause, message, step, stage, t, number of points, and the listed rows (cell, status, nit,
    residual, D and W = sqrt(1 + y) for the recovery; den, q, rho, W, |v| for the closure; field and value of
    the invalid state).
Needs tests/SRMHD_COMP_ISOTH/ref/srmhd_ref.py (mpmath), so it runs on the local machine.
"""
import argparse
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'ref'))
import analyze_a4a5 as AA     # noqa: E402
import srmhd_ref as R         # noqa: E402

LAYER = AA.A5B_LAYER    # 1e-2: layer k_c over layer k_c//2 at every record (resolved)
RES = 1e-3              # |int res_N dt|, |int err_t dt| <= RES E_dB0 (resolved)
EPS_LAYER = 1e-24       # layers at or below EPS_LAYER times the sum over the layers count as 0 (layer_ratio)
TOL_ECLOSE = 1e-10      # |sum col 7 dt - (E_end - E_0)| <= TOL_ECLOSE (E_0 - M_0)
STEEP = 1e-2            # (ii): r_lnrho >= STEEP
TOL_LAM = 1e-12         # (iii): lambda_k(-) - lambda_k(+) > TOL_LAM
SHK_MIN = 8             # (iii): cells of NSHK = 16 with a converging fast or slow family
TOL_VDIR = 1e-14        # |v| above which v/|v| is a direction of the exact speeds
CLASSES = dict(complete_resolved='完走・解像', complete_unresolved='完走・未解像', stopped='停止',
               run_failure='実行の失敗', not_run='未実行')
MON_COL = dict(M=2, E=7, Efl=8, EB=10, EBm=11, EdB=12, rho=13, b2=14, v2=15, u2=16, divb_rms=25, divb_max=26)

RE_ABORT = re.compile(r'\[proc\s+\d+\] ABORT: (.*\S)')
RE_REC = re.compile(r'recovery failed at\s+(\d+) points \(step\s+(\d+), stage\s+(\d+)\)')
RE_CLO = re.compile(r'closure of q failed at\s+(\d+) points \(step\s+(\d+), stage\s+(\d+)\)')
RE_BAD = re.compile(r'invalid state at t =\s*(\S+), step\s+(\d+), stage\s+(\d+): (\w+)\(ix, iy, iz\) = '
                    r'\(\s*(-?\d+),\s*(-?\d+),\s*(-?\d+)\) =\s*(\S+)')
RE_NBAD = re.compile(r'\]\s+(\d+) invalid values on this rank')
RE_TRAIL = re.compile(r'#\s+(\d+) failures on this rank')
NONFINITE = 'non-finite value or |ln D| > s_abort'
NROWS = 20              # rows of the failure files kept in the summary


# ---------------------------------------------------------------- status and stops

def status_of(run):
    """(class or 'complete', exit_status). 'complete' is refined by the criteria."""
    p = run / 'exit_status'
    if not p.exists():
        out = any((run / n).exists() for n in ('calliope.out.std', 'conservation.dat', 'chunk_1', 'restart'))
        return ('run_failure', 'missing (output exists)') if out else ('not_run', 'missing')
    st = p.read_text().strip()
    if st == 'exit 0':
        return 'complete', st
    if st in ('dt_stop', 'dt_changed'):
        return 'stopped', st
    if re.fullmatch(r'exit -?\d+', st) and RE_ABORT.search(stdout_of(run)):
        return 'stopped', st
    return 'run_failure', st


def stdout_of(run):
    p = run / 'calliope.out.std'
    return p.read_text(errors='replace') if p.exists() else ''


def fail_rows(run, pattern):
    """Rows (token lists) and the sum of the trailing counts of the failure files of the run directory."""
    rows, total, files = [], 0, sorted(run.glob(pattern))
    for f in files:
        for ln in f.read_text().splitlines():
            m = RE_TRAIL.search(ln)
            if m:
                total += int(m.group(1))
            elif ln.strip() and not ln.startswith('#'):
                rows.append(ln.split())
    return rows, total, len(files)


def stop_info(run, st):
    """Cause of a stop of the code. Returns (found, notes, info)."""
    if st in ('dt_stop', 'dt_changed'):
        return True, [], dict(cause='cfl', message=st)
    text = stdout_of(run)
    msgs = sorted({m.group(1) for m in RE_ABORT.finditer(text)})
    info = dict(message='; '.join(msgs))
    notes = []
    for cause, rx, pat in (('recovery', RE_REC, 'recovery_fail_p*.dat'), ('closure', RE_CLO, 'closure_fail_p*.dat')):
        ms = [rx.search(m) for m in msgs]
        ms = [m for m in ms if m]
        if not ms:
            continue
        npts, step, stage = (int(x) for x in ms[0].groups())
        rows, total, nfiles = fail_rows(run, pat)
        info.update(cause=cause, n_points=npts, step=step, stage=stage, n_files=nfiles, n_listed=len(rows))
        if cause == 'recovery':
            lst = [dict(step=int(r[0]), t=float(r[1]), cell=[int(x) for x in r[2:5]], status=r[8], nit=int(r[9]),
                        res=float(r[10]), D=float(r[11]), W=math.sqrt(1 + float(r[18]))) for r in rows]
        else:
            lst = [dict(step=int(r[0]), t=float(r[1]), cell=[int(x) for x in r[2:5]], den=float(r[8]), q=float(r[9]),
                        D=float(r[10]), rho=float(r[11]), W=float(r[12]), vabs=float(r[13])) for r in rows]
        info['rows'] = lst[:NROWS]
        if lst:
            info['t'] = min(x['t'] for x in lst)
            if cause == 'recovery':
                info.update(W_max=max(x['W'] for x in lst), nit_max=max(x['nit'] for x in lst),
                            statuses=sorted({x['status'] for x in lst}))
        found = bool(lst) and total == npts and all(x['step'] == step for x in lst)
        if not found:
            notes.append('%s: %d listed rows, counts %d, ABORT %d points at step %d'
                         % (cause, len(lst), total, npts, step))
        return found, notes, info
    if NONFINITE in msgs:
        bad = [m.groups() for m in RE_BAD.finditer(text)]
        lst = [dict(t=float(b[0]), step=int(b[1]), stage=int(b[2]), field=b[3], cell=[int(x) for x in b[4:7]],
                    value=float(b[7])) for b in bad]
        info.update(cause='invalid_state', n_points=sum(int(m.group(1)) for m in RE_NBAD.finditer(text)),
                    n_listed=len(lst), rows=lst[:NROWS])
        if lst:
            info.update(t=lst[0]['t'], step=lst[0]['step'], stage=lst[0]['stage'],
                        fields=sorted({x['field'] for x in lst}))
        else:
            notes.append('non-finite: no "invalid state" line')
        return bool(lst), notes, info
    info['cause'] = 'other'
    notes.append('ABORT of another kind: %s' % info['message'])
    return False, notes, info


# ---------------------------------------------------------------- tables and series

def tables(run):
    """(budget rows, conservation rows without the repeated rows of the seams) or None for each."""
    bud = AA.cat_table(run, 'budget.dat')
    cons = AA.cat_table(run, 'conservation.dat')
    if cons is not None:
        cons = AA.dedup_t(cons)[0]
    return bud, cons


def fast_perp(th, sig):
    return np.array([R.magnetosonic_speeds(th, float(s), math.pi/2)[1] for s in sig])


def series(cj, bud, cons):
    th, h, V = cj['theta'], cj['h'], cj['volume']
    s = {}
    if cons is not None and cons.ndim == 2 and cons.shape[1] == 27:
        sig = cons[:, 14]/(h*cons[:, 13])
        vr = np.sqrt(cons[:, 15]/V)
        ef = cons[:, 7] - cons[:, 2]*(1 + 3*th) - cons[:, 11]
        s.update(t=cons[:, 0], sigma_b=sig, beta=2*th*cons[:, 13]/cons[:, 14], dB=np.sqrt(cons[:, 12]/cons[:, 11]),
                 v_rms=vr, u_rms=np.sqrt(cons[:, 16]/V), M_s=vr/cj['a'], M_f=vr/fast_perp(th, sig), e=ef/ef[0],
                 rho_min=cons[:, 17], rho_max=cons[:, 18], W_max=cons[:, 21], v_max=cons[:, 22],
                 nit_max=cons[:, 23], nit_mean=cons[:, 24], divb_rms=cons[:, 25], divb_max=cons[:, 26],
                 dM=cons[:, 3])
    if bud is not None and bud.ndim == 2 and bud.shape[1] in (20, 22):
        dt = bud[:, 1]
        Ed = cj['E_dB0']
        s.update(t_b=bud[:, 0] + dt, I_qW=np.cumsum(bud[:, 8]*dt)/Ed, I_diss=np.cumsum(bud[:, 10]*dt)/Ed,
                 I_resN=np.cumsum(bud[:, 9]*dt)/Ed, I_errt=np.cumsum(bud[:, 11]*dt)/Ed,
                 I_Mdiss=np.cumsum(bud[:, 4]*dt)/cj['M0'])
        if bud.shape[1] == 22:
            s.update(I_reg=np.cumsum(bud[:, 20]*dt)/Ed, I_Mreg=np.cumsum(bud[:, 21]*dt)/cj['M0'],
                     I_resN_noreg=np.cumsum((bud[:, 9] - bud[:, 20])*dt)/Ed)
    return s


def series_summary(cj, s):
    r = {}
    if 't' in s:
        r.update(t_last=float(s['t'][-1]), t_last_TA=float(s['t'][-1]/cj['T_A']))
        for k in ('M_s', 'M_f', 'v_rms', 'u_rms', 'W_max', 'v_max', 'rho_max', 'nit_max', 'divb_rms', 'divb_max'):
            r[k + '_max'] = float(s[k].max())
        r['rho_min_min'] = float(s['rho_min'].min())
        r['dM_absmax'] = float(np.abs(s['dM']).max())
        for k in ('sigma_b', 'beta'):
            r[k + '_range'] = [float(s[k].min()), float(s[k].max())]
        for k in ('dB', 'e', 'M_s', 'M_f', 'v_rms'):
            r[k + '_end'] = float(s[k][-1])
        r['dB_0'] = float(s['dB'][0])
    if 't_b' in s:
        for k in ('I_qW', 'I_diss', 'I_resN', 'I_errt', 'I_Mdiss', 'I_reg', 'I_Mreg', 'I_resN_noreg'):
            if k in s:
                r[k + '_end'] = float(s[k][-1])
    return r


# ---------------------------------------------------------------- exact speeds

def frame(n):
    """(e2, e3) with (n, e2, e3) orthonormal, for unit vectors n (k, 3)."""
    a = np.where((np.abs(n[:, 0]) < 0.9)[:, None], np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]))
    e2 = np.cross(n, a)
    e2 = e2/np.linalg.norm(e2, axis=1)[:, None]
    return e2, np.cross(n, e2)


def char_along(th, prim, n):
    """Eigenvalues (k, 6) of the states prim (k, 7) = (rho, v, B) along the unit vectors n (k, 3), sorted by the
    real part: srmhd_ref.char_speeds of P = (rho, v.n, v.e2, v.e3, B.e2, B.e3) with B_x = B.n."""
    if len(prim) == 0:
        return np.zeros((0, 6), complex)
    e2, e3 = frame(n)
    v, B = prim[:, 1:4], prim[:, 4:7]
    P = np.array([prim[:, 0], (v*n).sum(1), (v*e2).sum(1), (v*e3).sum(1), (B*e2).sum(1), (B*e3).sum(1)])
    lam = R.char_speeds(th, P, (B*n).sum(1))
    return np.take_along_axis(lam, np.argsort(lam.real, axis=1, kind='stable'), axis=1)


def top_speeds(th, tp, tg):
    """max |Re lambda| along x, y, z and v/|v| of the cells tp against the bound 1 - tg and 1, max |Im lambda|."""
    k = len(tp)
    lam, im = np.zeros(k), np.zeros(k)

    def upd(sel, n):
        ls = char_along(th, tp[sel], n)
        lam[sel] = np.maximum(lam[sel], np.abs(ls.real).max(1))
        im[sel] = np.maximum(im[sel], np.abs(ls.imag).max(1))
    al = np.ones(k, bool)
    for d in np.eye(3):
        upd(al, np.tile(d, (k, 1)))
    va = np.sqrt((tp[:, 1:4]**2).sum(1))
    mv = va > TOL_VDIR
    if mv.any():
        upd(mv, tp[mv, 1:4]/va[mv, None])
    bound = 1 - tg
    return dict(lam_max=float(lam.max()), lam_over_bound=float((lam/bound).max()), bound_max=float(bound.max()),
                lam_imag=float(im.max()), n_vdir=int(mv.sum()))


def converging(th, sm, sp, n):
    """(cells with n /= 0, of them with a converging fast family, slow family, either)."""
    val = np.linalg.norm(n, axis=1) > 0
    if not val.any():
        return 0, 0, 0, 0
    dl = char_along(th, sm[val], n[val]).real - char_along(th, sp[val], n[val]).real
    fast = (dl[:, 0] > TOL_LAM) | (dl[:, 5] > TOL_LAM)
    slow = (dl[:, 2] > TOL_LAM) | (dl[:, 3] > TOL_LAM)
    return int(val.sum()), int(fast.sum()), int(slow.sum()), int((fast | slow).sum())


# ---------------------------------------------------------------- records

def match_records(cj, t, nmax=None):
    """Indices of the records at the steps of record_steps (up to step nmax), and notes."""
    dt, idx, notes = cj['dt'], [], []
    for st in cj['record_steps']:
        if nmax is not None and st > nmax:
            continue
        ts = st*dt
        j = np.nonzero(np.abs(t - ts) <= AA.TOL_REC_T*max(ts, dt))[0]
        if len(j) != 1:
            notes.append('%d records at step %d' % (len(j), st))
            idx.append(None)
        else:
            idx.append((st, int(j[0])))
    return idx, notes


def layer_ratio(x, kc):
    """x[kc]/x[kc//2] for the layer energies x of one quantity, with the layers at or below EPS_LAYER sum(x) taken
    as 0 (the roundoff of the transforms; the initial fields of A6 have no mode beyond |k|_inf = 4, and their
    layers beyond it are about 1e-33 of the sum): 0 if x[kc] is 0 (also when x[kc//2] is 0), inf if x[kc] > 0 =
    x[kc//2]."""
    eps = EPS_LAYER*float(np.sum(x))
    a, b = float(x[kc]), float(x[kc//2])
    if not a > eps:
        return 0.0
    return a/b if b > eps else float('inf')


def record(cj, r, i, st, cons):
    th, kc = cj['theta'], cj['k_c']
    P = list(r['PNAMES'])
    s2 = AA.svec(cj['scales'])[:, 0, 0, 0]**2
    le = (r['layer'][i]/s2[:, None]).sum(0)
    out = dict(step=st, t=float(r['t'][i]), t_TA=float(r['t'][i]/cj['T_A']), nfail=int(r['nfail'][i]),
               layer=layer_ratio(le, kc))
    if out['nfail']:
        return out
    play = r['play'][i]
    vc, vs = play[P.index('vc')], play[P.index('vs')]

    def chi(l0):
        tot = vc[l0:].sum() + vs[l0:].sum()
        return float(vc[l0:].sum()/tot) if tot > 0 else float('nan')

    def ratio(q):
        return layer_ratio(play[P.index(q)], kc)
    chi_all, chi_hi = chi(1), chi(kc//2)
    rl, rb = ratio('lnrho'), ratio('Bperp')
    nval, nfast, nslow, nconv = converging(th, r['shk_m'][i], r['shk_p'][i], r['shk_n'][i])
    c1 = bool(chi_hi > chi_all)
    c2 = bool(rl >= STEEP)
    c3 = bool(nconv >= SHK_MIN)
    out.update(chi_all=chi_all, chi_hi=chi_hi, r_lnrho=rl, r_Bperp=rb, n_valid=nval, n_fast=nfast, n_slow=nslow,
               n_conv=nconv, i=c1, ii=c2, iii=c3, candidate=c1 and c2 and c3,
               divv_shk=[float(r['shk_div'][i].min()), float(r['shk_div'][i].max())],
               pt={k: float(v) for k, v in zip(r['PTS'], r['pt'][i])},
               **top_speeds(th, r['top_prim'][i], r['top_gap'][i]))
    if cons is not None and st < len(cons) and abs(cons[st, 0] - out['t']) <= AA.TOL_REC_T*max(out['t'], cj['dt']):
        c0 = cons[0]
        sc = dict(M=c0[2], rho=c0[2], E=c0[7], Efl=c0[7], EB=c0[7], EBm=c0[7], EdB=c0[7], b2=c0[14],
                  v2=cj['volume'], u2=cj['volume'], divb_rms=1.0, divb_max=1.0)
        mon = dict(zip(r['MONS'], r['mon'][i]))
        out['mon_vs_cons'] = float(max(abs(mon[k] - cons[st, c])/sc[k] for k, c in MON_COL.items()))
    return out


# ---------------------------------------------------------------- one run

def judge(run, cj):
    cls, st = status_of(run)
    rec = dict(case=cj['case'], state=cj['state'], A=cj['A'], N=cj['N'], f=cj['f'], status=st)
    notes = []
    ok = False
    bud, cons = None, None
    if cls == 'complete':
        ok, n1, r1, d = AA.sr_checks(run, cj, state=False)
        notes += n1
        rec.update(r1)
        cls = None                                  # unjudged unless the tables are complete
        if d is not None:
            bud, cons = d['bud'], d['cons']
            ec = float(abs((bud[:, 6]*cj['dt']).sum() - (cons[-1, 7] - cons[0, 7]))/(cons[0, 7] - cons[0, 2]))
            rec['E_close'] = ec
            if not ec <= TOL_ECLOSE:
                ok = False
                notes.append('energy budget does not close: %.3g' % ec)
    elif cls == 'stopped':
        ok, n1, info = stop_info(run, st)
        notes += n1
        rec['stop'] = info
        bud, cons = tables(run)
    elif cls == 'run_failure':
        bud, cons = tables(run)
    s = series(cj, bud, cons)
    rec.update(series_summary(cj, s))
    if 't' in s and s['t'][0] == 0.0:
        rec['E_fluc_vs_case'] = float(abs((cons[0, 7] - cons[0, 2]*(1 + 3*cj['theta']) - cons[0, 11])
                                          / cj['E_fluc0'] - 1))
    sp = rec.get('stop', {})
    rec['recovery_failures'] = int(sp.get('cause') == 'recovery')     # the code stops at the first failed step
    rec['recovery_failed_points'] = sp.get('n_points', 0) if sp.get('cause') == 'recovery' else 0
    # records
    rp = run / 'reduced_a6.npz'
    recs = []
    if rp.exists() and cls in (None, 'stopped', 'run_failure'):
        r = np.load(rp)
        nmax = None if cls is None else (len(cons) - 1 if cons is not None else 0)
        idx, n2 = match_records(cj, r['t'], nmax)
        rec.update(t_records=[float(x) for x in r['t']], n_dropped=int(r['n_dropped']),
                   extra_records=len(r['t']) - sum(x is not None for x in idx))
        for x in idx:
            if x is not None:
                recs.append(record(cj, r, x[1], x[0], cons))
        nf = [x['t'] for x in recs if x['nfail']]
        if cls is None:
            notes += n2
            if n2:
                ok = False
            if nf:
                ok = False
                notes.append('recovery of reduce_a6 failed at t = %s' % nf)
        if len(r['t']):
            s2 = AA.svec(cj['scales'])[:, 0, 0, 0]**2
            rec['layer_end'] = [float(x) for x in (r['layer'][-1]/s2[:, None]).sum(0)]
    elif cls is None:
        ok = False
        notes.append('no reduced_a6.npz')
    elif cls == 'stopped':
        notes.append('no reduced_a6.npz (records not judged)')
    rec['records'] = recs
    if recs:
        lay = [x['layer'] for x in recs]
        rec['layer_max'] = float(max(lay))
        rec['shock_candidates_TA'] = [x['t_TA'] for x in recs if x.get('candidate')]
        for k in ('lam_max', 'lam_over_bound', 'lam_imag', 'mon_vs_cons'):
            v = [x[k] for x in recs if k in x]
            if v:
                rec[k] = float(max(v))
    if cls is None and 'E_close' in rec and len(recs) == len(cj['record_steps']):
        res_ok = abs(rec['I_resN_end']) <= RES and abs(rec['I_errt_end']) <= RES
        lay_ok = all(x['layer'] <= LAYER for x in recs)
        cls = 'complete_resolved' if res_ok and lay_ok else 'complete_unresolved'
    elif cls is None:
        ok = False
    rec.update(cls=cls, cls_ja=CLASSES.get(cls, '未判定'), pass_=bool(ok), notes=notes)
    return rec, s


# ---------------------------------------------------------------- convergence

def compare(s1, s2, r):
    """max |e_1 - e_2| over the rows of run 1 that run 2 has every r rows (run 2 has dt_1/r)."""
    if 'e' not in s1 or 'e' not in s2:
        return None
    e2, t2 = s2['e'][::r], s2['t'][::r]
    n = min(len(s1['e']), len(e2))
    dt = abs(t2[:n] - s1['t'][:n]).max()
    return dict(n_rows=int(n), t_end=float(s1['t'][n - 1]), t_mismatch=float(dt),
                max_de=float(np.abs(s1['e'][:n] - e2[:n]).max()))


def convergence(res, ser):
    by = {(x['state'], x['A'], x['N'], x['f']): x for x in res}
    out = []
    for (st, A, N, f), x in sorted(by.items()):
        pairs = []
        if f == 1 and (st, A, 2*N, 1) in by:
            pairs.append((st, A, 2*N, 1))
        if f == 1 and (st, A, N, 2) in by:
            pairs.append((st, A, N, 2))
        for y in pairs:
            c = compare(ser[x['case']], ser[by[y]['case']], 2)
            if c is None:
                continue
            c.update(a=x['case'], b=by[y]['case'], kind='N' if y[3] == f else 'dt',
                     I_errt_end=[x.get('I_errt_end'), by[y].get('I_errt_end')],
                     complete=[x['cls'] in ('complete_resolved', 'complete_unresolved'),
                               by[y]['cls'] in ('complete_resolved', 'complete_unresolved')])
            out.append(c)
            print('  record  %-20s %-20s max|de| %.3e over %d rows to t = %.4g (t mismatch %.1e), int err_t %s'
                  % (c['a'], c['b'], c['max_de'], c['n_rows'], c['t_end'], c['t_mismatch'],
                     ' '.join('%.3e' % v if v is not None else '-' for v in c['I_errt_end'])), flush=True)
    return out


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--runs', default=str(REPO / 'tests/SRMHD_COMP_ISOTH/runs/a6'))
    ap.add_argument('--out')
    ap.add_argument('--batch', type=int, choices=(1, 2))
    args = ap.parse_args()
    root = Path(args.runs).resolve()
    out = Path(args.out) if args.out else root / 'summary.json'
    paths = AA.cases_of(root, '.')
    missing = []
    if args.batch:
        names = {Path(x).name for x in (root / ('cases_%d.txt' % args.batch)).read_text().split()}
        have = {p.parent.name for p in paths}
        missing = sorted(names - have)
        paths = [p for p in paths if p.parent.name in names]
    res, ser = [], {}
    for p in paths:
        cj = json.load(open(p))
        rec, s = judge(p.parent, cj)
        res.append(rec)
        ser[cj['case']] = s
        cand = rec.get('shock_candidates_TA', [])
        print('  %-20s %-4s %-19s %-12s M_s %s M_f %s v_rms %s layer %s resN %s errt %s lam %s cand %s%s'
              % (rec['case'], 'PASS' if rec['pass_'] else 'FAIL', rec['cls'], rec['status'],
                 *('%.3g' % rec[k] if k in rec else '-' for k in ('M_s_max', 'M_f_max', 'v_rms_max', 'layer_max',
                                                                  'I_resN_end', 'I_errt_end', 'lam_max')),
                 ' '.join('%.2f' % t for t in cand) or '-',
                 ('  [' + '; '.join(rec['notes']) + ']') if rec['notes'] else ''), flush=True)
        if 'stop' in rec:
            sp = rec['stop']
            print('      stop: %s at t = %s (step %s, stage %s), %s points; %s'
                  % (sp.get('cause'), sp.get('t'), sp.get('step'), sp.get('stage'), sp.get('n_points'),
                     sp.get('message')), flush=True)
    for m in missing:
        print('  %-20s FAIL no case.json' % m)
    conv = convergence(res, ser)
    npass = sum(x['pass_'] for x in res)
    summary = dict(criteria=dict(LAYER=LAYER, RES=RES, EPS_LAYER=EPS_LAYER, TOL_ECLOSE=TOL_ECLOSE, STEEP=STEEP,
                                 TOL_LAM=TOL_LAM, SHK_MIN=SHK_MIN, TOL_CONS=AA.TOL_CONS, TOL_T=AA.TOL_T,
                                 TOL_REC_T=AA.TOL_REC_T),
                   runs=str(root), batch=args.batch, cases=res, missing=missing, convergence=conv,
                   n_cases=len(res), n_pass=npass,
                   classes={k: sum(x['cls'] == k for x in res) for k in CLASSES})
    out.write_text(json.dumps(summary, indent=1, default=float))
    np.savez_compressed(out.with_name('series_a6.npz'),
                        **{'%s/%s' % (c, k): v for c, s in ser.items() for k, v in s.items()})
    print('%d of %d cases pass%s; classes %s'
          % (npass, len(res), ', %d missing' % len(missing) if missing else '',
             ' '.join('%s %d' % (k, v) for k, v in summary['classes'].items() if v)))
    sys.exit(0 if npass == len(res) and not missing and res else 1)


if __name__ == '__main__':
    main()
