#!/usr/bin/env python3
"""Stage 1e: reproduce and diagnose the stop of cold A1 at 128^3.

The rules are those fixed before the job in README, '段階 1e'. Run on the TSUBAME
login node with one BLAS thread. No run output is changed. Only summary_1e.json
and series_1e.npz in --out (default --runs) are written. Exit 2 means the measured
estimate for R0 plus R1 exceeds the approved 900 s; no further RHS is evaluated.
Exit 1 means an execution/read prerequisite failed, not a verdict on H2 or H4.

    python3 analyze_1e.py [--runs DIR] [--source RUN] [--out DIR]

Cells are zero based (x,y,z), except E3.stop.cells, the unchanged one-based
Fortran failure listing from failure_points. Real arrays are ordered (x,z,y).
All tabular columns mentioned in comparisons are one based. Only conservation
column 4 is omitted in E2. The momentum decomposition is filtered exactly like
the RHS: DiagMap's flux already includes regularization, which is subtracted
and reported as a fourth term. Values normalized by dt/Spar are instantaneous
RHS projections; they are not increments of an RK stage.
"""
import argparse
import gc
import hashlib
import json
import math
import resource
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_v2 as AV          # noqa: E402
import check_stop_a6 as CS       # noqa: E402
import diag_stop_a6 as D         # noqa: E402
import gen_ic as G               # noqa: E402
import srmhd_reg as R            # noqa: E402
import srmhd_rhs3d as S3         # noqa: E402
import stop_v2 as V              # noqa: E402

RUNS = HERE.parent / 'runs'
PARTS = ('flux', 'heat', 'diss', 'reg')
LND = ('flux', 'diss', 'reg')
RV = D.RV + ('reg_par', 'dlnD_reg')
N_TA, N_A, N_LAST, N_START = 1664, 730, 754, 750
MAX_SECONDS = 900.0


def read_text_table(path):
    """Header lines and data lines without newlines, preserving all other spacing."""
    header, rows = [], []
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.lstrip().startswith('#'):
            if not rows:
                header.append(line)
        else:
            rows.append(line)
    return header, rows


def compare_lines(actual, expected, omit=(), unordered=False):
    """Strict lines, or exact token strings after omitting one-based columns.
    Returns the first mismatch, including one-based row and column. Numeric
    equality does not replace equality of the printed values.
    """
    aa, bb = list(actual), list(expected)
    def tokens(s):
        return tuple(v for i, v in enumerate(s.split(), 1) if i not in omit)
    if unordered:
        aa.sort(key=tokens)
        bb.sort(key=tokens)
    for i, (a, b) in enumerate(zip(aa, bb), 1):
        if (tokens(a) == tokens(b)) if omit else (a == b):
            continue
        at, bt = a.split(), b.split()
        cols = [j for j in range(max(len(at), len(bt))) if j + 1 not in omit
                and (j >= len(at) or j >= len(bt) or at[j] != bt[j])]
        j = cols[0] if cols else None
        return dict(pass_=False, row=i, column=None if j is None else j + 1,
                    actual=a if j is None else (at[j] if j < len(at) else None),
                    expected=b if j is None else (bt[j] if j < len(bt) else None),
                    reason='spacing' if j is None else 'value', rows_actual=len(aa), rows_expected=len(bb))
    if len(aa) != len(bb):
        return dict(pass_=False, row=min(len(aa), len(bb)) + 1, column=None,
                    reason='row count', rows_actual=len(aa), rows_expected=len(bb))
    return dict(pass_=True, rows_actual=len(aa), rows_expected=len(bb))


def differing_columns(a, b):
    aa, bb = a.split(), b.split()
    return [i + 1 for i in range(max(len(aa), len(bb)))
            if i >= len(aa) or i >= len(bb) or aa[i] != bb[i]]


def md5(path, length=None):
    h = hashlib.md5()
    with Path(path).open('rb') as f:
        left = length
        while left is None or left > 0:
            b = f.read(1 << 20 if left is None else min(1 << 20, left))
            if not b:
                break
            h.update(b)
            if left is not None:
                left -= len(b)
    if length is not None and left:
        return None
    return h.hexdigest()


def digest_dir(path):
    p = Path(path)
    return {x.name: md5(x) for x in sorted(p.iterdir()) if x.is_file()} if p.is_dir() else {}


def numeric(rows):
    return np.array([[float(x.replace('D', 'E').replace('d', 'e')) for x in s.split()] for s in rows], float)


def check_e1(source, first):
    required = ('conservation.dat', 'cfl.dat', 'reg.dat', 'budget.dat', 'out3d/time.dat') \
        + tuple('out3d/' + n + '.dat' for n in G.NAMES)
    missing = [str(p / name) for p in (source, first) for name in required if not (p / name).is_file()]
    if missing:
        return dict(pass_=False, exit=AV.exit_of(first), missing=missing)
    out, tails = {}, {}
    for name in ('conservation.dat', 'cfl.dat', 'reg.dat', 'budget.dat'):
        h0, r0 = read_text_table(source / name)
        h1, r1 = read_text_table(first / name)
        n = N_A - 1 if name == 'budget.dat' else N_A
        want = N_A + 1 if name == 'conservation.dat' else N_A
        out[name] = dict(header=compare_lines(h1, h0), prefix=compare_lines(r1[:n], r0[:n]),
                         rows_actual=len(r1), rows_expected=want)
        out[name]['pass_'] = out[name]['header']['pass_'] and out[name]['prefix']['pass_'] and len(r1) == want
        if name in ('conservation.dat', 'budget.dat') and len(r1) > n and len(r0) > n:
            tails[name] = dict(row=n + 1, columns=differing_columns(r1[n], r0[n]))
    for name in G.NAMES:
        p0, p1 = source / 'out3d' / (name + '.dat'), first / 'out3d' / (name + '.dat')
        size = p0.stat().st_size
        a, b = md5(p1, size), md5(p0)
        out['out3d/' + name] = dict(pass_=a == b, bytes=size, md5_actual=a, md5_expected=b)
    t0 = (source / 'out3d/time.dat').read_text().splitlines()
    t1 = (first / 'out3d/time.dat').read_text().splitlines()
    out['out3d/time.dat'] = compare_lines(t1[:2], t0[:2])
    exit_ = AV.exit_of(first)
    return dict(pass_=exit_ == 'exit 0' and all(v['pass_'] for v in out.values()),
                exit=exit_, checks=out, terminal_differing_columns=tails)


def valid_restart(exit_a, exit_b, tr, tb, tref, dt, hashes_a, hashes_b):
    check = dict(first_exit0=exit_a == 'exit 0', restart_t=tr, first_t=tb, expected_t=tref,
                 restart_time_matches=bool(np.isfinite(tr) and abs(tr - tref) <= 1e-9*dt),
                 first_time_matches=bool(np.isfinite(tb) and abs(tb - tref) <= 1e-9*dt),
                 hashes_checked=exit_b != 'exit 0')
    check['hashes_equal'] = bool(hashes_a and hashes_a == hashes_b) if check['hashes_checked'] else None
    check['pass_'] = all(check[k] for k in ('first_exit0', 'restart_time_matches', 'first_time_matches')) \
        and (not check['hashes_checked'] or check['hashes_equal'])
    return check


def check_e2(source, first, second, dt):
    required = ('conservation.dat', 'cfl.dat', 'reg.dat', 'budget.dat')
    missing = [str(p / name) for p in (source, second) for name in required if not (p / name).is_file()]
    if missing:
        return dict(pass_=False, valid=dict(pass_=False), missing=missing)
    out = {}
    _, cons0 = read_text_table(source / 'conservation.dat')
    _, consb = read_text_table(second / 'conservation.dat')
    try:
        tr = np.atleast_2d(np.loadtxt(first / 'restart/time.dat', skiprows=1))[0, 0]
    except (OSError, ValueError, IndexError):
        tr = np.nan
    tb = float(consb[0].split()[0]) if consb else np.nan
    valid = valid_restart(AV.exit_of(first), AV.exit_of(second), tr, tb, float(cons0[N_A].split()[0]), dt,
                          digest_dir(first / 'restart'), digest_dir(second / 'restart'))
    for name in ('conservation.dat', 'cfl.dat', 'reg.dat', 'budget.dat'):
        _, r0 = read_text_table(source / name)
        _, rb = read_text_table(second / name)
        n = N_LAST - N_A if name == 'budget.dat' else N_LAST - N_A + 1
        out[name] = compare_lines(rb, r0[N_A:N_A + n], omit=(4,) if name == 'conservation.dat' else ())
    fp0, fpb = D.failure_points(source), D.failure_points(second)
    raw0, _, _ = D.fail_rows(source, 'recovery_fail_p*.dat')
    rawb, _, _ = D.fail_rows(second, 'recovery_fail_p*.dat')
    raw0 = [' '.join(r) for r in raw0 if int(r[0]) == fp0['step']]
    rawb = [' '.join(r) for r in rawb if int(r[0]) == fpb['step']]
    failcheck = compare_lines(rawb, raw0, omit=(1,), unordered=True)
    stop = dict(exit=AV.exit_of(second), cause=fpb['cause'], step=fpb['step'], stage=fpb['stage'],
                n_points=fpb['n_points'], n_listed=fpb['n_listed'], cells=fpb['cells'] - 1, rows=failcheck)
    stop['pass_'] = (stop['exit'] == 'exit 1' and fpb['cause'] == 'recovery' and fpb['step'] == 25
                     and fpb['stage'] == 3 and fpb['n_points'] == 6 and fpb['n_listed'] == 6 and failcheck['pass_'])
    return dict(pass_=valid['pass_'] and stop['pass_'] and all(v['pass_'] for v in out.values()),
                valid=valid, stop=stop, tables=out)


def classify_e3(exit_, cause, x, xs=N_LAST/N_TA):
    if cause == 'recovery' and exit_ == 'exit 1' and abs(x - xs) <= 0.01:
        return dict(class_='same_stop_time', sentence='f = 1 と 2 の間では、止まる時刻は dt によらない', x2=x, xs=xs)
    if exit_ == 'exit 0' and abs(x - 0.5) <= 1e-9:
        return dict(class_='dt_dependent', sentence='止まる時刻は dt による。2 T_A まで走るかは分からない', x2=x, xs=xs)
    return dict(class_='unclassified', sentence='未分類', x2=x, xs=xs, cause=cause, exit=exit_)


def relative_pairs(a, b, dt):
    i, j = V.match_rows(a[:, 0], b[:, 0], 1e-9*dt)
    out = dict(n_matched=len(i))
    for name in ('rho_min', 'W_max'):
        col = CS.COLS[name]
        rel = np.abs(b[j, col] - a[i, col])/np.maximum(np.abs(a[i, col]), 1e-300)
        out[name + '_max_rel'] = float(rel.max()) if len(rel) else None
    return out


def hole_width(profile, center, threshold):
    """Number of contiguous periodic cells <= threshold containing center, counted once."""
    f = np.asarray(profile) <= threshold
    n = len(f)
    if not f[center]:
        return 0
    if f.all():
        return n
    width = 1
    for direction in (-1, 1):
        for k in range(1, n):
            if not f[(center + direction*k) % n]:
                break
            width += 1
    return min(width, n)


def hole_widths(rho, cell):
    x, y, z = cell
    threshold = 10*D.at(rho, cell)
    return [hole_width(rho[:, z, y], x, threshold), hole_width(rho[x, z, :], y, threshold),
            hole_width(rho[x, :, y], z, threshold)]


def join_records(a_t, b_t, dt, nmin=N_A, nmax=N_LAST):
    """(n, which_run, record_index); same-time boundary is kept from ii_a.
    Require unique steps and a match to n*dt within 1e-9 dt.
    """
    rows = {}
    for which, ts in enumerate((a_t, b_t)):
        for i, t in enumerate(ts):
            n = int(round(t/dt))
            if not nmin <= n <= nmax:
                continue
            if abs(t - n*dt) > 1e-9*dt:
                raise ValueError('out3d time is not at an integer time index')
            if n not in rows:
                rows[n] = (n, which, i)
            elif abs(t - (a_t if rows[n][1] == 0 else b_t)[rows[n][2]]) > 1e-9*dt:
                raise ValueError('inconsistent duplicate record time')
    return [rows[n] for n in sorted(rows)]


class RegDiagMap(D.DiagMap, R.RegMap):
    """DiagMap -> RegMap -> CheckedMap -> Map; keep RegMap's state evolution.
    Extended RV appends reg_par and dlnD_reg. DiagMap's flux_par and dlnD
    include regularization; remove it before appending its separate projection.
    """
    def rhs(self, p):
        r = super().rhs(p)
        e, g = self.log[-1], self.g
        add = r.get('reg', np.zeros_like(p['u']))
        real = [g.ifft((self.mask if self.filt_on[i] else 1.0)*add[i]) for i in range(4)]
        vals = np.concatenate([e['vals'], np.zeros((len(e['cells']), 2))], axis=1)
        for j, c in enumerate(e['cells']):
            v = np.array([D.at(q, c) for q in p['v']])
            vabs = float(np.linalg.norm(v))
            n = v/vabs if vabs > 0 else np.full(3, np.nan)
            rp = sum(D.at(real[i + 1], c)*n[i] for i in range(3))
            rd = D.at(real[0], c)
            vals[j, RV.index('flux_par')] -= rp
            vals[j, RV.index('dlnD')] -= rd
            vals[j, -2:] = rp, rd
        e['vals'] = vals
        return r


def normalized(vals, dt):
    """(dt/Spar times flux, heat, diss, reg; dt times lnD flux, diss, reg)."""
    v = np.asarray(vals)
    idx = [RV.index(n + '_par') for n in PARTS]
    with np.errstate(divide='ignore', invalid='ignore'):
        p = dt*v[..., idx]/v[..., RV.index('Spar'), None]
    l = dt*v[..., [RV.index('dlnD'), RV.index('dlnD_diss'), RV.index('dlnD_reg')]]
    return p, l


def classify_h4(parts, reproduced):
    a = np.asarray(parts, float)
    if a.shape != (4,) or not np.all(np.isfinite(a)):
        return dict(sentence='分解の値を解釈できない', dominant=None, reproduced=reproduced)
    j = int(np.argmax(np.abs(a)))
    if j == 1 and abs(a[j]) > 1:
        sentence = 'v1 と同じく、熱浴の項が W の跳びを伴った。H4 と矛盾しない'
    elif j != 1:
        sentence = 'H4 と矛盾する。最大の項は ' + PARTS[j]
    else:
        sentence = '熱浴の項が最大だが、その絶対値は 1 以下である'
    if not reproduced:
        sentence += '。写しは停止を再現しなかった'
    return dict(sentence=sentence, dominant=PARTS[j], parts=a, reproduced=reproduced)


def series_checks(series):
    out = {}
    for k, a in series.items():
        a = np.asarray(a)
        finite = a[np.isfinite(a)]
        out[k] = dict(shape=list(a.shape), finite=int(finite.size),
                      min=float(finite.min()) if finite.size else None,
                      max=float(finite.max()) if finite.size else None)
    return out


def spatial(u, rd, rm, fail_cells, reg, cons, t, dt):
    f = rd.fields(u)
    if not f['judged']:
        return dict(t=t, judged=False, interpret=False, nfail=f['nfail'])
    rho, W = f['rho'], f['W']
    nu = rm.viscosity(f)
    J = V.sensor_J(rm.axes, rho)
    rc, wc = D.cell_of(int(np.argmin(rho)), rho.shape), D.cell_of(int(np.argmax(W)), W.shape)
    rnu = float(nu.max()/(rm.C2*rm.Delta))
    frac = float(np.count_nonzero(nu > 0)/nu.size)
    ii, jj = V.match_rows(np.array([t]), reg[:, 0], 1e-9*dt)
    check = dict(match=bool(len(ii)), nu_ratio=rnu, frac=frac)
    if len(ii):
        row = reg[jj[0]]
        check.update(d_nu=abs(rnu - row[3]), d_frac=abs(frac - row[4]))
        check['pass_'] = check['d_nu'] <= V.TOL_NU and check['d_frac'] <= V.TOL_FRAC_CELLS/nu.size
    else:
        check['pass_'] = False
    points = []
    for c in fail_cells:
        crho = D.at(rho, c)
        points.append(dict(cell=c, rho=crho, W=D.at(W, c), J=D.at(J, c),
                           nu_over_C2Delta=D.at(nu, c)/(rm.C2*rm.Delta),
                           frac_rho_below=float(np.count_nonzero(rho < crho)/rho.size)))
    sh = (rm.g.nlx, rm.g.nly, rm.g.nlz)
    out = dict(t=t, judged=True, interpret=check['pass_'], check=check, rho_min=float(rho.min()),
               W_max=float(W.max()), rho_cell=rc, W_cell=wc, J_max=float(J.max()),
               saturated_frac=float(V.saturated(nu/(rm.C2*rm.Delta)).mean()), points=points,
               widths=hole_widths(rho, rc),
               dist_rho=float(D.chebyshev(fail_cells, [rc], sh).min()) if len(fail_cells) else None,
               dist_W=float(D.chebyshev(fail_cells, [wc], sh).min()) if len(fail_cells) else None)
    ii, jj = V.match_rows(np.array([t]), cons[:, 0], 1e-9*dt)
    out['cons_time_match'] = bool(len(ii))
    out['interpret'] = out['interpret'] and out['cons_time_match']
    if len(ii):
        row = cons[jj[0]]
        out['cons_relative'] = {name: abs(out[name] - row[CS.COLS[name]])/max(abs(row[CS.COLS[name]]), 1e-300)
                                for name in ('rho_min', 'W_max')}
    return out


def classify_h2(last):
    if not last or not last.get('interpret'):
        return dict(sentence='読み取りの確かめが合わず、空間の指標を解釈しない', interpret=False)
    d, w = last['dist_rho'], last['widths']
    matches = d is not None and d <= 2 and max(w) <= 3
    return dict(sentence='止まった点は格子の幅の低密度の穴にあり、H2 と矛盾しない' if matches
                else '距離と穴の幅を記録する', interpret=True, dist_rho=d, widths=w, matches=matches)


def log_arrays(log, nf, dt):
    vals = np.array([e['vals'] if e['ok'] and e['vals'].shape[1] == len(RV)
                     else np.full((nf, len(RV)), np.nan) for e in log])
    if not len(log):
        vals = np.empty((0, nf, len(RV)))
    parts, lnd = normalized(vals, dt)
    return dict(step=np.array([e['step'] for e in log], int), stage=np.array([e['stage'] for e in log], int),
                ok=np.array([e['ok'] and e['vals'].shape[1] == len(RV) for e in log], bool),
                vals=vals, parts=parts, lnd=lnd,
                cells=np.array([e['cells'] if e['ok'] else [[-1]*3]*nf for e in log], int).reshape(-1, nf, 3))


def r1_matches(stop, fail, target):
    return bool(stop is not None and fail is not None and fail['kind'] == 'recovery'
                and stop['step'] == target['step'] and stop['stage'] == target['stage']
                and target['cause'] == 'recovery'
                and {tuple(c) for c in fail['cells']} == {tuple(c) for c in target['cells'] - 1}
                and len(fail['cells']) == target['n_points'] == target['n_listed'])


def analyze(runs, source, out):
    runs, source, out = Path(runs), Path(source), Path(out)
    cj = json.loads((source / 'case.json').read_text())
    dt, TA = cj['dt'], cj['T_A']
    g = G.Grid(*cj['grid'])
    first, second, half = (runs / n for n in ('ii_a', 'ii_b', 'i_f2'))
    summary = dict(schema='stage1e-v1', source=source.name, dt=dt, T_A=TA, PARTS=PARTS, LND=LND, RV=RV)
    summary['E1'] = check_e1(source, first)
    summary['E2'] = check_e2(source, first, second, dt)
    missing = [str(p / 'conservation.dat') for p in (source, second, half)
               if not (p / 'conservation.dat').is_file()]
    if missing:
        summary.update(status='missing_tables', missing=missing, R1=dict(pass_=False))
        return save(out, summary, {}, 1)
    c0 = numeric(read_text_table(source / 'conservation.dat')[1])
    cb = numeric(read_text_table(second / 'conservation.dat')[1])
    c2 = numeric(read_text_table(half / 'conservation.dat')[1])
    if not all(c.ndim == 2 and len(c) > 0 for c in (c0, cb, c2)):
        summary.update(status='empty_tables', R1=dict(pass_=False))
        return save(out, summary, {}, 1)
    fp0, fpb, fp2 = D.failure_points(source), D.failure_points(second), D.failure_points(half)
    e3 = classify_e3(AV.exit_of(half), fp2['cause'], float(c2[-1, 0]/TA))
    e3['pair'] = relative_pairs(c0, c2, dt)
    e3['stop'] = fp2
    if len(fp2['cells']) and len(fp0['cells']):
        e3['failure_distance_min'] = D.chebyshev(fp2['cells'] - 1, fp0['cells'] - 1, tuple(cj['grid'])).min()
    summary['E3'] = e3
    series = {}
    for prefix, c in (('f1', c0), ('f2', c2)):
        series[prefix + '_x'] = c[:, 0]/TA
        for name in ('rho_min', 'W_max'):
            series[prefix + '_' + name] = c[:, CS.COLS[name]]
    # E2's validity gates all uses of the ii_b spatial fields, even if the
    # reproduction fails and they would otherwise be reported as its own run.
    if not summary['E2']['valid']['pass_']:
        summary.update(status='invalid_restart', H2=dict(sentence='ii_b は無効で、空間の指標を解釈しない'),
                       H4=dict(sentence='ii_b は無効で、分解を解釈しない'), R1=dict(pass_=False))
        return save(out, summary, series, 1)
    t_a, ts_a, get_a = D.read_out3d(first, g)
    t_b, ts_b, get_b = D.read_out3d(second, g)
    joined = join_records(t_a, t_b, dt)
    # If E2's exact reproduction failed, use ii_b's own failure points and
    # compare the replay to its absolute step, not to the original failure.
    same_original = summary['E1']['pass_'] and summary['E2']['pass_']
    target = dict(fp0 if same_original else fpb)
    if not same_original and target['step'] >= 0:
        target['step'] += N_A
    fail_cells = target['cells'] - 1
    summary['field_reference'] = 'original stop' if same_original else 'ii_b own run'
    summary['record_steps_missing'] = sorted(set(range(N_A, N_LAST + 1)) - {x[0] for x in joined})
    if not joined or len(fail_cells) == 0:
        summary.update(status='no_diagnostic_records_or_failure_points', R1=dict(pass_=False),
                       H2=dict(sentence='記録または失敗点がなく、解釈しない'), H4=dict(sentence='解釈しない'))
        return save(out, summary, series, 1)
    rkwargs = R.parse_cand('RJD')
    def make_map():
        return RegDiagMap(g, cj['theta'], S3.hyper(cj['c_h']), foci=fail_cells, **rkwargs)
    def get_record(row):
        n, which, i = row
        return (get_a if which == 0 else get_b)(i)
    # Time one full stage (including the diagnostic projection) before R0/R1.
    m = make_map()
    n, which, i = joined[0]
    start = time.monotonic()
    m.step_no = n + 1
    try:
        p = m.prim(get_record(joined[0]))
        m.rhs(p)
    except (CS.Stop, S3.MapError) as err:
        summary.update(status='profile_stage_failed', profile=dict(reason=str(err)[:300]), R1=dict(pass_=False))
        return save(out, summary, series, 1)
    elapsed = time.monotonic() - start
    # At most S+AFTER-N_START steps and one final recovery. Keep the full
    # approved replay window in the estimate, even if the original stop is expected.
    replay_stages = 3*max(0, target['step'] + D.AFTER - N_START) + 1
    estimate = elapsed*(len(joined) + replay_stages)
    summary['profile'] = dict(stage_seconds=elapsed, stages_R0=len(joined), stages_R1_bound=replay_stages,
                              estimated_seconds=estimate, limit_seconds=MAX_SECONDS,
                              maxrss_kb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    del p, m
    gc.collect()
    if estimate > MAX_SECONDS:
        summary.update(status='analysis_budget_exceeded', R1=dict(pass_=False))
        return save(out, summary, series, 2)
    rd, rm = D.RecordDiag(g, cj['theta'], cj['k_c']), R.RegMap(g, cj['theta'], **rkwargs)
    reg = numeric(read_text_table(second / 'reg.dat')[1])
    records, r0 = [], []
    for row in joined:
        n, which, i = row
        t = (t_a if which == 0 else t_b)[i]
        u = get_record(row)
        # t_730 is ii_a's final state; the matching reg/cons row is in ii_b.
        rec = spatial(u, rd, rm, fail_cells, reg, cb, t, dt)
        rec.update(n=n, x=t/TA)
        records.append(rec)
        m = make_map()
        m.step_no = n + 1
        p = None
        try:
            p = m.prim(u)
            m.rhs(p)
        except (CS.Stop, S3.MapError):
            pass
        r0.append(m.log[-1])
        del p, m, u
    summary['records'] = records
    nf = len(fail_cells) + 1
    la = log_arrays(r0, nf, dt)
    series.update(r0_n=np.array([r[0] for r in joined], int), r0_x=np.array([x['x'] for x in records]),
                  r0_parts=la['parts'], r0_lnd=la['lnd'])
    summary['R0'] = dict(raw_vals=la['vals'], cells=la['cells'])
    for key in ('n', 't', 'x'):
        series['record_' + key] = np.array([r[key] for r in records])
    for key in ('rho_min', 'W_max', 'dist_rho', 'dist_W', 'widths', 'interpret'):
        fill = [np.nan]*3 if key == 'widths' else (False if key == 'interpret' else np.nan)
        series[key] = np.array([r.get(key, fill) for r in records])
    for key, name in (('rho_fail', 'rho'), ('W_fail', 'W'), ('J_fail', 'J'), ('nu_fail', 'nu_over_C2Delta'),
                      ('frac_rho_below', 'frac_rho_below')):
        series[key] = np.array([[p[name] for p in r.get('points', [])] if r.get('points')
                                else [np.nan]*len(fail_cells) for r in records])
    summary['H2'] = classify_h2(next((r for r in records if r['n'] == N_LAST), None))
    by_n = {row[0]: row for row in joined}
    start_rec = next((r for r in records if r['n'] == N_START), None)
    start_ok = bool(start_rec and start_rec['interpret'])
    summary['R1'] = dict(pass_=False, reference=summary['field_reference'], start_read_check=start_ok)
    rp = log_arrays([], nf, dt)
    if start_ok and target['step'] > N_START:
        row = by_n[N_START]
        _, which, i = row
        tr, tsc = (t_a, ts_a) if which == 0 else (t_b, ts_b)
        m, rows, recs, stop = D.replay(cj, g, get_record(row), tr[i], tsc[i], N_START, target['step'], fail_cells,
                                     lambda n: get_record(by_n[n]) if n in by_n else None,
                                     map_cls=RegDiagMap, map_kw=rkwargs)
        reproduced = r1_matches(stop, m.fail, target)
        rp = log_arrays(m.log, nf, dt)
        summary['R1'].update(pass_=reproduced, stop=stop, failure=m.fail,
                             record_n=[r[0] for r in recs], record_relative_L2=[r[1] for r in recs],
                             raw_vals=rp['vals'], cells=rp['cells'], rows=rows,
                             reference_step=target['step'], reference_stage=target['stage'])
    series.update(rp_step=rp['step'], rp_stage=rp['stage'], rp_ok=rp['ok'], rp_parts=rp['parts'], rp_lnd=rp['lnd'])
    if summary['R1']['pass_']:
        good = np.flatnonzero(rp['ok'])
        h4 = classify_h4(rp['parts'][good[-1], -1], True)
        h4.update(step=int(rp['step'][good[-1]]), stage=int(rp['stage'][good[-1]]))
    else:
        sel = np.flatnonzero(series['r0_n'] == N_LAST)
        usable = len(sel) and bool(series['interpret'][sel[0]])
        h4 = classify_h4(series['r0_parts'][sel[0], -1] if usable else np.full(4, np.nan), False)
    h4['r0_last_two'] = [dict(n=int(n), parts=p[-1]) for n, p in zip(series['r0_n'], series['r0_parts'])
                         if n in (753, 754)]
    h4['post_hoc_peak'] = [dict(n=int(n), parts=p[-1]) for n, p in zip(series['r0_n'], series['r0_parts'])
                           if 734 <= n <= 740]
    summary['H4'] = h4
    # i_f2's record near the original t_416: values only, no extra verdict.
    e3['quarter_records'] = {}
    for label, run in (('f1', source), ('f2', half)):
        t2, _, get2 = D.read_out3d(run, g)
        near = np.flatnonzero(np.abs(t2 - 416*dt) <= 1e-9*dt)
        if len(near):
            f = rd.fields(get2(int(near[0])))
            rec = dict(t=float(t2[near[0]]), judged=f['judged'])
            if f['judged']:
                rec.update(rho_min=float(f['rho'].min()), W_max=float(f['W'].max()))
            e3['quarter_records'][label] = rec
    summary['status'] = 'complete'
    code = 0 if summary['E1']['pass_'] and summary['E2']['pass_'] and not summary['record_steps_missing'] \
        and all(r['interpret'] for r in records) else 1
    return save(out, summary, series, code)


def save(out, summary, series, code):
    out.mkdir(parents=True, exist_ok=True)
    summary['series_checks'] = series_checks(series)
    summary['analysis_exit'] = code
    (out / 'summary_1e.json').write_text(json.dumps(V.jf(summary), indent=1, ensure_ascii=False) + '\n')
    np.savez_compressed(out / 'series_1e.npz', **series)
    # Keep terminal output compact; the full measured values are in the summary.
    for key in ('E1', 'E2', 'E3', 'R1', 'H2', 'H4', 'profile'):
        if key in summary:
            r = summary[key]
            print(key, json.dumps(V.jf({k: r[k] for k in ('pass_', 'class_', 'sentence', 'estimated_seconds') if k in r}),
                                  ensure_ascii=False), flush=True)
    print('status', summary.get('status'), 'analysis_exit', code, flush=True)
    return code


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--runs', type=Path, default=RUNS / 'a6_v2_1e')
    ap.add_argument('--source', type=Path, default=RUNS / 'a6_v2/cold_A1_N128_f1')
    ap.add_argument('--out', type=Path)
    a = ap.parse_args(argv)
    return analyze(a.runs, a.source, a.out or a.runs)


if __name__ == '__main__':
    sys.exit(main())
