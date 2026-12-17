#!/usr/bin/env python3
"""Judge the tests T1-T5 of v2 of SRMHD_COMP_ISOTH (README, v2: 試験の基準, written before the runs) on the runs
that gen_v2.py set up.

    python3 analyze_v2.py [--v2 DIR] [--reg DIR]
        defaults: --v2 tests/SRMHD_COMP_ISOTH/runs/v2 (the layout of gen_v2.py),
                  --reg tests/SRMHD_COMP_ISOTH/runs/reg_20261204/0b1/RJD (the copy's runs of T5).
        Writes V2/summary_v2.json, prints one line per case, exits with 1 unless every test passes.
    python3 analyze_v2.py --stage 1b [--v2 DIR]
        default --v2 tests/SRMHD_COMP_ISOTH/runs/v2_1b (gen_v2.py --stage 1b); writes V2/summary_v2_1b.json, exits
        with 1 unless T1 and T4 pass.  The stage 1b rules are at the end of this docstring.

A run counts only if it has its output; a run that is missing or did not end (exit_status other than 'exit 0',
T5: other than 'exit 0' or a stop of the code) fails its test: a test that was not run is not passed.
Runs of T1-T4 must not be continued (no chunk_*).

Files of a run (T1, T4): the *.dat of the run directory and every file under out1d/, out2d/, out3d/ and restart/,
not calliope.out.std, calliope_run.in, exit_status or the inputs.  Relative comparison (REL) of two files:
  text    (ASCII) lines that are not all numbers must be equal; the numeric lines must have the same numbers of
          rows and entries, and per column max|a - b| <= REL max|a| (a: the reference run)
  binary  the whole file as one column of complex128 (size divisible by 16) or float64, same rule
T1  per case: the control v1a, v1b has the same files, byte for byte (bitwise mode): v2 must equal v1a byte for
    byte.  Else (relative mode, noted 'ビットの一致は確かめられなかった'): v2 has the files of v1a and agrees
    with it to REL.
T2  per run, against t2/reference_<grid>.npz (srmhd_reg.RegMap('RJD') from the same initial state):
    the final state (restart/) per field over the scales of case.json <= TOL_U and |tt - t| <= TOL_U;
    conservation.dat columns CONS_COLS and every column of reg.dat to REL of the column's maximum of the code
    (reg.dat of the copy: t = conservation row of the step, dt, dt_reg of the json, nu_max/(C2 Delta), frac,
    RlnD_max of stage 1); budget.dat columns 8-9 and 21 over E_s, 16-18 over P_s, 22 over D_s <= TOL_B, with
    T = nstep dt, E_s = |E(0)|/T, P_s = s_S vol/T, D_s = M(0)/T (E, M: conservation.dat columns 8, 3 of the code).
T3  the 4 reg_selftest.dat are equal byte for byte and list every point once; max|nu_F - nu_np| <= TOL_NU C2
    Delta, nu_np = RegMap('RJD').viscosity of exp(ln rho of the file).  Recorded: max|ln rho_F - t3_field|.
T4  per case: reg.dat of 'on' has nstep rows and nu_max = frac = 0 in every row.  The files of 'off' and those
    of 'on' without reg.dat: if every control of T1 is bitwise, equal byte for byte except budget.dat, whose
    numeric rows have the first 20 entries equal as strings, 'on' 22 entries with entries 21, 22 zero and 'off'
    20 entries; else the same with REL in place of byte equality.
T5  per group, against <reg>/<group>_N32_m1 (analyze_reg.check_01 matching): the rows of the code (chunks
    concatenated, repeated t dropped) and of the copy are comparable (times to TOL_T dt); over the rows of the
    code with W_max <= W_CUT every row exists in the copy and max|e_np - e_F| <= TOL_E; the class (complete or
    stopped) of the code equals that of the copy.  Recorded: the stops (step, stage, cause), reg.dat nu_max and
    frac, budget.dat columns 21-22, the wall time (calliope.out.std 'wall <s> s', summed over the chunks).

Stage 1b (README, 段階 1b; v1e, v2e with P3DFFT built with FFTW_ESTIMATE): byte equality only, no relative
criterion.  Verdict per case PASS, FAIL or 判定不能; per test and overall FAIL if any FAIL, else 判定不能 if any
判定不能, else PASS.  A run that did not end with exit 0 or was continued fails its case, as in stage 1.
T1  per case of gen_v2.T1: if the control v1a, v1b has the same files byte for byte, PASS if v2 has the files of
    v1a byte for byte, else FAIL.  A control that differs gives 判定不能.
T4  per case of gen_v2.T4_1B: if the control off, off2 has the same files byte for byte, PASS if 'on' meets all of:
    reg.dat has nstep rows of 6 entries with entries 4-6 (nu_max/(C2 Delta), frac, max|R_lnD|) zero in every row;
    budget.dat (if written) has the rows of 'off' with entries 1-20 equal as strings and entries 21-22 zero; every
    other file equals that of 'off' byte for byte.  Else FAIL.  A control that differs gives 判定不能.
Recorded where two runs differ: the first file in sorted order that is missing, extra or different, with its
first differing line (1-based, header lines included) and entry for text, byte offset and 8-byte word for binary,
first data row and entry for budget.dat; for reg.dat the first row and entry that is not zero.
"""
import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'ref'))
import analyze_a4a5 as AA     # noqa: E402
import analyze_reg as AR      # noqa: E402
import gen_ic as G            # noqa: E402
import gen_v2 as GV           # noqa: E402
import srmhd_reg as RG        # noqa: E402

RUNS = HERE.parent / 'runs'
REL = 1e-12                    # relative difference per column (T1, T4 relative mode; T2 conservation, reg.dat)
TOL_U = 1e-12                  # T2 final state over the scales, and tt
TOL_B = 1e-10                  # T2 budget.dat over E_s, P_s, D_s
TOL_NU = 1e-14                 # T3 in units of C2 Delta
CONS_COLS = [2, 7, 8, 9, 10, 13, 14, 15, 16, 17, 18, 19, 20, 21]   # as test_srmhd_rhs3d.test_fortran
OUT_DIRS = ('out1d', 'out2d', 'out3d', 'restart')
NBGT = 20                      # columns of budget.dat of v1
RE_WALL = re.compile(r'^wall\s+(\d+)\s+s\s*$', re.M)
NOBIT = 'ビットの一致は確かめられなかった'
stop_of_code = AR.stop_of_code   # module attribute (tests replace it)


# ---------------------------------------------------------------- files

def exit_of(run):
    p = Path(run) / 'exit_status'
    return p.read_text().strip() if p.exists() else ''


def chunked(run):
    return any(Path(run).glob('chunk_*'))


def out_files(run, skip=()):
    """Relative paths of the output files of a run: *.dat at the top and every file under OUT_DIRS."""
    run = Path(run)
    fs = [p.name for p in run.glob('*.dat') if p.is_file()]
    for d in OUT_DIRS:
        if (run / d).is_dir():
            fs += [str(p.relative_to(run)) for p in sorted((run / d).rglob('*')) if p.is_file()]
    return sorted(f for f in fs if f not in skip)


def is_text(b):
    try:
        s = b.decode('ascii')
    except UnicodeDecodeError:
        return False
    return all(c.isprintable() or c in '\n\r\t' for c in s)


def parse_text(b):
    """(numeric rows, other lines) of a text file; a line is numeric if every entry is a number."""
    num, other = [], []
    for ln in b.decode('ascii').splitlines():
        t = ln.split()
        try:
            num.append([float(x.replace('D', 'E').replace('d', 'e')) for x in t])
        except ValueError:
            other.append(ln.strip())
    return num, other


def rel_cols(a, b, cols=None):
    """max over the columns of max|a_j - b_j|/max|a_j| (a: reference); inf if a column of a is 0 and b differs."""
    worst = 0.0
    for j in (range(a.shape[1]) if cols is None else cols):
        d = float(np.max(np.abs(a[:, j] - b[:, j])))
        s = float(np.max(np.abs(a[:, j])))
        r = d/s if s > 0 else (0.0 if d == 0 else float('inf'))
        worst = max(worst, r) if r == r else float('inf')
    return worst


def rel_bytes(ba, bb):
    """Relative difference of two files (rule of the docstring); inf if their structure differs."""
    if ba == bb:
        return 0.0
    ta, tb = is_text(ba), is_text(bb)
    if ta != tb:
        return float('inf')
    if ta:
        na, oa = parse_text(ba)
        nb, ob = parse_text(bb)
        if oa != ob or len(na) != len(nb) or any(len(x) != len(y) for x, y in zip(na, nb)):
            return float('inf')
        worst = 0.0
        width = max((len(x) for x in na), default=0)
        for j in range(width):
            ca = np.array([x[j] for x in na if len(x) > j])
            cb = np.array([y[j] for y in nb if len(y) > j])
            worst = max(worst, rel_cols(ca.reshape(-1, 1), cb.reshape(-1, 1)))
        return worst
    if len(ba) != len(bb):
        return float('inf')
    dt = '<c16' if len(ba) % 16 == 0 else '<f8' if len(ba) % 8 == 0 else None
    if dt is None:
        return float('inf')
    a, b = np.frombuffer(ba, dt), np.frombuffer(bb, dt)
    return rel_cols(a.reshape(-1, 1), b.reshape(-1, 1))


def compare_runs(ra, rb, skip_a=(), skip_b=(), rel=False, special=None):
    """Comparison of the output files of the runs ra (reference) and rb. Returns dict: same_set, missing, extra,
    differ (files not equal byte for byte), max_rel and worst (with rel), ok (byte equality, or REL with rel).
    special: {name: function(path_a, path_b, rel) -> (ok, info)} for files compared otherwise."""
    fa, fb = out_files(ra, skip_a), out_files(rb, skip_b)
    special = special or {}
    res = dict(n_files=len(fa), missing=sorted(set(fa) - set(fb)), extra=sorted(set(fb) - set(fa)), differ=[],
               special={})
    res['same_set'] = not res['missing'] and not res['extra']
    worst, wname = 0.0, None
    ok = res['same_set']
    for f in fa:
        if f not in fb:
            continue
        if f in special:
            sok, info = special[f](Path(ra) / f, Path(rb) / f, rel)
            res['special'][f] = info
            ok = ok and sok
            continue
        ba, bb = (Path(ra) / f).read_bytes(), (Path(rb) / f).read_bytes()
        if ba == bb:
            continue
        res['differ'].append(f)
        if rel:
            r = rel_bytes(ba, bb)
            if r > worst or wname is None:
                worst, wname = r, f
    if rel:
        res.update(max_rel=worst, worst=wname)
        ok = ok and worst <= REL
    else:
        ok = ok and not res['differ']
    res['ok'] = bool(ok)
    res['differ'] = res['differ'][:20]
    return res


def wall_of(run):
    """Wall time of a run (calliope.out.std 'wall <s> s', summed over the chunks), or None."""
    tot, found = 0, False
    for d in AA.chunk_dirs(Path(run)):
        p = d / 'calliope.out.std'
        if p.exists():
            for m in RE_WALL.finditer(p.read_text(errors='replace')):
                tot += int(m.group(1))
                found = True
    return tot if found else None


# ---------------------------------------------------------------- T1

def judge_t1(v2):
    cases = {}
    for name in GV.T1:
        base = Path(v2) / 't1' / name
        runs = {v: base / v for v in ('v1a', 'v1b', 'v2')}
        x = dict(case=name, exit={v: exit_of(r) for v, r in runs.items()}, notes=[], pass_=False)
        cases[name] = x
        if any(s != 'exit 0' for s in x['exit'].values()):
            x['notes'].append('a run did not end with exit 0 (or was not run)')
            continue
        if any(chunked(r) for r in runs.values()):
            x['notes'].append('a run was continued (chunk_*)')
            continue
        ctrl = compare_runs(runs['v1a'], runs['v1b'])
        x['control'] = ctrl
        x['control_byte'] = ctrl['ok']
        x['wall'] = {v: wall_of(r) for v, r in runs.items()}
        if ctrl['ok']:
            x['mode'] = 'byte'
            x['v2'] = compare_runs(runs['v1a'], runs['v2'])
        else:
            x['mode'] = 'relative'
            x['notes'].append(NOBIT)
            x['control_rel'] = compare_runs(runs['v1a'], runs['v1b'], rel=True)
            x['v2'] = compare_runs(runs['v1a'], runs['v2'], rel=True)
        x['v2_byte'] = not x['v2']['differ'] and x['v2']['same_set']
        x['pass_'] = bool(x['v2']['ok'])
    lst = list(cases.values())
    return dict(cases=cases, control_byte_all=all(c.get('control_byte', False) for c in lst),
                pass_=all(c['pass_'] for c in lst))


# ---------------------------------------------------------------- T2

def load_ref(t2, grid):
    npz, js = Path(t2) / ('reference_%s.npz' % grid), Path(t2) / ('reference_%s.json' % grid)
    if not npz.exists() or not js.exists():
        return None
    z = np.load(npz)
    return dict(u=z['u'], cons=z['cons'], budget=z['budget'], stats=z['stats'], t=float(z['t']),
                meta=json.loads(js.read_text()))


def ref_reg_rows(ref):
    """reg.dat of the copy: t, dt, dt_reg, nu_max/(C2 Delta), frac, RlnD_max at stage 1 of each step."""
    mt, st = ref['meta'], ref['stats']
    n = mt['nstep']
    names = mt['stats_names']
    return np.column_stack([ref['cons'][:n, 0], np.full(n, mt['dt']), np.full(n, mt['dt_reg']),
                            st[:, names.index('nu_max')]/(mt['C2']*mt['Delta']), st[:, names.index('frac')],
                            st[:, names.index('RlnD_max')]])


def check_t2(run, ref):
    run = Path(run)
    x = dict(case=run.name, exit=exit_of(run), notes=[], pass_=False)
    if ref is None:
        x['notes'].append('no reference')
        return x
    if x['exit'] != 'exit 0':
        x['notes'].append('the run did not end with exit 0 (or was not run)')
        return x
    if chunked(run):
        x['notes'].append('the run was continued (chunk_*)')
        return x
    cj = json.loads((run / 'case.json').read_text())
    g = G.Grid(*cj['grid'])
    s = cj['scales']
    sc = [s[0]] + [s[1]]*3 + [s[2]]*3
    lf, sf, bf, tt = G.read_restart(str(run / 'restart'), g)
    uf = np.array([lf] + list(sf) + list(bf))
    x['err_u'] = max(float(np.max(np.abs(ref['u'][n] - uf[n])))/sc[n] for n in range(7))
    x['err_t'] = abs(ref['t'] - tt)
    con = G.read_table(run / 'conservation.dat')
    reg = G.read_table(run / 'reg.dat')
    bud = G.read_table(run / 'budget.dat')
    rc, rr, rb = ref['cons'], ref_reg_rows(ref), ref['budget']
    x['shapes'] = dict(cons=[list(con.shape), list(rc.shape)], reg=[list(reg.shape), list(rr.shape)],
                       budget=[list(bud.shape), list(rb.shape)])
    if con.shape != rc.shape or reg.shape != rr.shape or bud.shape != rb.shape:
        x['notes'].append('shapes differ (code, copy): %s' % x['shapes'])
        return x
    x['err_cons'] = rel_cols(con, rc, CONS_COLS)
    x['err_reg'] = rel_cols(reg, rr)
    T = cj['nstep']*cj['dt']
    vol = g.Lx*g.Ly*g.Lz
    E_s, P_s, D_s = abs(con[0, 7])/T, s[1]*vol/T, con[0, 2]/T
    x['err_bud'] = dict(
        eps=float(np.max(np.abs(rb[:, 7:9] - bud[:, 7:9])))/E_s,
        eps_reg=float(np.max(np.abs(rb[:, 20] - bud[:, 20])))/E_s,
        qWv=float(np.max(np.abs(rb[:, 15:18] - bud[:, 15:18])))/P_s,
        dMdt_reg=float(np.max(np.abs(rb[:, 21] - bud[:, 21])))/D_s)
    x['record'] = dict(nu_max_over_C2Delta=float(reg[:, 3].max()), frac=[float(reg[:, 4].min()), float(reg[:, 4].max())],
                       eps_reg_over_E_s=[float(bud[:, 20].min())/E_s, float(bud[:, 20].max())/E_s],
                       dMdt_reg_over_D_s=float(np.max(np.abs(bud[:, 21])))/D_s)
    x['pass_'] = bool(x['err_u'] <= TOL_U and x['err_t'] <= TOL_U and x['err_cons'] <= REL and x['err_reg'] <= REL
                      and all(v <= TOL_B for v in x['err_bud'].values()))
    return x


def judge_t2(v2):
    cases = {}
    for grid in GV.T2_GRIDS:
        ref = load_ref(Path(v2) / 't2', grid)
        for sp in GV.T2_SPLITS[grid]:
            run = Path(v2) / 't2' / ('%s_%s' % (grid, sp))
            cases[run.name] = check_t2(run, ref)
    return dict(cases=cases, pass_=all(c['pass_'] for c in cases.values()))


# ---------------------------------------------------------------- T3

def read_selftest(path, g):
    """(ln rho, nu, complete) on the real grid (axes x, z, y) from reg_selftest.dat (1-based i, j, k)."""
    a = np.atleast_2d(np.loadtxt(path, comments='#'))
    i, j, k = (a[:, c].astype(int) - 1 for c in range(3))
    lr = np.full((g.nlx, g.nlz, g.nly), np.nan)
    nu = np.full((g.nlx, g.nlz, g.nly), np.nan)
    inside = (i >= 0) & (i < g.nlx) & (j >= 0) & (j < g.nly) & (k >= 0) & (k < g.nlz)
    lin = (i*g.nlz + k)*g.nly + j
    complete = bool(inside.all() and len(a) == g.ntot and np.unique(lin).size == g.ntot)
    if inside.all():
        lr[i, k, j] = a[:, 3]
        nu[i, k, j] = a[:, 4]
    return lr, nu, complete


def judge_t3(v2):
    runs = {s: Path(v2) / 't3' / s for s in GV.T3_SPLITS}
    x = dict(exit={s: exit_of(r) for s, r in runs.items()}, notes=[], pass_=False)
    files = {s: r / 'reg_selftest.dat' for s, r in runs.items()}
    if any(st != 'exit 0' for st in x['exit'].values()) or not all(f.exists() for f in files.values()):
        x['notes'].append('a run did not end with exit 0 or has no reg_selftest.dat')
        return x
    b0 = files[GV.T3_SPLITS[0]].read_bytes()
    x['byte_equal'] = {s: f.read_bytes() == b0 for s, f in files.items()}
    g = G.Grid(*GV.T3_GRID, lx=GV.T3_LX)
    lr, nu, complete = read_selftest(files[GV.T3_SPLITS[0]], g)
    x['complete'] = complete
    if not complete:
        x['notes'].append('reg_selftest.dat does not list every point once')
        return x
    m = RG.RegMap(g, 1.0, None, **RG.parse_cand(GV.CAND))
    nu_np = m.viscosity(dict(rho=np.exp(lr)))
    c2d = m.C2*m.Delta
    x.update(err_nu=float(np.max(np.abs(nu - nu_np)))/c2d, Delta=m.Delta,
             err_field=float(np.max(np.abs(lr - GV.t3_field(g)))), nu_max_over_C2Delta=float(nu.max())/c2d,
             frac=float((nu > 0).mean()), frac_np=float((nu_np > 0).mean()))
    x['pass_'] = bool(all(x['byte_equal'].values()) and x['err_nu'] <= TOL_NU)
    return x


# ---------------------------------------------------------------- T4

def budget_rows(path):
    hdr, rows = [], []
    for ln in Path(path).read_text().splitlines():
        if ln.lstrip().startswith('#'):
            hdr.append(ln)
        elif ln.strip():
            rows.append(ln.split())
    return hdr, rows


def budget_on_off(p_off, p_on, rel):
    """budget.dat of reg_on = F (reference) and T: the first NBGT entries of each row equal (as strings, or to
    REL), 'on' has NBGT + 2 entries with the last 2 zero, 'off' NBGT entries."""
    h_off, r_off = budget_rows(p_off)
    h_on, r_on = budget_rows(p_on)
    info = dict(rows=[len(r_off), len(r_on)], header_prefix=h_on[:len(h_off)] == h_off,
                ncol_ok=all(len(r) == NBGT for r in r_off) and all(len(r) == NBGT + 2 for r in r_on))
    ok = info['rows'][0] == info['rows'][1] and info['ncol_ok']
    if ok:
        info['reg_zero'] = all(float(r[NBGT]) == 0 and float(r[NBGT + 1]) == 0 for r in r_on)
        if rel:
            a = np.array([[float(v) for v in r] for r in r_off])
            b = np.array([[float(v) for v in r[:NBGT]] for r in r_on])
            info['max_rel'] = rel_cols(a, b) if a.size else 0.0
            info['same'] = info['max_rel'] <= REL
        else:
            info['same'] = all(a == b[:NBGT] for a, b in zip(r_off, r_on))
        ok = info['reg_zero'] and info['same']
    return bool(ok), info


def judge_t4(v2, byte_mode):
    cases = {}
    for name in GV.T4:
        on, off = Path(v2) / 't4' / name / 'on', Path(v2) / 't4' / name / 'off'
        x = dict(case=name, exit=dict(on=exit_of(on), off=exit_of(off)), mode='byte' if byte_mode else 'relative',
                 notes=[] if byte_mode else [NOBIT], pass_=False)
        cases[name] = x
        if x['exit']['on'] != 'exit 0' or x['exit']['off'] != 'exit 0':
            x['notes'].append('a run did not end with exit 0 (or was not run)')
            continue
        if chunked(on) or chunked(off):
            x['notes'].append('a run was continued (chunk_*)')
            continue
        cj = json.loads((on / 'case.json').read_text())
        if not (on / 'reg.dat').exists():
            x['notes'].append('no reg.dat')
            continue
        reg = np.loadtxt(on / 'reg.dat', comments='#', ndmin=2)
        x['reg_rows'] = int(reg.shape[0])
        x['reg_zero'] = bool(reg.shape[0] == cj['nstep'] and reg.shape[1] == 6 and
                             np.all(reg[:, 3] == 0) and np.all(reg[:, 4] == 0))
        x['dt_reg'] = float(reg[0, 2]) if reg.size else None
        cmp_ = compare_runs(off, on, skip_b=('reg.dat',), rel=not byte_mode,
                            special={'budget.dat': lambda a, b, r: budget_on_off(a, b, r)})
        x['files'] = cmp_
        x['pass_'] = bool(x['reg_zero'] and cmp_['ok'])
    return dict(cases=cases, pass_=all(c['pass_'] for c in cases.values()))


# ---------------------------------------------------------------- T5

def check_t5(run, ref_out):
    """check_01 of analyze_reg for a run of v2 against the copy's run ref_out."""
    run = Path(run)
    grp = run.name.rsplit('_N', 1)[0]
    x = dict(case=run.name, group=grp, exit=exit_of(run), notes=[], pass_=False)
    r1 = AR.load(ref_out)
    if r1 is None:
        x['notes'].append('no output of the copy (%s)' % ref_out)
        return x
    if x['exit'] in ('', 'incomplete') or AA.cat_table(run, 'conservation.dat') is None:
        x['notes'].append('the run was not run or did not end (exit_status %r)' % x['exit'])
        return x
    cj = json.loads((run / 'case.json').read_text())
    cons = AA.dedup_t(AA.cat_table(run, 'conservation.dat'))[0]
    rows, dt = r1['rows'], cj['dt']
    nr = min(len(rows), len(cons))
    t_mis = float(np.abs(rows[:nr, 0] - cons[:nr, 0]).max())
    d = np.abs(AR.e_of(rows, cj['theta'])[:nr] - AR.e_of(cons, cj['theta'])[:nr])
    sel = np.flatnonzero(cons[:, 21] <= AR.W_CUT)
    missing = int((sel >= len(rows)).sum())
    ds = d[sel[sel < nr]]
    sc, sf = AR.stop_of_copy(r1['meta']['stop']), stop_of_code(run)
    copy_done = sc is None and r1['meta']['steps_done'] == r1['meta']['n']
    code_done = sf is None and x['exit'] == 'exit 0'
    x.update(rows_code=len(cons), rows_copy=len(rows), rows_common=nr, t_mismatch_dt=t_mis/dt,
             comparable=t_mis <= AR.TOL_T*dt, rows_judged=int(len(sel)), rows_missing=missing,
             rows_over_W=int((cons[:, 21] > AR.W_CUT).sum()), max_de=float(ds.max()) if ds.size else None,
             max_de_all=float(d.max()), de_last=float(d[nr - 1]), t_last=float(cons[nr - 1, 0]),
             stop_copy=sc, stop_code=sf, class_copy='complete' if copy_done else 'stopped',
             class_code='complete' if code_done else 'stopped', wall=wall_of(run), nstep=cj['nstep'])
    x['same_step_stage'] = (sc is None and sf is None) or (
        sc is not None and sf is not None and (sc['step'], sc['stage'], sc['cause']) == (sf['step'], sf['stage'], sf['cause']))
    x['pass_e'] = bool(x['comparable'] and missing == 0 and ds.size > 0 and ds.max() <= AR.TOL_E)
    x['same_class'] = x['class_copy'] == x['class_code']
    reg = AA.cat_table(run, 'reg.dat')
    if reg is not None:
        reg = AA.dedup_t(reg)[0]
        on = np.flatnonzero(reg[:, 3] > 0)
        x['reg'] = dict(rows=int(len(reg)), nu_max_over_C2Delta=float(reg[:, 3].max()), frac_max=float(reg[:, 4].max()),
                        t_first_nu=float(reg[on[0], 0]) if on.size else None, steps_nu_pos=int(on.size))
    st = r1['stats']
    if st.size:
        k_nu, k_fr = RG.STATS.index('nu_max'), RG.STATS.index('frac')
        x['reg_copy'] = dict(nu_max_over_C2Delta=float(st[:, k_nu].max())/(GV.REG_C2*r1['meta']['Delta']),
                             frac_max=float(st[:, k_fr].max()), steps_nu_pos=int((st[:, k_nu] > 0).sum()))
    bud = AA.cat_table(run, 'budget.dat')
    if bud is not None and bud.shape[1] >= NBGT + 2:
        bud = AA.dedup_t(bud)[0]
        x['budget_reg'] = dict(eps_reg=[float(bud[:, NBGT].min()), float(bud[:, NBGT].max())],
                               int_eps_reg_dt=float(np.sum(bud[:, NBGT]*bud[:, 1])),
                               max_abs_dMdt_reg=float(np.max(np.abs(bud[:, NBGT + 1]))))
    x['pass_'] = bool(x['pass_e'] and x['same_class'])
    return x


def judge_t5(v2, reg):
    cases = {}
    for grp in GV.T5_GROUPS:
        run = Path(v2) / 't5' / ('%s_N32_f1' % grp)
        cases[run.name] = check_t5(run, Path(reg) / ('%s_N32_m1' % grp))
    lst = list(cases.values())
    walls = [(c['wall'], c['rows_code'] - 1) for c in lst if c.get('wall')]
    return dict(cases=cases, pass_=all(c['pass_'] for c in lst),
                wall_s=sum(w for w, _ in walls) if walls else None, steps=sum(s for _, s in walls) if walls else None)


# ---------------------------------------------------------------- stage 1b

PASS, FAIL, UNDECIDED = 'PASS', 'FAIL', '判定不能'


def first_diff_file(pa, pb):
    """Where two files first differ (None if equal).  Text (both ASCII): line (1-based, header lines included),
    entry (1-based, split at white space; None if the entries are equal) and the two lines (None past the end).
    Binary: byte offset, index of the 8-byte word (offset // 8) and the two words as float64 (None past the end)."""
    ba, bb = Path(pa).read_bytes(), Path(pb).read_bytes()
    if ba == bb:
        return None
    if is_text(ba) and is_text(bb):
        la, lb = ba.decode('ascii').splitlines(), bb.decode('ascii').splitlines()
        for i in range(max(len(la), len(lb))):
            x, y = (la[i] if i < len(la) else None), (lb[i] if i < len(lb) else None)
            if x == y:
                continue
            col = None
            if x is not None and y is not None:
                ta, tb = x.split(), y.split()
                col = next((j + 1 for j in range(max(len(ta), len(tb)))
                            if (ta[j] if j < len(ta) else None) != (tb[j] if j < len(tb) else None)), None)
            return dict(kind='text', line=i + 1, entry=col, a=x, b=y, lines=[len(la), len(lb)])
        return dict(kind='text', line=None, entry=None, note='same lines, different line ends',
                    lines=[len(la), len(lb)])
    n = min(len(ba), len(bb))
    d = np.nonzero(np.frombuffer(ba[:n], np.uint8) != np.frombuffer(bb[:n], np.uint8))[0]
    off = int(d[0]) if d.size else n
    k = off // 8

    def word(b):
        return float(np.frombuffer(b[8*k:8*k + 8], '<f8')[0]) if len(b) >= 8*k + 8 else None
    return dict(kind='binary', offset=off, word=k, a=word(ba), b=word(bb), sizes=[len(ba), len(bb)])


def compare_byte(ra, rb, skip_a=(), skip_b=(), special=None):
    """compare_runs in byte mode, with 'first': the first file in sorted order that is missing in rb, only in rb,
    different, or fails its special comparison (whose info must hold 'ok' and 'first'), and where it first differs."""
    res = compare_runs(ra, rb, skip_a, skip_b, special=special)
    bad = (set(res['missing']) | set(res['extra']) | set(res['differ'][:1])
           | {f for f, info in res['special'].items() if not info['ok']})
    assert bool(bad) == (not res['ok'])
    res['first'] = None
    if bad:
        f = min(bad)
        if f in res['missing']:
            res['first'] = dict(file=f, note='missing in %s' % Path(rb).name)
        elif f in res['extra']:
            res['first'] = dict(file=f, note='only in %s' % Path(rb).name)
        elif f in res['special']:
            res['first'] = dict(file=f, **(res['special'][f]['first'] or {}))
        else:
            res['first'] = dict(file=f, **first_diff_file(Path(ra) / f, Path(rb) / f))
    return res


def budget_1b(p_off, p_on, rel=False):
    """budget_on_off in byte mode, with 'ok' and 'first': the first data row (1-based, header lines not counted)
    and entry (1-based) where the rule fails (entry None if the row is missing or has the wrong number of entries)."""
    ok, info = budget_on_off(p_off, p_on, False)
    info['ok'], info['first'] = ok, None
    if ok:
        return ok, info
    r_off, r_on = budget_rows(p_off)[1], budget_rows(p_on)[1]
    for i in range(max(len(r_off), len(r_on))):
        a, b = (r_off[i] if i < len(r_off) else None), (r_on[i] if i < len(r_on) else None)
        if a is None or b is None or len(a) != NBGT or len(b) != NBGT + 2:
            info['first'] = dict(row=i + 1, entry=None,
                                 note='entries %s, %s' % (None if a is None else len(a), None if b is None else len(b)))
            break
        j = next((j for j in range(NBGT) if a[j] != b[j]), None)
        if j is not None:
            info['first'] = dict(row=i + 1, entry=j + 1, a=a[j], b=b[j])
            break
        j = next((j for j in (NBGT, NBGT + 1) if float(b[j]) != 0), None)
        if j is not None:
            info['first'] = dict(row=i + 1, entry=j + 1, a=None, b=b[j])
            break
    return ok, info


def reg_zero_1b(path, nstep):
    """reg.dat of 'on': nstep rows of 6 entries with entries 4-6 (nu_max/(C2 Delta), frac, max|R_lnD|) zero in
    every row.  Returns (ok, info) with the first row (1-based) and entry (1-based) that is not zero."""
    path = Path(path)
    if not path.exists():
        return False, dict(note='no reg.dat')
    reg = np.loadtxt(path, comments='#', ndmin=2)
    info = dict(rows=int(reg.shape[0]), cols=int(reg.shape[1]) if reg.size else 0, nstep=int(nstep),
                first_nonzero=None)
    if not (reg.size and reg.shape[0] == nstep and reg.shape[1] == 6):
        return False, info
    info['dt_reg'] = float(reg[0, 2])
    nz = np.argwhere(reg[:, 3:6] != 0)
    if nz.size:
        i, j = int(nz[0, 0]), int(nz[0, 1]) + 3
        info['first_nonzero'] = dict(row=i + 1, entry=j + 1, value=float(reg[i, j]))
    return not nz.size, info


def runs_ended(x, runs):
    """False, with a note, if a run did not end with exit 0 or was continued (as in stage 1)."""
    x['exit'] = {v: exit_of(r) for v, r in runs.items()}
    if any(s != 'exit 0' for s in x['exit'].values()):
        x['notes'].append('a run did not end with exit 0 (or was not run)')
        return False
    if any(chunked(r) for r in runs.values()):
        x['notes'].append('a run was continued (chunk_*)')
        return False
    x['wall'] = {v: wall_of(r) for v, r in runs.items()}
    return True


def verdict_of(vs):
    """FAIL if any FAIL (or nothing judged), else 判定不能 if any 判定不能, else PASS."""
    vs = list(vs)
    return FAIL if FAIL in vs or not vs else UNDECIDED if UNDECIDED in vs else PASS


def judge_t1_1b(v2):
    cases = {}
    for name in GV.T1:
        base = Path(v2) / 't1' / name
        runs = {v: base / v for v in ('v1a', 'v1b', 'v2')}
        x = cases[name] = dict(case=name, notes=[], verdict=FAIL)
        if runs_ended(x, runs):
            x['control'] = compare_byte(runs['v1a'], runs['v1b'])
            if not x['control']['ok']:
                x['verdict'] = UNDECIDED
            else:
                x['v2'] = compare_byte(runs['v1a'], runs['v2'])
                x['verdict'] = PASS if x['v2']['ok'] else FAIL
        x['pass_'] = x['verdict'] == PASS
    v = verdict_of(c['verdict'] for c in cases.values())
    return dict(cases=cases, verdict=v, pass_=v == PASS)


def judge_t4_1b(v2):
    cases = {}
    for name in GV.T4_1B:
        base = Path(v2) / 't4' / name
        runs = {v: base / v for v in ('off', 'off2', 'on')}
        x = cases[name] = dict(case=name, notes=[], verdict=FAIL)
        if runs_ended(x, runs):
            x['control'] = compare_byte(runs['off'], runs['off2'])
            if not x['control']['ok']:
                x['verdict'] = UNDECIDED
            elif not (runs['on'] / 'case.json').exists():
                x['notes'].append('no case.json in on')
            else:
                nstep = json.loads((runs['on'] / 'case.json').read_text())['nstep']
                ok_reg, x['reg'] = reg_zero_1b(runs['on'] / 'reg.dat', nstep)
                x['files'] = compare_byte(runs['off'], runs['on'], skip_b=('reg.dat',),
                                          special={'budget.dat': budget_1b})
                x['verdict'] = PASS if ok_reg and x['files']['ok'] else FAIL
        x['pass_'] = x['verdict'] == PASS
    v = verdict_of(c['verdict'] for c in cases.values())
    return dict(cases=cases, verdict=v, pass_=v == PASS)


def judge_1b(v2):
    gates = Path(v2) / 'gates.json'
    s = dict(stage='1b', criteria='byte equality only (README, 段階 1b)', v2=str(v2),
             gates=json.loads(gates.read_text()) if gates.exists() else None,
             T1=judge_t1_1b(v2), T4=judge_t4_1b(v2))
    s['verdict'] = verdict_of([s['T1']['verdict'], s['T4']['verdict']])
    s['pass_'] = s['verdict'] == PASS
    return s


def where(res):
    f = (res or {}).get('first')
    if not f:
        return '-'
    return ' '.join('%s %s' % (k, f[k]) for k in ('file', 'line', 'row', 'entry', 'offset', 'word', 'note')
                    if f.get(k) is not None)


def lines_1b(s):
    out = ['T1 %s' % s['T1']['verdict']]
    for c in s['T1']['cases'].values():
        out.append('  %-18s %s control byte %s [%s], v2 byte %s [%s] %s' % (
            c['case'], c['verdict'], c.get('control', {}).get('ok', '-'), where(c.get('control')),
            c.get('v2', {}).get('ok', '-'), where(c.get('v2')), '; '.join(c['notes'])))
    out.append('T4 %s' % s['T4']['verdict'])
    for c in s['T4']['cases'].values():
        r = c.get('reg', {})
        fz = r.get('first_nonzero')
        out.append('  %-16s %s control byte %s [%s], reg.dat %s rows, first nonzero %s, files byte %s [%s] %s' % (
            c['case'], c['verdict'], c.get('control', {}).get('ok', '-'), where(c.get('control')),
            r.get('rows', '-'), '-' if not fz else 'row %d entry %d' % (fz['row'], fz['entry']),
            c.get('files', {}).get('ok', '-'), where(c.get('files')), '; '.join(c['notes'])))
    out.append('all %s' % s['verdict'])
    return out


# ---------------------------------------------------------------- main

def fmt(v, f='%.3e'):
    return '-' if v is None else f % v


def lines(s):
    out = []
    t1 = s['T1']
    out.append('T1 %s (controls bitwise: %s)' % ('PASS' if t1['pass_'] else 'FAIL', t1['control_byte_all']))
    for c in t1['cases'].values():
        v = c.get('v2', {})
        out.append('  %-18s %s mode %s, control byte %s, v2 byte %s, differ %s, max_rel %s %s' % (
            c['case'], 'PASS' if c['pass_'] else 'FAIL', c.get('mode', '-'), c.get('control_byte', '-'),
            c.get('v2_byte', '-'), v.get('differ', '-'), fmt(v.get('max_rel')), '; '.join(c['notes'])))
    out.append('T2 %s' % ('PASS' if s['T2']['pass_'] else 'FAIL'))
    for c in s['T2']['cases'].values():
        out.append('  %-10s %s u %s t %s cons %s reg %s budget %s %s' % (
            c['case'], 'PASS' if c['pass_'] else 'FAIL', fmt(c.get('err_u')), fmt(c.get('err_t')),
            fmt(c.get('err_cons')), fmt(c.get('err_reg')),
            ' '.join('%s %.2e' % kv for kv in c.get('err_bud', {}).items()) or '-', '; '.join(c['notes'])))
    t3 = s['T3']
    out.append('T3 %s byte %s, err_nu/(C2 Delta) %s, field %s %s' % (
        'PASS' if t3['pass_'] else 'FAIL', t3.get('byte_equal', '-'), fmt(t3.get('err_nu')),
        fmt(t3.get('err_field')), '; '.join(t3['notes'])))
    out.append('T4 %s' % ('PASS' if s['T4']['pass_'] else 'FAIL'))
    for c in s['T4']['cases'].values():
        f = c.get('files', {})
        out.append('  %-16s %s mode %s, reg zero %s (%s rows), files ok %s, differ %s, budget %s %s' % (
            c['case'], 'PASS' if c['pass_'] else 'FAIL', c['mode'], c.get('reg_zero', '-'), c.get('reg_rows', '-'),
            f.get('ok', '-'), f.get('differ', '-'), f.get('special', {}).get('budget.dat', '-'), '; '.join(c['notes'])))
    t5 = s['T5']
    out.append('T5 %s (wall %s s over %s steps)' % ('PASS' if t5['pass_'] else 'FAIL', t5['wall_s'], t5['steps']))
    for c in t5['cases'].values():
        g = (lambda st: 'complete' if st is None else '%s step %s stage %s' % (st['cause'], st['step'], st['stage']))
        out.append('  %-18s %s max|de| %s over %s rows (missing %s, W>%g %s)  copy: %s  code: %s  wall %s %s' % (
            c['case'], 'PASS' if c['pass_'] else 'FAIL', fmt(c.get('max_de')), c.get('rows_judged', '-'),
            c.get('rows_missing', '-'), AR.W_CUT, c.get('rows_over_W', '-'),
            g(c['stop_copy']) if 'stop_copy' in c else '-', g(c['stop_code']) if 'stop_code' in c else '-',
            c.get('wall', '-'), '; '.join(c['notes'])))
    out.append('all %s' % ('PASS' if s['pass_'] else 'FAIL'))
    return out


def judge(v2, reg):
    t1 = judge_t1(v2)
    s = dict(criteria=dict(REL=REL, TOL_U=TOL_U, TOL_B=TOL_B, TOL_NU=TOL_NU, W_CUT=AR.W_CUT, TOL_E=AR.TOL_E,
                           TOL_T=AR.TOL_T, CONS_COLS=CONS_COLS), v2=str(v2), reg=str(reg),
             T1=t1, T2=judge_t2(v2), T3=judge_t3(v2), T4=judge_t4(v2, t1['control_byte_all']), T5=judge_t5(v2, reg))
    s['pass_'] = all(s[t]['pass_'] for t in ('T1', 'T2', 'T3', 'T4', 'T5'))
    return s


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--stage', choices=('1', '1b'), default='1')
    ap.add_argument('--v2', default=None, help='default runs/v2, or runs/v2_1b with --stage 1b')
    ap.add_argument('--reg', default=str(RUNS / 'reg_20261204' / '0b1' / 'RJD'))
    a = ap.parse_args(argv)
    if a.stage == '1b':
        v2 = Path(a.v2 or RUNS / 'v2_1b')
        s = judge_1b(v2)
        (v2 / 'summary_v2_1b.json').write_text(json.dumps(s, indent=1, ensure_ascii=False, default=float))
        print('\n'.join(lines_1b(s)))
        return 0 if s['pass_'] else 1
    v2 = Path(a.v2 or RUNS / 'v2')
    s = judge(v2, Path(a.reg))
    (v2 / 'summary_v2.json').write_text(json.dumps(s, indent=1, default=float))
    print('\n'.join(lines(s)))
    return 0 if s['pass_'] else 1


if __name__ == '__main__':
    sys.exit(main())
