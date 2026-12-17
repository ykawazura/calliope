#!/usr/bin/env python3
"""Check stage 0 of SRMHD_COMP_ISOTH (README, 正則化の候補, written before the runs) on the output of
srmhd_reg.py batch.

    python3 analyze_reg.py 01 [--runs DIR] [--out DIR] [--cases C1,C2,...]
        (default tests/SRMHD_COMP_ISOTH/runs/a6 and tests/SRMHD_COMP_ISOTH/runs/reg_20261204; writes
        OUT/summary_01.json and prints one line per run)
    python3 analyze_reg.py 0a  [--runs DIR] [--out DIR]                  -> OUT/summary_0a.json
    python3 analyze_reg.py 0b1 [--runs DIR] [--out DIR]                  -> OUT/summary_0b1.json
    python3 analyze_reg.py 0b2 [--runs DIR] [--out DIR] [--cands A,B]    -> OUT/summary_0b2.json
    python3 analyze_reg.py 0b3 [--runs DIR] [--out DIR] [--cands A,B]    -> OUT/summary_0b3.json
        (--cands of 0b2: the 2 floorless candidates combined with the floors, default top2 of summary_0b1.json;
        of 0b3: the 2 candidates at 64^3, default top2 of summary_0b2.json)

0-1 (写しの確かめ), for the 16 runs <group>_N<N>_f1 (8 groups, N = 32, 64):
  e(t)       E_fluc(t)/E_fluc(0), E_fluc = E - M (1 + 3 Theta) - E_Bm (conservation.dat columns 8, 3, 12), as
             analyze_a6.series; the rows of the copy are the conservation.dat rows of srmhd_reg.run_case (start of
             each step, and the end).
  matching   row i of the copy with row i of the code's conservation.dat (analyze_a4a5.cat_table over the chunks,
             analyze_a4a5.dedup_t); the rows are comparable if their times agree to TOL_T dt.
  criterion  over the rows of the code with W_max (column 22) <= W_CUT, every row exists in the copy and
             max |e_np - e_F| <= TOL_E.
  record     the stop of the copy (step, stage, t, reason) next to the stop of the code (analyze_a6.stop_info), the
             difference at the last common row, the maximum over all the common rows and the number of rows of
             the code with W_max > W_CUT.
  01r        for the 10 runs of the stopped groups, OUT/01r/v1/<run> equals OUT/01/v1/<run> bit for bit: rows and
             stats of the npz (shape and bytes) and the stop of the json (step, stage, t, reason).
A run passes 0-1 if it is comparable and meets the criterion, and (stopped groups) its 01r equals its 01.

0a (dt の細分), for the 10 runs of the stopped groups: t_s(m) is the time at the start of the stopped step of
OUT/0a/v1/<group>_N<N>_m<m> (m = 1: OUT/01/v1); m16, m8, m4 are 16, 8, 4 (8, 4, 2 for cold_A0.3 at 64^3).
  blow-up      m16, m8, m4 stop, |t_s(m16) - t_s(m8)| <= TS_TOL T_A and |t_s(m16) - t_s(m8)| <= |t_s(m8) - t_s(m4)|
  instability  t_s(m16) >= 2 t_s(1), or m16 runs to its last step (t_cap) without a stop
  class        'both' if both hold, else 'blowup', 'instability' or 'unclassified'; 'incomplete' if a run has no
               output or ends before its last step without a stop
  record       per m: t_s, stage, cause, reason, the maxima of W_max and the minimum of rho_min over the rows

0b (正則化の候補), per candidate and group (32^3: 0b1 and 0b2; 64^3: 0b3; the copy at dt of A6 to 2 T_A):
  done   the run has no stop and steps_done = n = nstep of case.json
  Q1     (stopped groups) done
  Q2     (completed groups) done, the rows compare with 01 (times to TOL_T dt) and max_t |e_R - e_v1| <= Q2_REF
         (README: max_t |e_v1,N - e_v1,2N| of the code, runs/a6/summary.json); ratio = max_t |e_R - e_v1|/Q2_REF,
         infinity if the run is not done
  Q3     (runs) over the rows, max divb_rms and max divb_max <= DIVB_FAC times their maxima over the rows of the 8
         code runs of v1 at the same N (runs/a6); the single-test part of Q3 is test_srmhd_reg 6
  record min rho_min, max W_max, max nu_max/Delta, max frac, dt nu_max K2 (ln D on the whole grid, S and B in the
         mask), dt max|R_lnD|, sum(eps_reg) dt and its extremes, the floor (max cells, sum(floor_M) dt,
         sum(floor_E) dt), max |M - M_v1|/M_v1(0), max |P - P_v1| (stats: stage 1 of each step)
  order  no order if a run of a candidate of the set (0b1: 10, 0b2: 16) has no output (flagged; ask the user);
         else the candidates that meet Q3, by (more Q1, more Q2, smaller max ratio), then the name; a tie of the
         key at places 2 and 3 is flagged
  select 0b1: the first 2 of the 10 floorless candidates (combined with the floors in 0b2). 0b2: if a floorless
         candidate meets Q1 in all 5 stopped groups, only the floorless candidates are ordered, else all 16; the
         first 2 go to 0b3. 0b3: the order is recorded, nothing is selected (G0); max_t |e_32 - e_64| of the
         groups done at both N (row 2j of 64^3 with row j of 32^3 of 0b1 or 0b2, times to TOL_T dt_32)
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
import analyze_a6 as A6       # noqa: E402
import srmhd_reg as RG        # noqa: E402

W_CUT = 10.0       # rows of the code with W_max <= W_CUT are compared
TOL_E = 1e-6       # max |e_np - e_F| over those rows
TOL_T = 1e-6       # |t_np - t_F| <= TOL_T dt for comparable rows
NS = (32, 64)
RE_NPTS = re.compile(r'(?:failed at|check_state:)\s+(\d+) points')
TS_TOL = 0.01      # 0a: |t_s(16) - t_s(8)| <= TS_TOL T_A
DIVB_FAC = 10.0    # 0b Q3: div B of a run <= DIVB_FAC times that of the code's v1 runs at the same N
# 0b Q2: max_t |e_v1,N - e_v1,2N| of the code (README, runs/a6/summary.json 'convergence', kind N)
Q2_REF = {('cold_A0.1', 32): 0.023946717588796962, ('cold_A0.1', 64): 0.0008234445807776547,
          ('hot_A0.1', 32): 0.02400715382287255, ('hot_A0.1', 64): 0.0008280769609476657,
          ('hot_A0.3', 32): 0.08438094266784513, ('hot_A0.3', 64): 0.030002240491589616}
# sum_d max k_d^2: ln D on the whole grid (Nyquist 0), S and B inside the 2/3 mask (README, 0b の基準)
K2 = {32: (675, 300), 64: (2883, 1323)}
INF = float('inf')


def e_of(rows, theta):
    ef = rows[:, 7] - rows[:, 2]*(1 + 3*theta) - rows[:, 11]
    return ef/ef[0]


def load(out):
    npz, js = RG.out_paths(out)
    if not js.exists() or not npz.exists():
        return None
    z = np.load(npz)
    return dict(rows=z['rows'], stats=z['stats'], meta=json.loads(js.read_text()))


def stop_of_copy(st):
    """cause (recovery, closure, invalid_state) and number of points of a stop of srmhd_reg.run_case."""
    if st is None:
        return None
    r = st['reason']
    cause = ('recovery' if r.startswith('recovery') else 'closure' if r.startswith('closure')
             else 'invalid_state' if r.startswith('check_state') else 'other')
    m = RE_NPTS.search(r)
    return dict(cause=cause, step=st['step'], stage=st['stage'], t=st['t'], n_points=int(m.group(1)) if m else None)


def stop_of_code(run):
    st = (run / 'exit_status').read_text().strip() if (run / 'exit_status').exists() else ''
    if st == 'exit 0':
        return None
    _, _, info = A6.stop_info(run, st)
    return {k: info.get(k) for k in ('cause', 'step', 'stage', 't', 'n_points')}


def same(a, b):
    """Bitwise equality of two arrays (shape, dtype and bytes)."""
    return a.shape == b.shape and a.dtype == b.dtype and a.tobytes() == b.tobytes()


def check_01(runs, out, case):
    """dict of the 0-1 check of one run <group>_N<N>_f1 (case = '<group>_N<N>')."""
    run = Path(runs) / (case + '_f1')
    cj = json.load(open(run / 'case.json'))
    cons = AA.cat_table(run, 'conservation.dat')
    cons = AA.dedup_t(cons)[0]
    r1 = load(Path(out) / '01' / 'v1' / (case + '_m1'))
    res = dict(case=case, group=case.rsplit('_N', 1)[0], N=int(case.rsplit('_N', 1)[1]), rows_code=len(cons),
               stop_code=stop_of_code(run))
    if r1 is None:
        res.update(pass_e=False, notes=['no output of 01'], pass_=False)
        return res
    rows, dt = r1['rows'], cj['dt']
    nr = min(len(rows), len(cons))
    t_mis = float(np.abs(rows[:nr, 0] - cons[:nr, 0]).max())
    ea, eb = e_of(rows, cj['theta']), e_of(cons, cj['theta'])
    d = np.abs(ea[:nr] - eb[:nr])
    sel = np.flatnonzero(cons[:, 21] <= W_CUT)
    missing = int((sel >= len(rows)).sum())
    ds = d[sel[sel < nr]]
    res.update(rows_copy=len(rows), rows_common=nr, t_mismatch_dt=t_mis/dt, comparable=t_mis <= TOL_T*dt,
               rows_judged=int(len(sel)), rows_missing=missing, rows_over_W=int((cons[:, 21] > W_CUT).sum()),
               max_de=float(ds.max()) if ds.size else None,
               row_of_max=int(sel[sel < nr][ds.argmax()]) if ds.size else None,
               max_de_all=float(d.max()), de_last=float(d[nr - 1]), t_last=float(cons[nr - 1, 0]),
               W_code_last=float(cons[nr - 1, 21]), W_copy_last=float(rows[nr - 1, 21]),
               stop_copy=stop_of_copy(r1['meta']['stop']), steps_copy=r1['meta']['steps_done'], notes=[])
    res['pass_e'] = bool(res['comparable'] and missing == 0 and ds.size > 0 and ds.max() <= TOL_E)
    sc, sf = res['stop_copy'], res['stop_code']
    res['stop_same_step_stage'] = (sc is None and sf is None) or (
        sc is not None and sf is not None and (sc['step'], sc['stage'], sc['cause']) == (sf['step'], sf['stage'], sf['cause']))
    res['pass_'] = res['pass_e']
    if res['group'] in RG.GROUPS_STOP:
        r2 = load(Path(out) / '01r' / 'v1' / (case + '_m1'))
        if r2 is None:
            res.update(pass_r=False, pass_=False)
            res['notes'].append('no output of 01r')
        else:
            m1, m2 = r1['meta']['stop'], r2['meta']['stop']
            rep = dict(rows=same(r1['rows'], r2['rows']), stats=same(r1['stats'], r2['stats']),
                       stop=(m1 is None and m2 is None) or (m1 is not None and m2 is not None and all(
                           m1[k] == m2[k] for k in ('step', 'stage', 't', 'reason'))))
            res.update(repro=rep, pass_r=all(rep.values()))
            res['pass_'] = res['pass_e'] and res['pass_r']
    return res


def judge_01(runs, out, cases=None):
    cases = cases or ['%s_N%d' % (g, n) for g in RG.GROUPS_STOP + RG.GROUPS_DONE for n in NS]
    lst = [check_01(runs, out, c) for c in cases]
    return dict(phase='01', criteria=dict(W_CUT=W_CUT, TOL_E=TOL_E, TOL_T=TOL_T), runs=str(runs), out=str(out),
                cases=lst, n_cases=len(lst), n_pass=sum(x['pass_'] for x in lst),
                pass_=all(x['pass_'] for x in lst))


def line_01(x):
    sc, sf = x.get('stop_copy'), x.get('stop_code')
    f = (lambda s: 'complete' if s is None else '%s step %d stage %d (%s pts)' % (s['cause'], s['step'], s['stage'],
                                                                              s['n_points']))
    return ('%-16s %s  max|de| %s over %d rows (missing %d, W>%g %d), last %.3e  copy: %s  code: %s%s'
            % (x['case'], 'PASS' if x['pass_'] else 'FAIL',
               '%.3e' % x['max_de'] if x.get('max_de') is not None else '-', x.get('rows_judged', 0),
               x.get('rows_missing', 0), W_CUT, x.get('rows_over_W', 0), x.get('de_last', float('nan')),
               f(sc) if 'stop_copy' in x else '-', f(sf),
               '' if 'pass_r' not in x else '  01r %s' % ('= 01' if x['pass_r'] else '/= 01 %s' % x['repro'])))


def case_of(job):
    """(group, N, m) of a job of srmhd_reg.jobs (its output is .../<group>_N<N>_m<m>)."""
    c, m = Path(job['out']).name.rsplit('_m', 1)
    g, n = c.rsplit('_N', 1)
    return g, int(n), int(m)


def v1_of(out, grp, N):
    return load(Path(out) / '01' / 'v1' / ('%s_N%d_m1' % (grp, N)))


# ---------------------------------------------------------------- 0a

def run_0a(r, m, nmax=None):
    """Record of one run of 0a (r from load, or None)."""
    if r is None:
        return dict(m=m, nmax=nmax, output=False, complete=False)
    mt, rows = r['meta'], r['rows']
    st = stop_of_copy(mt['stop'])
    x = dict(m=m, nmax=nmax, output=True, n=mt['n'], steps_done=mt['steps_done'], stopped=st is not None,
             t_s=st['t'] if st else None, t_s_TA=st['t']/mt['T_A'] if st else None,
             stage=st['stage'] if st else None, cause=st['cause'] if st else None,
             reason=mt['stop']['reason'] if st else None, t_end=float(rows[-1, 0]),
             t_end_TA=float(rows[-1, 0])/mt['T_A'],
             W_max=float(rows[:, 21].max()), rho_min=float(rows[:, 17].min()))
    x['complete'] = x['stopped'] or x['steps_done'] == x['n']
    return x


def check_0a(out, grp, N, js):
    """Class of one stopped group at N from the 01 run (m = 1) and its 0a runs js."""
    r1 = v1_of(out, grp, N)
    per = [run_0a(r1, 1)] + [run_0a(load(j['out']), j['m'], j['nmax']) for j in sorted(js, key=lambda j: j['m'])]
    T_A = r1['meta']['T_A'] if r1 is not None else None
    res = dict(case='%s_N%d' % (grp, N), group=grp, N=N, T_A=T_A, ms=[x['m'] for x in per], runs=per)
    if not all(x['complete'] for x in per):
        res.update(cls='incomplete', blowup=None, instability=None)
        return res
    a, b, c = per[-3:]                       # m4, m8, m16 (2, 4, 8 for cold_A0.3 at 64^3)
    s1 = per[0]
    d_cb = abs(c['t_s'] - b['t_s']) if c['stopped'] and b['stopped'] else None
    d_ba = abs(b['t_s'] - a['t_s']) if b['stopped'] and a['stopped'] else None
    blow = bool(a['stopped'] and b['stopped'] and c['stopped'] and d_cb <= TS_TOL*T_A and d_cb <= d_ba)
    inst = bool((c['stopped'] and c['t_s'] >= 2*s1['t_s']) or not c['stopped'])
    res.update(blowup=blow, instability=inst, dts_hi_TA=None if d_cb is None else d_cb/T_A,
               dts_lo_TA=None if d_ba is None else d_ba/T_A,
               ts_ratio=c['t_s']/s1['t_s'] if c['stopped'] else None,
               cls='both' if blow and inst else 'blowup' if blow else 'instability' if inst else 'unclassified')
    return res


def judge_0a(runs, out):
    by = {}
    for j in RG.jobs('0a', runs, out):
        g, n, _ = case_of(j)
        by.setdefault((g, n), []).append(j)
    lst = [check_0a(out, g, n, by[(g, n)]) for g in RG.GROUPS_STOP for n in NS]
    cls = [x['cls'] for x in lst]
    return dict(phase='0a', criteria=dict(TS_TOL=TS_TOL), runs=str(runs), out=str(out), cases=lst,
                counts={k: cls.count(k) for k in ('blowup', 'instability', 'both', 'unclassified', 'incomplete')},
                complete='incomplete' not in cls)


def line_0a(x):
    f = (lambda r: '%d:%s' % (r['m'], '-' if not r['output'] else ('%.4f' % r['t_s_TA']) if r['stopped']
                              else ('end %.4f' % r['t_end_TA']) if r['complete'] else 'short %.4f' % r['t_end_TA']))
    return '%-16s %-12s t_s/T_A  %s' % (x['case'], x['cls'], '  '.join(f(r) for r in x['runs']))


# ---------------------------------------------------------------- 0b

def code_divb(runs, N):
    """Maxima of divb_rms and divb_max (columns 26 and 27) over the rows of the 8 code runs of v1 at N."""
    a = []
    for g in RG.GROUPS_STOP + RG.GROUPS_DONE:
        t = AA.cat_table(Path(runs) / ('%s_N%d_f1' % (g, N)), 'conservation.dat')
        if t is None:
            raise FileNotFoundError('conservation.dat of %s_N%d_f1' % (g, N))
        a.append(AA.dedup_t(t)[0])
    return float(max(x[:, 25].max() for x in a)), float(max(x[:, 26].max() for x in a))


def compare_rows(ra, rb, theta, dt, step=1):
    """max |e_a - e_b| over the common rows (row step*j of a with row j of b) and whether their times agree."""
    a = ra[::step]
    n = min(len(a), len(rb))
    t_mis = float(np.abs(a[:n, 0] - rb[:n, 0]).max())
    d = np.abs(e_of(ra, theta)[::step][:n] - e_of(rb, theta)[:n])
    return dict(n=n, t_mismatch_dt=t_mis/dt, comparable=t_mis <= TOL_T*dt, max_de=float(d.max()))


def check_0b(runs, out, job, divb_ref):
    """Record and Q1-Q3 of one run of 0b."""
    g, N, _ = case_of(job)
    cj = json.load(open(Path(runs) / ('%s_N%d_f1' % (g, N)) / 'case.json'))
    r = load(job['out'])
    res = dict(cand=job['cand'], group=g, N=N, stopped_group=g in RG.GROUPS_STOP, output=r is not None)
    if r is None:
        res.update(done=False, q1=False if g in RG.GROUPS_STOP else None, q2=False if g in RG.GROUPS_DONE else None,
                   ratio=INF if g in RG.GROUPS_DONE else None, q3=None)
        return res
    mt, rows, sts = r['meta'], r['rows'], r['stats']
    dt, theta = mt['dt'], cj['theta']
    st = stop_of_copy(mt['stop'])
    done = st is None and mt['steps_done'] == cj['nstep']
    res.update(n=mt['n'], nstep=cj['nstep'], steps_done=mt['steps_done'], done=done, stop=st,
               t_end_TA=float(rows[-1, 0])/mt['T_A'], rho_min=float(rows[:, 17].min()), W_max=float(rows[:, 21].max()),
               divb_rms=float(rows[:, 25].max()), divb_max=float(rows[:, 26].max()))
    res['q3'] = bool(res['divb_rms'] <= DIVB_FAC*divb_ref[0] and res['divb_max'] <= DIVB_FAC*divb_ref[1])
    v = v1_of(out, g, N)
    if v is None:
        res['notes'] = ['no output of 01']
    else:
        c = compare_rows(rows, v['rows'], theta, dt)
        vr, n = v['rows'], c['n']
        M0 = vr[0, 2]
        res.update(rows_v1=len(vr), cmp_v1=c, dM_rel=float(np.abs(rows[:n, 2] - vr[:n, 2]).max()/M0),
                   dP_rel=float(np.abs(rows[:n, 4:7] - vr[:n, 4:7]).max()/M0))
    if g in RG.GROUPS_STOP:
        res['q1'] = done
    else:
        ok = done and v is not None and res['cmp_v1']['comparable'] and len(rows) == len(v['rows'])
        res['ratio'] = res['cmp_v1']['max_de']/Q2_REF[(g, N)] if ok else INF
        res['q2'] = bool(res['ratio'] <= 1.0)
    if len(sts):
        s = {k: sts[:, i] for i, k in enumerate(RG.STATS)}
        nu = float(s['nu_max'].max())
        res['stats'] = dict(steps=len(sts), nu_Delta_max=nu/mt['Delta'], frac_max=float(s['frac'].max()),
                            dt_nu_K2_lnD=dt*nu*K2[N][0], dt_nu_K2_SB=dt*nu*K2[N][1],
                            dt_RlnD_max=dt*float(s['RlnD_max'].max()), eps_reg_int=float(s['eps_reg'].sum())*dt,
                            eps_reg_min=float(s['eps_reg'].min()), eps_reg_max=float(s['eps_reg'].max()),
                            floor_n_max=float(s['floor_n'].max()), floor_M_int=float(s['floor_M'].sum())*dt,
                            floor_E_int=float(s['floor_E'].sum())*dt)
    return res


def cand_summary(cand, lst):
    st = [x for x in lst if x['group'] in RG.GROUPS_STOP]
    dn = [x for x in lst if x['group'] in RG.GROUPS_DONE]
    return dict(cand=cand, floorless='rho_floor' not in RG.parse_cand(cand),
                complete=len(lst) == len(RG.GROUPS_STOP + RG.GROUPS_DONE) and all(x['output'] for x in lst),
                nQ1=sum(bool(x['q1']) for x in st), nQ2=sum(bool(x['q2']) for x in dn),
                max_ratio=max(x['ratio'] for x in dn), q3=all(x['q3'] is True for x in lst),
                q1_all=all(x['q1'] for x in st),
                q1_groups=[x['group'] for x in st if x['q1']], q2_groups=[x['group'] for x in dn if x['q2']])


def key_0b(c):
    return (-c['nQ1'], -c['nQ2'], c['max_ratio'])


def select_0b(cs, floorless_rule):
    """Order of the candidate summaries cs (README, 0b の基準 and 0a と 0b の判定の細目)."""
    res = dict(incomplete=[c['cand'] for c in cs if not c['complete']],
               excluded_q3=[c['cand'] for c in cs if not c['q3']])
    if res['incomplete']:
        res.update(order=None, top2=None, tie_2_3=None, only_floorless=None)
        return res
    ok = [c for c in cs if c['q3']]
    fl = [c for c in ok if c['floorless']]
    only = floorless_rule and any(c['q1_all'] for c in fl)
    pool = sorted(fl if only else ok, key=lambda c: key_0b(c) + (c['cand'],))
    res.update(only_floorless=only, order=[c['cand'] for c in pool], top2=[c['cand'] for c in pool[:2]],
               tie_2_3=len(pool) >= 3 and key_0b(pool[1]) == key_0b(pool[2]))
    return res


def group_runs(runs, out, js, divb):
    """Records of the runs of jobs js, by candidate in the order of first appearance."""
    by = {}
    for j in js:
        by.setdefault(j['cand'], []).append(check_0b(runs, out, j, divb[case_of(j)[1]]))
    order = {g: i for i, g in enumerate(RG.GROUPS_STOP + RG.GROUPS_DONE)}
    return {c: sorted(lst, key=lambda x: order[x['group']]) for c, lst in by.items()}


def e32_e64(out, cand, x64, theta):
    """max_t |e_32 - e_64| of a group done at both N (row 2j of 64^3 with row j of 32^3)."""
    ph = '0b1' if 'rho_floor' not in RG.parse_cand(cand) else '0b2'
    r32 = load(Path(out) / ph / cand / ('%s_N32_m1' % x64['group']))
    if r32 is None:
        return dict(phase32=ph, done32=False)
    m32 = r32['meta']
    done32 = m32['stop'] is None and m32['steps_done'] == m32['n']
    res = dict(phase32=ph, done32=done32)
    if done32 and x64['done']:
        r64 = load(Path(out) / '0b3' / cand / ('%s_N64_m1' % x64['group']))
        c = compare_rows(r64['rows'], r32['rows'], theta, m32['dt'], step=2)
        res.update(c, rows32=len(r32['rows']), rows64=len(r64['rows']),
                   max_de_e32_e64=c['max_de'] if c['comparable'] and 2*(len(r32['rows']) - 1) == len(r64['rows']) - 1
                   else None)
    return res


def judge_0b(phase, runs, out, cands=None):
    N0 = 64 if phase == '0b3' else 32
    divb = {N0: code_divb(runs, N0)}
    res = dict(phase=phase, criteria=dict(TOL_T=TOL_T, DIVB_FAC=DIVB_FAC, Q2_REF={'%s_N%d' % k: v for k, v in
                                                                                  Q2_REF.items()}),
               runs=str(runs), out=str(out), cands=cands, divb_ref={str(N): v for N, v in divb.items()})
    if phase == '0b1':
        by = group_runs(runs, out, RG.jobs('0b1', runs, out), divb)
    elif phase == '0b2':
        by = group_runs(runs, out, RG.jobs('0b1', runs, out), divb)
        by.update(group_runs(runs, out, RG.jobs('0b2', runs, out, cands), divb))
    else:
        by = group_runs(runs, out, RG.jobs('0b3', runs, out, cands), divb)
    cs = [cand_summary(c, lst) for c, lst in by.items()]
    res.update(candidates=cs, runs_by_cand=by, selection=select_0b(cs, floorless_rule=phase == '0b2'))
    if phase == '0b3':
        res['selection']['top2'] = None             # 0b3 only records the order (G0)
        for c, lst in by.items():
            for x in lst:
                if x['output']:
                    x['e32_e64'] = e32_e64(out, c, x, json.load(open(Path(runs) / ('%s_N64_f1' % x['group'])
                                                                      / 'case.json'))['theta'])
    return res


def line_0b(c, by):
    lst = by[c['cand']]
    f = lambda v, fmt='%.3e': '-' if v is None else fmt % v     # noqa: E731
    nu = [x['stats']['nu_Delta_max'] for x in lst if 'stats' in x]
    return ('%-14s Q1 %d/%d  Q2 %d/%d  max ratio %s  Q3 %s  min rho %s  max W %s  max nu/Delta %s  %s'
            % (c['cand'], c['nQ1'], len(RG.GROUPS_STOP), c['nQ2'], len(RG.GROUPS_DONE), f(c['max_ratio']),
               'ok' if c['q3'] else 'FAIL', f(min((x['rho_min'] for x in lst if x['output']), default=None)),
               f(max((x['W_max'] for x in lst if x['output']), default=None)), f(max(nu, default=None), '%.4f'),
               '' if c['complete'] else 'INCOMPLETE'))


def default_cands(out, phase):
    src = {'0b2': 'summary_0b1.json', '0b3': 'summary_0b2.json'}[phase]
    s = json.loads((Path(out) / src).read_text())
    top = s['selection']['top2']
    if not top or len(top) != 2:
        raise RuntimeError('%s has no 2 selected candidates (%s)' % (src, s['selection']))
    return top


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('phase', choices=['01', '0a', '0b1', '0b2', '0b3'])
    ap.add_argument('--runs', default=str(HERE.parent / 'runs' / 'a6'))
    ap.add_argument('--out', default=str(HERE.parent / 'runs' / 'reg_20261204'))
    ap.add_argument('--cases')
    ap.add_argument('--cands')
    args = ap.parse_args()
    if args.phase == '01':
        s = judge_01(args.runs, args.out, args.cases.split(',') if args.cases else None)
        Path(args.out, 'summary_01.json').write_text(json.dumps(s, indent=1))
        for x in s['cases']:
            print(line_01(x))
        print('0-1: %d of %d runs pass; %s' % (s['n_pass'], s['n_cases'], 'PASS' if s['pass_'] else 'FAIL'))
        return 0 if s['pass_'] else 1
    if args.phase == '0a':
        s = judge_0a(args.runs, args.out)
        Path(args.out, 'summary_0a.json').write_text(json.dumps(s, indent=1))
        for x in s['cases']:
            print(line_0a(x))
        print('0a: %s' % ', '.join('%s %d' % kv for kv in s['counts'].items()))
        return 0 if s['complete'] else 1
    cands = args.cands.split(',') if args.cands else (default_cands(args.out, args.phase) if args.phase != '0b1'
                                                      else None)
    s = judge_0b(args.phase, args.runs, args.out, cands)
    Path(args.out, 'summary_%s.json' % args.phase).write_text(json.dumps(s, indent=1))
    for c in s['candidates']:
        print(line_0b(c, s['runs_by_cand']))
    sel = s['selection']
    print('%s: order %s; top2 %s; excluded by Q3 %s; only floorless %s; tie at 2-3 %s; incomplete %s'
          % (args.phase, sel['order'], sel['top2'], sel['excluded_q3'], sel['only_floorless'], sel['tie_2_3'],
             sel['incomplete']))
    return 0 if sel['order'] is not None else 1


if __name__ == '__main__':
    sys.exit(main())
