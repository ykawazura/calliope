#!/usr/bin/env python3
"""Inputs of the tests T1-T5 of v2 of SRMHD_COMP_ISOTH (README, v2: 試験の基準, written before the runs).

    python3 gen_v2.py [--stage 1|1b|1c|1e] [--out DIR] [--src DIR] [--a6 DIR] [--a6v2 DIR]
        defaults: --stage 1, --out tests/SRMHD_COMP_ISOTH/runs/v2 (runs/v2_1b with --stage 1b, runs/a6_v2 with
        --stage 1c, runs/a6_v2_1e with --stage 1e), --a6v2 tests/SRMHD_COMP_ISOTH/runs/a6_v2 (the runs of 1c),
        --src tests/SRMHD_COMP_ISOTH/runs (the cases of A1-A5 of T1 and T4, as <src>/a1a3/..., <src>/a3b/...,
        <src>/a4a5/...), --a6 tests/SRMHD_COMP_ISOTH/runs/a6.
        Writes OUT/gates.json and, if every gate passes, OUT/cases.txt; exits with 1 if a gate fails.

Layout of OUT (cases.txt lists the run directories relative to the root of the tree, by decreasing cost):
  t1/<name>/v1a, v1b, v2   the 4 cases of T1 as their sources, without &reg_parameters; a file "exe" names
                           bin/calliope_srmhd_v1 (v1a, v1b: the control) or bin/calliope_srmhd_v2 (v2). The A6
                           case (a6_hot_A0.3_N32) has nstep = 50.
  t2/<grid>_<split>        the ball of ln rho (below) on 16^3 (n1, n2, n2z, n4) and 16x16x2 (n1, n2), reg_on = T,
                           dt = 0.02, 20 steps, budget = T; n2z has dim1 = 2 (z split). The copy's run from the same
                           initial state is t2/reference_<grid>.npz (u, cons, budget, stats; meta in the json).
  t3/<split>               reg_selftest = T on 32x16x16 with lx = 2 (n1, n2, n2z, n4); the ic is the uniform state.
  t4/<name>/on, off        the 4 cases of T4 with &reg_parameters reg_on = T and F (v2)
  t5/<group>_N32_f1        the 8 groups of A6 at 32^3 (f = 1) with reg_on = T (v2), the nstep of A6 (2 T_A)
The input of a run is its source calliope.in with single-line changes (set_value) and the group &reg_parameters
appended; nproc, ic/ and case.json are copied (case.json gets nstep, test and reg).

Stage 1b (README, 段階 1b; the binaries v1e and v2e link the P3DFFT built with FFTW_ESTIMATE) writes T1 and T4 only:
  t1/<name>/v1a, v1b, v2   the 4 cases of T1 as stage 1, exe bin/calliope_srmhd_v1e (v1a, v1b) and _v2e (v2)
  t4/<name>/off, off2, on  the 4 cases of T4_1B (a4a_hot_N32 in place of a4a_cold_N16), exe _v2e; off2 is off again
                           (the control of T4)
  gate of T4: dt < dt_reg, Delta the same in the active directions, and max J <= 0.25 over every stage of every
  step of the copy (RegMap('RJD') with the dissipation, filters and recovery settings of calliope.in, the fixed dt
  of case.json, nstep steps from the filtered initial state)

Stage 1c (README, 段階 1c: A6 の v2 での走らせ直し) writes the 22 runs of A6 with A != 2 (A = 2 is outside v2, G0):
  <run>                    the run of A6 (<a6>/<run>: calliope.in, nproc, ic/, case.json) with &reg_parameters
                           reg_on = T appended, exe bin/calliope_srmhd_v2e, test 'A6v2'; dt, nstep, out3d and c_h
                           are those of A6
  cases_1.txt, cases_2.txt the 14 runs with A = 0.1, 0.3 and the 8 runs with A = 1, by decreasing cost
  gate (as T5): dt <= min(dt_adv, dt_reg) and Delta the same in the active directions

Stage 1e (README, 段階 1e: cold A1 128³ の停止の切り分け) writes 3 cases from <a6v2>/cold_A1_N128_f1 (the run of 1c
that stopped at step 755, stage 3), in the order of the job (cases_1e.txt; the cases have 64 ranks and run one by
one):
  ii_a   nstep = 730; out3d at t_0, t_416 and the end t_730; its restart/ is the start of ii_b
  ii_b   nstep = 50, write_intvl_3D = dt/2 (out3d at every step), ic -> ../ii_a/restart (symlink; the job copies
         ic/* to restart/ when ii_b starts, after ii_a has ended)
  i_f2   dt = dt/2 (f = 2), nstep = 1664 (T_A/2)
  calliope.in is the source's with these keys set (set_value) and its first comment line replaced; nproc, ic/
  (ii_a, i_f2), exe (v2e) and case.json (test 'A6v2_1e', stage, case, role, f, dt, nstep, step0 = the step of f =
  1 at the start, t_end, record_steps = the steps of the expected out3d records, rerun_of = md5 of the source's
  calliope.in and ic/) are written.
  gates_1e.json: dt <= min(dt_adv, dt_reg), Delta the same in the active directions, the lines that differ from
  the source's calliope.in are the keys above and the comment line only, nproc as the source, md5 of ic/ equal to
  the source's (ii_a, i_f2), ic of ii_b a symlink to the restart of ii_a.

Gates (README):
  T2  the copy (srmhd_reg.RegMap('RJD')) runs the 20 steps without a stop, the initial frac (stage 1 of step 1) is
      in [0.1, 0.9] and nu > 0 somewhere at stage 1 of every step; dt <= min(dt_adv, dt_reg)
  T3  Delta is the same in the 3 directions; J of the analytic field has points above and below 0.5 (nonzero)
  T4  dt < dt_reg, Delta the same in the active directions and max J <= 0.25 at t = 0 (the filtered initial state)
  T5  dt <= min(dt_adv, dt_reg)
dt_reg = cfl_reg/(reg_C2 Delta K2max), K2max = sum_d max k_d^2 on the whole grid (Nyquist 0), as srmhd_reg.F90.
"""
import argparse
import hashlib
import json
import math
import os
import re
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'ref'))
import gen_a1a3 as GA         # noqa: E402
import gen_a6 as A6           # noqa: E402
import gen_ic as G            # noqa: E402
import srmhd_case as C        # noqa: E402
import srmhd_reg as RG        # noqa: E402
import srmhd_rhs3d as S3      # noqa: E402

RUNS = HERE.parent / 'runs'
ROOT = HERE.parents[2]                       # root of the Calliope tree (paths of cases.txt and of "exe")
EXE = dict(v1='bin/calliope_srmhd_v1', v2='bin/calliope_srmhd_v2',
           v1e='bin/calliope_srmhd_v1e', v2e='bin/calliope_srmhd_v2e')     # e: P3DFFT with FFTW_ESTIMATE (1b)
REG_C2, CFL_REG = 0.5, 2.0
CAND = 'RJD'

T1 = {'cp_hot_s1': 'a1a3/a3/cp_hot_s1_eta0.5/n1', 'cp_hot_s10_eta2': 'a3b/a3c/cp_hot_s10_eta2/n1',
      'flow_hot_3d': 'a1a3/a1/flow_hot_3d', 'a6_hot_A0.3_N32': 'a6:hot_A0.3_N32_f1'}
T1_NSTEP = {'a6_hot_A0.3_N32': 50}
T4 = {'a2_obl_cold_m0': 'a1a3/a2/obl_cold_m0/n1', 'a3_cp_cold_s100': 'a1a3/a3/cp_cold_s100_eta0.5/n1',
      'a4a_cold_N16': 'a4a5/a4a/cold_N16_f1', 'a5a_cold_a0.1': 'a4a5/a5a/cold_a0.1'}
T5_GROUPS = RG.GROUPS_STOP + RG.GROUPS_DONE

T2_GRIDS = {'g3d': (16, 16, 16), 'g2d': (16, 16, 2)}
T2_SPLITS = {'g3d': ('n1', 'n2', 'n2z', 'n4'), 'g2d': ('n1', 'n2')}
T2_DT, T2_NSTEP = 0.02, 20
T2_THETA = 1.0                 # A6 hot
T2_JUMP, T2_RADIUS = 1.2, 3.0  # ln rho + T2_JUMP inside the ball (cylinder in 2D) of radius T2_RADIUS Delta
T2_CENTER = 7.5                # between the points 7 and 8 (0-based) in each direction
T2_AV, T2_AB = 0.05, 0.05      # amplitudes of v and of dB/B0
T2_FRAC = (0.1, 0.9)

T3_GRID, T3_LX = (32, 16, 16), 2.0
T3_SPLITS = ('n1', 'n2', 'n2z', 'n4')
T4_JMAX = 0.25
# stage 1b: a4a cold_N16_f1 reaches J = 0.502 at stage 2 or 3 of its last step; hot_N32_f1 stays below 0.25
T4_1B = {'a2_obl_cold_m0': T4['a2_obl_cold_m0'], 'a3_cp_cold_s100': T4['a3_cp_cold_s100'],
         'a4a_hot_N32': 'a4a5/a4a/hot_N32_f1', 'a5a_cold_a0.1': T4['a5a_cold_a0.1']}

SPLIT = {'n1': (1, {}), 'n2': (2, {}), 'n2z': (2, {'dim1': 2}), 'n4': (4, {})}

# stage 1c: batch of a run of A6 by its amplitude A; A = 2 is not run (G0)
A6V2_BATCH = {1: (0.1, 0.3), 2: (1.0,)}
A6V2_COUNT = {1: 14, 2: 8}

# stage 1e: the run of 1c that stopped (step 755 of 3328), its T_A in steps, the steps of ii_a and of ii_b
A6V2_1E_SRC = 'cold_A1_N128_f1'
A6V2_1E_STEPS_TA = 1664
A6V2_1E_NA, A6V2_1E_NB = 730, 50


# ---------------------------------------------------------------- helpers

def reg_group(**kw):
    """The group &reg_parameters (reg_C2 and cfl_reg written out at their defaults)."""
    return C.render({'reg_parameters': dict(dict(reg_C2=REG_C2, cfl_reg=CFL_REG), **kw)})


def set_value(text, group, key, value):
    """text with the line 'key = ...' of &group replaced by 'key = value' (exactly one such line in the group)."""
    m = re.search(r'^&%s\s*$(.*?)^/\s*$' % re.escape(group), text, flags=re.M | re.S)
    assert m, 'no group &%s' % group
    body = m.group(1)
    pat = re.compile(r'^(\s*)%s\s*=.*$' % re.escape(key), flags=re.M)
    hits = pat.findall(body)
    assert len(hits) == 1, (group, key, len(hits))
    body = pat.sub(lambda mm: '%s%s = %s' % (mm.group(1), key, C.fmt(value)), body)
    return text[:m.start(1)] + body + text[m.end(1):]


def get_value(text, group, key):
    """The value of 'key = ...' in &group of a namelist text, as bool, int or float (d exponents), else str."""
    m = re.search(r'^&%s\s*$(.*?)^/\s*$' % re.escape(group), text, flags=re.M | re.S)
    assert m, 'no group &%s' % group
    hits = re.findall(r'^\s*%s\s*=\s*(\S+)\s*$' % re.escape(key), m.group(1), flags=re.M)
    assert len(hits) == 1, (group, key, len(hits))
    v = hits[0]
    if v in ('T', 'F', '.true.', '.false.'):
        return v in ('T', '.true.')
    if re.fullmatch(r'[+-]?\d+', v):
        return int(v)
    try:
        return float(v.replace('d', 'e').replace('D', 'e'))
    except ValueError:
        return v


def copy_case(src, dst, exe, nstep=None, reg=None, test=None):
    """dst from the run directory src: calliope.in (nstep set, &reg_parameters appended), nproc, ic/, case.json
    (nstep, test, reg); "exe" names the binary. Returns case.json of dst."""
    src, dst = Path(src), Path(dst)
    dst.mkdir(parents=True, exist_ok=True)
    text = (src / 'calliope.in').read_text()
    assert 'reg_parameters' not in text, src
    cj = json.loads((src / 'case.json').read_text())
    if nstep is not None:
        text = set_value(text, 'time_parameters', 'nstep', int(nstep))
        cj['nstep'] = int(nstep)
    if reg is not None:
        text = text + reg_group(**reg)
    (dst / 'calliope.in').write_text(text)
    shutil.copyfile(src / 'nproc', dst / 'nproc')
    if (dst / 'ic').exists():
        shutil.rmtree(dst / 'ic')
    shutil.copytree(src / 'ic', dst / 'ic')
    (dst / 'exe').write_text(EXE[exe] + '\n')
    cj.update(source=str(src), test=test, reg=reg, exe=EXE[exe])
    (dst / 'case.json').write_text(json.dumps(cj, indent=1))
    return cj


def reg_scales(g):
    """(Delta, K2max, dt_reg, equal) of srmhd_reg.F90: Delta of the first active direction (y, z, x), K2max =
    sum_d max k_d^2 (Nyquist 0), equal = Delta the same in all active directions."""
    m = S3.Map(g, 1.0)
    act = [L/n for L, n in ((g.Ly, g.nly), (g.Lz, g.nlz), (g.Lx, g.nlx)) if n > 2]
    dl = act[0]
    k2 = float(sum(np.max(np.abs(k)**2) for k in (m.kxd, m.kyd, m.kzd)))
    return dl, k2, CFL_REG/(REG_C2*dl*k2), all(abs(d - dl) <= 1e-12*dl for d in act)


def jump_J(m, lr):
    """J = max over the active neighbours of |ln rho_nb - ln rho| (axes of RegMap)."""
    J = np.zeros(lr.shape)
    for ax in m.axes:
        for s in (1, -1):
            J = np.maximum(J, np.abs(np.roll(lr, s, axis=ax) - lr))
    return J


def cost(path):
    """Grid points x steps x (67/34 with reg_on) of a case (the order of cases.txt)."""
    cj = json.loads((path / 'case.json').read_text())
    n = cj['grid'][0]*cj['grid'][1]*cj['grid'][2]
    reg = cj.get('reg') or {}
    if reg.get('reg_selftest'):
        return n
    return n*cj['nstep']*(67/34 if reg.get('reg_on') else 1.0)


# ---------------------------------------------------------------- T2: the ball of ln rho

class StatMap(RG.RegMap):
    """RegMap that keeps the statistics of stage 1 of every step (the rows of reg.dat)."""

    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self.stat_rows = []

    def step(self, p, tsc, dt, budget=True):
        self.want_stats = True
        r = super().step(p, tsc, dt, budget)
        self.stat_rows.append(self.last_stats)
        return r


def t2_state(g):
    """(lnD_k, S_k, B_k), the primitives and the scales of T2 on the grid g (axes x, z, y)."""
    sp = A6.speeds(T2_THETA, A6.SIGMA0)
    B0 = sp['B0']
    cz = 1.0 if g.nlz > 2 else 0.0
    i = np.arange(g.nlx).reshape(-1, 1, 1)
    k = np.arange(g.nlz).reshape(1, -1, 1)
    j = np.arange(g.nly).reshape(1, 1, -1)
    r2 = (i - T2_CENTER)**2 + (j - T2_CENTER)**2 + cz*(k - T2_CENTER)**2
    lnrho = np.where(r2 <= T2_RADIUS**2, T2_JUMP, 0.0)*np.ones(g.X.shape)
    X, Y, Z = g.X, g.Y, g.Z
    a, b = T2_AV, T2_AB*B0
    v = (a*np.sin(Y + cz*Z + 0.4), a*np.sin(cz*Z + X + 2.1), a*np.sin(X + Y + 0.6))
    B = (b*np.sin(Y + cz*Z + 1.0), b*np.sin(cz*Z + X + 0.3), B0 + b*np.sin(X + Y + 1.9))
    lk, sk, bk = G.state_from_prim(g, T2_THETA, np.exp(lnrho), v, B)
    sS = sp['h'] + B0**2
    return lk, sk, bk, dict(B0=B0, h=sp['h'], scales=[1.0, sS, math.sqrt(sS)], n_ball=int((r2 <= T2_RADIUS**2).sum()))


def t2_reference(g, lk, sk, bk):
    """The copy's run of T2 (StatMap RJD, no physical dissipation) and its gate values."""
    m = StatMap(g, T2_THETA, None, **RG.parse_cand(CAND))
    u0 = m.state(lk, sk, bk)
    gate = dict(stop=None)
    try:
        out = m.run(u0, T2_DT, T2_NSTEP, budget=True)
    except Exception as e:       # a stop of the copy fails the gate
        gate['stop'] = '%s: %s' % (type(e).__name__, str(e)[:300])
        return None, gate
    st = np.array(m.stat_rows)
    k_nu, k_fr = RG.STATS.index('nu_max'), RG.STATS.index('frac')
    gate.update(frac0=float(st[0, k_fr]), frac_min=float(st[:, k_fr].min()), frac_max=float(st[:, k_fr].max()),
                steps_nu_pos=int((st[:, k_nu] > 0).sum()), nu_max_min=float(st[:, k_nu].min()),
                nu_max_over_C2Delta=float(st[:, k_nu].max()/(REG_C2*m.Delta)), Delta=m.Delta)
    ref = dict(u=out['u'], cons=out['cons'], budget=out['budget'], stats=st, t=out['t'])
    return ref, gate


def gen_t2(out):
    gates, paths = {}, []
    for name, nl in T2_GRIDS.items():
        g = G.Grid(*nl)
        lk, sk, bk, info = t2_state(g)
        dl, k2, dtr, eq = reg_scales(g)
        ref, gate = t2_reference(g, lk, sk, bk)
        gate.update(dt=T2_DT, dt_adv=GA.dt_adv(g), dt_reg=dtr, Delta_equal=eq, n_ball=info['n_ball'])
        fails = []
        if gate['stop'] is not None:
            fails.append('copy stopped: %s' % gate['stop'])
        else:
            if not (T2_FRAC[0] <= gate['frac0'] <= T2_FRAC[1]):
                fails.append('initial frac %.4f outside %s' % (gate['frac0'], T2_FRAC))
            if gate['steps_nu_pos'] != T2_NSTEP:
                fails.append('nu > 0 in %d of %d steps' % (gate['steps_nu_pos'], T2_NSTEP))
        if not T2_DT <= min(gate['dt_adv'], dtr):
            fails.append('dt %.4g > min(dt_adv, dt_reg) = %.4g' % (T2_DT, min(gate['dt_adv'], dtr)))
        if not eq:
            fails.append('Delta differs between the active directions')
        gate['fails'] = fails
        gates[name] = gate
        if ref is not None:
            meta = dict(grid=list(nl), theta=T2_THETA, dt=T2_DT, nstep=T2_NSTEP, scales=info['scales'],
                        B0=info['B0'], cand=CAND, C2=REG_C2, cfl_reg=CFL_REG, Delta=dl, K2max=k2, dt_reg=dtr,
                        stats_names=list(RG.STATS))
            np.savez(out / 't2' / ('reference_%s.npz' % name), **ref)
            (out / 't2' / ('reference_%s.json' % name)).write_text(json.dumps(meta, indent=1))
        for sp in T2_SPLITS[name]:
            nproc, mpi = SPLIT[sp]
            d = out / 't2' / ('%s_%s' % (name, sp))
            header = ('v2 T2 %s %s: ln rho + %.1f in a ball of radius %.0f Delta, A6 hot, reg_on = T, dt = %g, %d '
                      'steps' % (name, sp, T2_JUMP, T2_RADIUS, T2_DT, T2_NSTEP))
            C.write_case(str(d), nproc=nproc, header=header, mpi=dict(dict(dim_decomp=2), **mpi),
                         box=dict(nlx=nl[0], nly=nl[1], nlz=nl[2]), time=dict(dt=T2_DT, nstep=T2_NSTEP),
                         phys=dict(theta=T2_THETA), sr_diag=dict(write_intvl_cons=0.0, budget=True),
                         ic=('restart', {}))
            with open(d / 'calliope.in', 'a') as f:
                f.write(reg_group(reg_on=True))
            G.write_restart(str(d / 'ic'), g, lk, sk, bk)
            (d / 'exe').write_text(EXE['v2'] + '\n')
            cj = dict(test='T2', case='%s_%s' % (name, sp), grid=list(nl), nproc=nproc, mpi=mpi, theta=T2_THETA,
                      dt=T2_DT, nstep=T2_NSTEP, scales=info['scales'], B0=info['B0'], dissipation=None,
                      reg=dict(reg_on=True, reg_C2=REG_C2, cfl_reg=CFL_REG), reference='reference_%s' % name,
                      exe=EXE['v2'])
            (d / 'case.json').write_text(json.dumps(cj, indent=1))
            paths.append(d)
    return gates, paths


# ---------------------------------------------------------------- T3: the selftest of the sensor

def t3_field(g):
    """ln rho of selftest (srmhd_reg.F90) on the real grid (axes x, z, y); 1-based i, j, k as the Fortran."""
    i = np.arange(1, g.nlx + 1).reshape(-1, 1, 1).astype(float)
    k = np.arange(1, g.nlz + 1).reshape(1, -1, 1).astype(float)
    j = np.arange(1, g.nly + 1).reshape(1, 1, -1).astype(float)
    X, Y, Z = g.X, g.Y, g.Z
    v = 0.3*np.sin(X + 0.3)*np.cos(2.0*Y + 1.1) + 0.2*np.sin(3.0*Z + 0.5)
    ic, jc, kc = 0.5*(g.nlx + 1), 0.5*(g.nly + 1), 0.5*(g.nlz + 1)
    r2 = (i - ic)**2 + (j - jc)**2 + (k - kc)**2
    v = v + np.where(r2 <= 20.25, 0.5 + 0.4*np.sin(X + 0.3), 0.0)
    edge = ((i <= 2) | (i >= g.nlx - 1)) & ((k <= 2) | (k >= g.nlz - 1))
    return v + np.where(edge, 1.5, 0.0)


def gen_t3(out):
    g = G.Grid(*T3_GRID, lx=T3_LX)
    dl, k2, dtr, eq = reg_scales(g)
    m = RG.RegMap(g, 1.0, None, **RG.parse_cand(CAND))
    J = jump_J(m, t3_field(g))
    nu = m.viscosity(dict(rho=np.exp(t3_field(g))))
    gate = dict(Delta=dl, Delta_equal=eq, n_J_above=int((J > 0.5).sum()), n_J_between=int(((J > 0) & (J < 0.5)).sum()),
                frac=float((nu > 0).mean()), J_max=float(J.max()))
    fails = []
    if not eq:
        fails.append('Delta differs between the directions')
    if gate['n_J_above'] == 0 or gate['n_J_between'] == 0:
        fails.append('J does not cross 0.5 (%d above, %d in (0, 0.5))' % (gate['n_J_above'], gate['n_J_between']))
    gate['fails'] = fails
    sp = A6.speeds(1.0, A6.SIGMA0)
    zero = np.zeros(g.X.shape)
    lk, sk, bk = G.state_from_prim(g, 1.0, np.ones(g.X.shape), (zero, zero, zero), (zero, zero, sp['B0'] + zero))
    paths = []
    for s in T3_SPLITS:
        nproc, mpi = SPLIT[s]
        d = out / 't3' / s
        C.write_case(str(d), nproc=nproc, header='v2 T3 %s: reg_selftest on 32x16x16, lx = 2' % s,
                     mpi=dict(dict(dim_decomp=2), **mpi), box=dict(lx=T3_LX, nlx=T3_GRID[0], nly=T3_GRID[1],
                                                                   nlz=T3_GRID[2]),
                     time=dict(dt=1e-3, nstep=1), phys=dict(theta=1.0), ic=('restart', {}))
        with open(d / 'calliope.in', 'a') as f:
            f.write(reg_group(reg_on=False, reg_selftest=True))
        G.write_restart(str(d / 'ic'), g, lk, sk, bk)
        (d / 'exe').write_text(EXE['v2'] + '\n')
        cj = dict(test='T3', case=s, grid=list(T3_GRID), lx=T3_LX, nproc=nproc, mpi=mpi, theta=1.0, dt=1e-3, nstep=1,
                  reg=dict(reg_on=False, reg_selftest=True, reg_C2=REG_C2, cfl_reg=CFL_REG), Delta=dl, exe=EXE['v2'])
        (d / 'case.json').write_text(json.dumps(cj, indent=1))
        paths.append(d)
    return gate, paths


# ---------------------------------------------------------------- T1, T4, T5: copies of existing cases

def source(src, a6, spec):
    return Path(a6) / spec[3:] if spec.startswith('a6:') else Path(src) / spec


def gen_t1(out, src, a6, stage='1'):
    paths, info = [], {}
    e = 'e' if stage == '1b' else ''
    for name, spec in T1.items():
        s = source(src, a6, spec)
        for var, exe in (('v1a', 'v1' + e), ('v1b', 'v1' + e), ('v2', 'v2' + e)):
            d = out / 't1' / name / var
            copy_case(s, d, exe, nstep=T1_NSTEP.get(name), test='T1')
            paths.append(d)
        info[name] = str(s)
    return info, paths


def gate_case(path):
    """dt, dt_adv, dt_reg, Delta_equal and the max J of the filtered initial state of a run directory."""
    cj = json.loads((path / 'case.json').read_text())
    g = G.Grid(*cj['grid'])
    dl, k2, dtr, eq = reg_scales(g)
    m = RG.RegMap(g, cj['theta'], None, **RG.parse_cand(CAND)) if eq else None   # J needs no dissipation
    r = dict(dt=cj['dt'], dt_adv=GA.dt_adv(g), dt_reg=dtr, Delta=dl, Delta_equal=eq)
    if m is not None:
        lk, sk, bk, _ = G.read_restart(str(path / 'ic'), g)
        p = m.prim(m.filter_state(np.asarray(m.state(lk, sk, bk), dtype=complex)))
        r['J_max'] = float(jump_J(m, np.log(p['rho'])).max())
        r['nu_max'] = float(m.viscosity(p).max())
    return r


class JMap(RG.RegMap):
    """RegMap that records, at every call of viscosity (once per stage with a sensor), the max of J and of nu, and
    the (step, stage) of the largest J; set istep and reset ist to 0 before each step."""

    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self.istep, self.ist, self.ncall = 0, 0, 0
        self.J_max, self.J_at, self.nu_max = 0.0, None, 0.0

    def viscosity(self, p):
        self.ist += 1
        self.ncall += 1
        j = float(jump_J(self, np.log(p['rho'])).max())
        if self.J_at is None or j > self.J_max:
            self.J_max, self.J_at = j, [self.istep, self.ist]
        nu = super().viscosity(p)
        self.nu_max = max(self.nu_max, float(nu.max()))
        return nu


def map_kw(text):
    """theta, dissip and the keyword arguments of Map (filters, rec_tol, rec_maxit) and s_abort from calliope.in."""
    ph, nm = 'physical_parameters', 'numerics_parameters'
    dissip = {k: get_value(text, ph, k) for k in ('nu', 'nu_h', 'nu_h_exp', 'eta', 'eta_h', 'eta_h_exp',
                                                 'lmd', 'lmd_h', 'lmd_h_exp')}
    kw = dict(filters=tuple(get_value(text, nm, k) for k in ('filter_lnD', 'filter_mom', 'filter_mag')),
              rec_tol=get_value(text, nm, 'rec_tol'), rec_maxit=get_value(text, nm, 'rec_maxit'),
              s_abort=get_value(text, nm, 's_abort'))
    return get_value(text, ph, 'theta'), dissip, kw


def gate_case_all(path):
    """gate_case with J and nu over every stage of every step: the copy JMap('RJD') runs case.json's nstep steps at
    its fixed dt from the filtered initial state, with the settings of calliope.in."""
    cj = json.loads((path / 'case.json').read_text())
    g = G.Grid(*cj['grid'])
    dl, k2, dtr, eq = reg_scales(g)
    r = dict(dt=cj['dt'], dt_adv=GA.dt_adv(g), dt_reg=dtr, Delta=dl, Delta_equal=eq, nstep=cj['nstep'])
    if not eq:
        return r
    text = (path / 'calliope.in').read_text()
    assert get_value(text, 'time_parameters', 'dt') == cj['dt'], path
    assert get_value(text, 'time_parameters', 'nstep') == cj['nstep'], path
    theta, dissip, kw = map_kw(text)
    m = JMap(g, theta, dissip, **kw, **RG.parse_cand(CAND))
    lk, sk, bk, _ = G.read_restart(str(path / 'ic'), g)
    u = m.filter_state(np.asarray(m.state(lk, sk, bk), dtype=complex))
    tsc, stop = 0.0, None
    for istep in range(1, cj['nstep'] + 1):
        m.istep, m.ist, m.stage = istep, 0, 0
        try:
            u, _ = m.step(m.prim(u), tsc, cj['dt'], budget=False)
        except Exception as e:       # a stop of the copy fails the gate
            stop = dict(step=istep, stage=m.stage, reason='%s: %s' % (type(e).__name__, str(e)[:300]))
            break
        tsc += cj['dt']
    r.update(J_max=m.J_max, J_at=m.J_at, nu_max=m.nu_max, n_calls=m.ncall, stop=stop)
    return r


def gen_t4(out, src, stage='1'):
    gates, paths = {}, []
    if stage == '1b':
        cases, exe, gate_of = T4_1B, 'v2e', gate_case_all
        variants = (('off', False), ('off2', False), ('on', True))
    else:
        cases, exe, gate_of = T4, 'v2', gate_case
        variants = (('on', True), ('off', False))
    for name, spec in cases.items():
        s = Path(src) / spec
        for var, on in variants:
            d = out / 't4' / name / var
            copy_case(s, d, exe, reg=dict(reg_on=on), test='T4')
            paths.append(d)
        gate = gate_of(out / 't4' / name / 'on')
        fails = []
        if not gate['dt'] < gate['dt_reg']:
            fails.append('dt %.6g >= dt_reg %.6g' % (gate['dt'], gate['dt_reg']))
        if not gate['Delta_equal']:
            fails.append('Delta differs between the active directions')
        elif gate.get('stop') is not None:
            fails.append('copy stopped: %s' % gate['stop'])
        elif stage == '1b' and gate['n_calls'] != 3*gate['nstep']:
            fails.append('%d calls of viscosity for %d steps' % (gate['n_calls'], gate['nstep']))
        elif not gate['J_max'] <= T4_JMAX:
            fails.append('max J %.4g > %g' % (gate['J_max'], T4_JMAX))
        gate.update(source=str(s), fails=fails)
        gates[name] = gate
    return gates, paths


def gen_t5(out, a6):
    gates, paths = {}, []
    for grp in T5_GROUPS:
        run = '%s_N32_f1' % grp
        d = out / 't5' / run
        copy_case(Path(a6) / run, d, 'v2', reg=dict(reg_on=True), test='T5')
        cj = json.loads((d / 'case.json').read_text())
        g = G.Grid(*cj['grid'])
        dl, k2, dtr, eq = reg_scales(g)
        gate = dict(dt=cj['dt'], dt_adv=GA.dt_adv(g), dt_reg=dtr, Delta_equal=eq, nstep=cj['nstep'])
        fails = []
        if not cj['dt'] <= min(gate['dt_adv'], dtr):
            fails.append('dt %.6g > min(dt_adv, dt_reg) %.6g' % (cj['dt'], min(gate['dt_adv'], dtr)))
        if not eq:
            fails.append('Delta differs between the active directions')
        gate['fails'] = fails
        gates[run] = gate
        paths.append(d)
    return gates, paths


def gen_1c(out, a6):
    """Stage 1c: the runs of A6 with A in A6V2_BATCH, with reg_on = T and exe v2e; (gates, {batch: paths})."""
    gates, batches = {}, {b: [] for b in A6V2_BATCH}
    for cf in sorted(Path(a6).glob('*/case.json')):
        src = cf.parent
        cj0 = json.loads(cf.read_text())
        b = [k for k, v in A6V2_BATCH.items() if cj0['A'] in v]
        if cj0.get('test') != 'A6' or not b:
            continue
        d = out / src.name
        copy_case(src, d, 'v2e', reg=dict(reg_on=True), test='A6v2')
        cj = json.loads((d / 'case.json').read_text())
        g = G.Grid(*cj['grid'])
        dl, k2, dtr, eq = reg_scales(g)
        gate = dict(batch=b[0], dt=cj['dt'], dt_adv=GA.dt_adv(g), dt_reg=dtr, Delta_equal=eq, nstep=cj['nstep'])
        fails = []
        if not cj['dt'] <= min(gate['dt_adv'], dtr):
            fails.append('dt %.6g > min(dt_adv, dt_reg) %.6g' % (cj['dt'], min(gate['dt_adv'], dtr)))
        if not eq:
            fails.append('Delta differs between the active directions')
        gate['fails'] = fails
        gates[src.name] = gate
        batches[b[0]].append(d)
    return gates, batches


def main_1c(out, a6):
    gates, batches = gen_1c(out, a6)
    fails = ['A6v2 %s: %s' % (k, f) for k, v in gates.items() for f in v['fails']]
    for b, n in A6V2_COUNT.items():
        if len(batches[b]) != n:
            fails.append('batch %d has %d runs of A6, not %d' % (b, len(batches[b]), n))
    (out / 'gates.json').write_text(json.dumps(dict(A6v2=gates, stage='1c', fails=fails), indent=1))
    for k, v in gates.items():
        print('A6v2 %-20s %s' % (k, json.dumps({kk: vv for kk, vv in v.items() if kk != 'fails'})))
    if fails:
        print('gate failures:\n  ' + '\n  '.join(fails))
        return 1
    for b, paths in batches.items():
        rel = [str(p.resolve().relative_to(ROOT)) for p in sorted(paths, key=lambda p: (-cost(p), str(p)))]
        (out / ('cases_%d.txt' % b)).write_text('\n'.join(rel) + '\n')
        print('%d cases -> %s' % (len(rel), out / ('cases_%d.txt' % b)))
    return 0


# ---------------------------------------------------------------- stage 1e: the stop of cold A1 at 128^3

def md5_of(path):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def md5_dir(d):
    """{name: md5} of the files of the directory d (symlinks followed)."""
    return {p.name: md5_of(p) for p in sorted(Path(d).iterdir()) if p.is_file()}


def changed_keys(a, b):
    """The (group, key) of the lines that differ between the namelist texts a and b, which must have the same
    number of lines; a differing comment line (starting with '!') gives ('!', ''), any other line (group, None)."""
    la, lb = a.splitlines(), b.splitlines()
    assert len(la) == len(lb), (len(la), len(lb))
    keys, group = set(), None
    for x, y in zip(la, lb):
        s = x.strip()
        if s.startswith('&'):
            group = s[1:]
        if x == y:
            if s == '/':
                group = None
            continue
        if s.startswith('!') and y.strip().startswith('!'):
            keys.add(('!', ''))
            continue
        mx = re.match(r'\s*(\w+)\s*=', x)
        my = re.match(r'\s*(\w+)\s*=', y)
        keys.add((group, mx.group(1) if mx and my and mx.group(1) == my.group(1) else None))
    return keys


def cases_1e(cj):
    """The 3 cases of stage 1e from case.json cj of the source: {name: dict(changes, f, step0, nstep, records,
    ic_link, role)}; records are the steps (of f) of the expected out3d records (README, 段階 1e)."""
    dt, nT = cj['dt'], A6V2_1E_STEPS_TA
    assert cj['f'] == 1 and abs(cj['T_A'] - nT*dt) <= 1e-12*cj['T_A'], (cj['f'], cj['T_A'], nT*dt)
    na, nb = A6V2_1E_NA, A6V2_1E_NB
    rec = [s for s in cj['record_steps'] if s <= na]
    return {
        'ii_a': dict(changes={('time_parameters', 'nstep'): na}, f=1, step0=0, nstep=na, records=rec + [na],
                     ic_link=None, role='(ii) first part: steps 1-%d, restart at t_%d' % (na, na)),
        'ii_b': dict(changes={('time_parameters', 'nstep'): nb,
                              ('diagnostics_parameters', 'write_intvl_3D'): 0.5*dt},
                     f=1, step0=na, nstep=nb, records=list(range(na + 1, na + nb + 1)), ic_link='../ii_a/restart',
                     role='(ii) second part: steps %d-%d from the restart of ii_a, out3d at every step'
                          % (na + 1, na + nb)),
        'i_f2': dict(changes={('time_parameters', 'dt'): dt/2, ('time_parameters', 'nstep'): nT},
                     f=2, step0=0, nstep=nT, records=[0, nT//2, nT], ic_link=None,
                     role='(i) f = 2 up to T_A/2'),
    }


def gen_1e(out, a6v2):
    """Stage 1e: the cases ii_a, ii_b and i_f2 from <a6v2>/cold_A1_N128_f1; (gates, paths in the order of the job)."""
    src = Path(a6v2) / A6V2_1E_SRC
    text0 = (src / 'calliope.in').read_text()
    cj0 = json.loads((src / 'case.json').read_text())
    assert cj0['test'] == 'A6v2' and cj0['exe'] == EXE['v2e'] and 'reg_parameters' in text0, src
    ic0 = md5_dir(src / 'ic')
    rerun_of = dict(run=str(src), calliope_in_md5=md5_of(src / 'calliope.in'), ic_md5=ic0)
    g = G.Grid(*cj0['grid'])
    dl, k2, dtr, eq = reg_scales(g)
    gates, paths = {}, []
    for name, c in cases_1e(cj0).items():
        d = out / name
        d.mkdir(parents=True)
        text = text0
        for (grp, key), v in c['changes'].items():
            text = set_value(text, grp, key, v)
        first = text.splitlines()[0]
        assert first.startswith('!'), first
        text = text.replace(first, '! A6v2 stage 1e %s from %s: %s' % (name, A6V2_1E_SRC, c['role']), 1)
        (d / 'calliope.in').write_text(text)
        shutil.copyfile(src / 'nproc', d / 'nproc')
        if c['ic_link']:
            os.symlink(c['ic_link'], d / 'ic')
        else:
            shutil.copytree(src / 'ic', d / 'ic')
        (d / 'exe').write_text(EXE['v2e'] + '\n')
        dt = get_value(text, 'time_parameters', 'dt')
        cj = dict(cj0)
        cj.update(test='A6v2_1e', stage='1e', case=name, role=c['role'], f=c['f'], dt=dt, nstep=c['nstep'],
                  step0=c['step0'], t_end=(c['step0'] + c['nstep'])*dt, record_steps=c['records'],
                  write_intvl_3D=get_value(text, 'diagnostics_parameters', 'write_intvl_3D'),
                  ic_link=c['ic_link'], source=str(src), rerun_of=rerun_of, exe=EXE['v2e'])
        (d / 'case.json').write_text(json.dumps(cj, indent=1))
        keys = changed_keys(text0, text)
        want = set(c['changes']) | {('!', '')}
        gate = dict(dt=dt, dt_adv=GA.dt_adv(g), dt_reg=dtr, Delta_equal=eq, nstep=c['nstep'],
                    changed=sorted('%s:%s' % k for k in keys))
        fails = []
        if not dt <= min(gate['dt_adv'], dtr):
            fails.append('dt %.6g > min(dt_adv, dt_reg) %.6g' % (dt, min(gate['dt_adv'], dtr)))
        if not eq:
            fails.append('Delta differs between the active directions')
        if keys != want:
            fails.append('calliope.in differs from the source in %s, not %s' % (sorted(map(str, keys)),
                                                                               sorted(map(str, want))))
        for (grp, key), v in c['changes'].items():
            if get_value(text, grp, key) != v:
                fails.append('%s:%s is %r, not %r' % (grp, key, get_value(text, grp, key), v))
        if (d / 'nproc').read_text() != (src / 'nproc').read_text():
            fails.append('nproc differs from the source')
        if c['ic_link']:
            gate['ic_link'] = os.readlink(d / 'ic')
            if gate['ic_link'] != c['ic_link'] or (d / 'ic').resolve() != (out / 'ii_a' / 'restart').resolve():
                fails.append('ic is not a symlink to the restart of ii_a')
        else:
            gate['ic_md5_equal'] = md5_dir(d / 'ic') == ic0
            if not gate['ic_md5_equal']:
                fails.append('md5 of ic/ differs from the source')
        gate['fails'] = fails
        gates[name] = gate
        paths.append(d)
    return gates, paths


def main_1e(out, a6v2):
    gates, paths = gen_1e(out, a6v2)
    fails = ['A6v2_1e %s: %s' % (k, f) for k, v in gates.items() for f in v['fails']]
    (out / 'gates_1e.json').write_text(json.dumps(dict(A6v2_1e=gates, stage='1e', fails=fails), indent=1))
    for k, v in gates.items():
        print('A6v2_1e %-5s %s' % (k, json.dumps({kk: vv for kk, vv in v.items() if kk != 'fails'})))
    if fails:
        print('gate failures:\n  ' + '\n  '.join(fails))
        return 1
    rel = [str(p.resolve().relative_to(ROOT)) for p in paths]
    (out / 'cases_1e.txt').write_text('\n'.join(rel) + '\n')
    print('%d cases -> %s' % (len(rel), out / 'cases_1e.txt'))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--stage', choices=('1', '1b', '1c', '1e'), default='1')
    ap.add_argument('--out', default=None, help='default runs/v2 (runs/v2_1b with --stage 1b, runs/a6_v2 with 1c, '
                                                'runs/a6_v2_1e with 1e)')
    ap.add_argument('--src', default=str(RUNS))
    ap.add_argument('--a6', default=str(RUNS / 'a6'))
    ap.add_argument('--a6v2', default=str(RUNS / 'a6_v2'), help='the runs of stage 1c (source of stage 1e)')
    a = ap.parse_args(argv)
    one_b = a.stage == '1b'
    out = Path(a.out or RUNS / {'1': 'v2', '1b': 'v2_1b', '1c': 'a6_v2', '1e': 'a6_v2_1e'}[a.stage]).resolve()
    if out.exists() and any(out.iterdir()):
        print('%s exists and is not empty; remove it first' % out)
        return 1
    if a.stage == '1c':
        out.mkdir(parents=True, exist_ok=True)
        return main_1c(out, a.a6)
    if a.stage == '1e':
        out.mkdir(parents=True, exist_ok=True)
        return main_1e(out, a.a6v2)
    tests = ('T1', 'T4') if one_b else ('T1', 'T2', 'T3', 'T4', 'T5')
    for t in tests:
        (out / t.lower()).mkdir(parents=True, exist_ok=True)
    gates, paths = {}, []
    t1_src, p = gen_t1(out, a.src, a.a6, a.stage)
    gates['T1'] = dict(sources=t1_src, fails=[])
    paths += p
    if not one_b:
        gates['T2'], p = gen_t2(out)
        paths += p
        gates['T3'], p = gen_t3(out)
        paths += p
    gates['T4'], p = gen_t4(out, a.src, a.stage)
    paths += p
    if not one_b:
        gates['T5'], p = gen_t5(out, a.a6)
        paths += p
    fails = []
    for t in ('T1', 'T3'):
        if t in gates:
            fails += ['%s: %s' % (t, f) for f in gates[t]['fails']]
    for t in ('T2', 'T4', 'T5'):
        if t in gates:
            fails += ['%s %s: %s' % (t, k, f) for k, v in gates[t].items() for f in v['fails']]
    if one_b:
        gates['stage'] = '1b'
    gates['fails'] = fails
    (out / 'gates.json').write_text(json.dumps(gates, indent=1))
    paths = sorted(paths, key=lambda p: (-cost(p), str(p)))
    for t in ('T2', 'T4', 'T5'):
        for k, v in gates.get(t, {}).items():
            print('%s %-22s %s' % (t, k, json.dumps({kk: vv for kk, vv in v.items() if kk not in ('fails', 'source')})))
    if 'T3' in gates:
        print('T3 %s' % json.dumps({k: v for k, v in gates['T3'].items() if k != 'fails'}))
    if fails:
        print('gate failures:\n  ' + '\n  '.join(fails))
        return 1
    rel = [str(p.resolve().relative_to(ROOT)) for p in paths]
    (out / 'cases.txt').write_text('\n'.join(rel) + '\n')
    print('%d cases -> %s' % (len(rel), out / 'cases.txt'))
    return 0


if __name__ == '__main__':
    sys.exit(main())
