#!/usr/bin/env python3
"""Stop check of A6 (README, A6): run a case from its initial condition (RUN/ic) with the numpy map of the
code (srmhd_rhs3d.Map with the dt, the number of steps and the dissipation of RUN/case.json) and report the
first step and stage at which the map stops. The checks follow the order of advance.F90: check_state (a
non-finite value or |ln D| > s_abort in the real fields, before the recovery), then the recovery and the
closure (srmhd_rhs3d.MapError). Steps are numbered as the code prints them (1 = the step from t = 0).

With --cons, the rows of the run's conservation.dat (one per step, stage 1) are compared with the rows of the
map, column by column (relative difference |map - code|/|code|).

Usage: python3 check_stop_a6.py RUN [--s_abort 100] [--cons FILE] [--out FILE]
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gen_ic as G  # noqa: E402
import srmhd_rhs3d as S3  # noqa: E402

COLS = dict(E=7, rho_min=17, rho_max=18, D_min=19, D_max=20, W_max=21, v_max=22, nit_max=23)   # 0-based


class Stop(Exception):
    pass


class CheckedMap(S3.Map):
    """Map whose prim applies check_state first; self.stage counts the stages of the current step."""

    def __init__(self, *a, s_abort=100.0, **k):
        super().__init__(*a, **k)
        self.s_abort = float(s_abort)
        self.stage = 0

    def prim(self, u):
        self.stage += 1
        w = self.real(u)
        bad = ~np.all(np.isfinite(w), axis=0) | (np.abs(w[0]) > self.s_abort)
        if bad.any():
            idx = np.argwhere(bad)
            # real arrays are (nlx, nlz, nly); the code prints (ix, iy, iz) from 1
            pts = [(int(i[0]) + 1, int(i[2]) + 1, int(i[1]) + 1, float(w[0][tuple(i)])) for i in idx[:20]]
            raise Stop('check_state: %d points; (ix, iy, iz, lnD) = %s' % (len(idx), pts))
        return super().prim(u)


def run_map(run, s_abort):
    cj = json.load(open(run / 'case.json'))
    g = G.Grid(*cj['grid'])
    m = CheckedMap(g, cj['theta'], S3.hyper(cj['c_h']), s_abort=s_abort)
    lk, sk, bk, tt = G.read_restart(str(run / 'ic'), g)
    u = m.filter_state(np.asarray(m.state(lk, sk, bk), dtype=complex))
    dt, n = cj['dt'], cj['nstep']
    rows, stop, M0, tsc = [], None, None, 0.0
    for istep in range(n + 1):
        m.stage = 0
        try:
            p = m.prim(u)
            mo = m.monitors(p)
            M0 = mo['M'] if M0 is None else M0
            rows.append(m.cons_row(tt, dt, mo, M0))
            if istep == n:
                break
            u, _ = m.step(p, tsc, dt, budget=False)
        except (Stop, S3.MapError) as e:
            stop = dict(step=istep + 1, stage=m.stage, t=tt, reason=str(e))
            break
        tt, tsc = tt + dt, tsc + dt
    return cj, np.array(rows), stop


def compare(rows, code):
    nr = min(len(rows), len(code))
    out = dict(rows_map=len(rows), rows_code=len(code), t_mismatch=float(np.abs(rows[:nr, 0] - code[:nr, 0]).max()))
    for name, c in COLS.items():
        rel = np.abs(rows[:nr, c] - code[:nr, c])/np.maximum(np.abs(code[:nr, c]), 1e-300)
        out[name] = dict(max_rel=float(rel.max()), step_of_max=int(rel.argmax()) + 1, rel_last=float(rel[-1]),
                         map_last=float(rows[nr - 1, c]), code_last=float(code[nr - 1, c]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('run')
    ap.add_argument('--s_abort', type=float, default=100.0)
    ap.add_argument('--cons')
    ap.add_argument('--out')
    args = ap.parse_args()
    run = Path(args.run)
    cj, rows, stop = run_map(run, args.s_abort)
    res = dict(case=cj['case'], dt=cj['dt'], nstep=cj['nstep'], s_abort=args.s_abort, stop=stop,
               steps_done=len(rows) - 1 if stop is None else stop['step'] - 1)
    if args.cons:
        res['compare'] = compare(rows, G.read_table(args.cons))
    print(json.dumps(res, indent=1))
    if args.out:
        Path(args.out).write_text(json.dumps(res, indent=1))
        np.save(Path(args.out).with_suffix('.npy'), rows)


if __name__ == '__main__':
    main()
