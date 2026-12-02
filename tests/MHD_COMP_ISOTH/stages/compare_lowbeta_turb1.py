#!/usr/bin/env python3
"""Compare the GPU low-beta run beta0 = 2 (Gallope) with the CPU run turb1 of Stage 15 (Calliope s13d).

    python3 compare_lowbeta_turb1.py ic DIR_A DIR_B
    python3 compare_lowbeta_turb1.py compare ROOT [--json summary.json]

The beta0 = 2 cases of gen_lowbeta.py (runs/lowbeta_20261202/turb/b2_N{64,128}) call
gen_stage4.turb_fields(g, cs, dB=cs) with cs = 1, which is turb1 (TURB_PROBS['turb1'] = (1, 1)), and
use the defaults of Stage 15 ES (C_shock = 2, C_eta = 0, ES-SVV) with reset_method = 'track' to
t = 2 pi. Their calliope.in differ from Stage 15 pre/turb1_N64_ES and b/turb1_N128_ES only in the
initial dt, nstep, the output intervals and svv_mass = T written out (its default).
The rule 'track' keeps dt until the limit forces a change, so the dt histories differ, and the
two runs are two trajectories, not one solution computed twice. The agreement of Gallope with
Calliope s13d for the same input is the separate check of the Gallope validation (GV).

ic: max |a - b| / max |b| for each ic/*.dat (complex128 Fourier coefficients) of two cases.

compare reads ROOT/{cpu,gpu}/N{64,128}/{conservation,cfl}.dat. Fixed before the data were read:
  e = (E - E_eq)/E_fluc0 with V = (2 pi)^3, E_eq = V (B0^2/2 - cs^2), E_fluc0 = cs^2 V, cs = B0 = 1
  (the definition of Low_beta/plot_lowbeta.py and of Section 6.2 of the paper; e(0) = 1 is checked).
  The CPU rows (one per step) are interpolated linearly to the GPU samples (every tau0/100) with
  t <= the earlier of the two last records. Reported: max_t |de| and its t/tau0, |de| at the last
  common sample, max_t |d rho_min|/rho_min(CPU), e at each run's own last record and their
  difference, set against |e64 - e128| of each code at its last record; dt at the start and the
  end and the number of steps from cfl.dat. The interpolation error is bounded by the same
  interpolation from every second CPU row (error ~ h^2, so the bound is 1/4 of that miss).
The comparison is descriptive: there is no pass or fail.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from analyze_stage1 import load

CS = B0 = 1.0
TAU0 = math.pi / CS
VOLUME = (2 * math.pi)**3
SIZES = (64, 128)
CODES = ('cpu', 'gpu')


def compare_ic(dir_a, dir_b):
    out = {}
    for fa in sorted(Path(dir_a).glob('*.dat')):
        if fa.name == 'time.dat':
            continue
        a = np.fromfile(fa, dtype=np.complex128)
        b = np.fromfile(Path(dir_b) / fa.name, dtype=np.complex128)
        if a.shape != b.shape:
            raise ValueError('shape differs: %s' % fa.name)
        scale = float(np.max(np.abs(b)))
        diff = float(np.max(np.abs(a - b)))
        out[fa.stem] = dict(max_abs_diff=diff, max_abs=scale,
                            relative=diff / scale if scale > 0 else diff,
                            bitwise=bool(np.array_equal(a, b)))
    if not out:
        raise ValueError('no ic/*.dat in %s' % dir_a)
    return out


def table(path, min_columns):
    a = load(str(path))
    if a is None or a.shape[1] < min_columns:
        raise ValueError('missing or short table: %s' % path)
    if not np.all(np.isfinite(a)):
        raise ValueError('non-finite values: %s' % path)
    if np.any(np.diff(a[:, 0]) < 0):
        raise ValueError('time decreases: %s' % path)
    return a[np.r_[np.diff(a[:, 0]) > 0, True]]


def normalized_energy(cons):
    """e and rho_min of conservation.dat (columns 1:t, 3:M, 10:E_int, 11:E, 12:rho_min)."""
    mass0, internal0 = float(cons[0, 2]), float(cons[0, 9])
    if not math.isclose(internal0, -CS * CS * mass0, rel_tol=1e-11):
        raise ValueError('initial internal energy is not -cs^2 M0')
    e = (cons[:, 10] - VOLUME * (B0 * B0 / 2 - CS * CS)) / (CS * CS * VOLUME)
    if not math.isclose(float(e[0]), 1.0, rel_tol=1e-10):
        raise ValueError('e(0) = %.17g, not 1' % e[0])
    return e


def interp_error_bound(t, y):
    """1/4 of the miss of a linear interpolation from every second row (h -> 2h)."""
    if len(t) < 5:
        return float('nan')
    return float(np.max(np.abs(np.interp(t[1:-1:2], t[0::2], y[0::2]) - y[1:-1:2]))) / 4


def compare_pair(cpu_cons, gpu_cons, cpu_cfl, gpu_cfl):
    e_c, e_g = normalized_energy(cpu_cons), normalized_energy(gpu_cons)
    t_c, t_g = cpu_cons[:, 0], gpu_cons[:, 0]
    t_last = min(t_c[-1], t_g[-1])
    m = t_g <= t_last
    tg = t_g[m]
    de = e_g[m] - np.interp(tg, t_c, e_c)
    rho_c = np.interp(tg, t_c, cpu_cons[:, 11])
    drho = (gpu_cons[m, 11] - rho_c) / rho_c
    i = int(np.argmax(np.abs(de)))
    j = int(np.argmax(np.abs(drho)))

    def dt_info(cfl):
        return dict(dt_initial=float(cfl[0, 1]), dt_last=float(cfl[-1, 1]), steps=int(len(cfl)),
                    t_last_row=float(cfl[-1, 0]))

    return dict(
        samples=int(m.sum()), t_last_common_over_tau0=float(tg[-1] / TAU0),
        max_abs_de=float(np.abs(de[i])), t_max_abs_de_over_tau0=float(tg[i] / TAU0),
        abs_de_last_common=float(abs(de[-1])), e_cpu_last_common=float(np.interp(tg[-1], t_c, e_c)),
        max_rel_drho_min=float(abs(drho[j])), t_max_rel_drho_min_over_tau0=float(tg[j] / TAU0),
        interp_error_bound_e=interp_error_bound(t_c, e_c),
        interp_error_bound_rho_min_rel=interp_error_bound(t_c, cpu_cons[:, 11]) / float(np.min(cpu_cons[:, 11])),
        last_record=dict(cpu=dict(t_over_tau0=float(t_c[-1] / TAU0), e=float(e_c[-1])),
                         gpu=dict(t_over_tau0=float(t_g[-1] / TAU0), e=float(e_g[-1])),
                         abs_de=float(abs(e_g[-1] - e_c[-1]))),
        dt=dict(cpu=dt_info(cpu_cfl), gpu=dt_info(gpu_cfl)))


def compare(root):
    root = Path(root)
    data = {(c, n): (table(root / c / ('N%d' % n) / 'conservation.dat', 20),
                     table(root / c / ('N%d' % n) / 'cfl.dat', 17))
            for c in CODES for n in SIZES}
    out = dict(definition=__doc__.split('compare reads')[1].strip(),
               sources=dict(cpu='Calliope s13d, Turb3D/stage15/pre/turb1_N64_ES and stage15/b/turb1_N128_ES',
                            gpu='Gallope, runs/lowbeta_20261202/turb/b2_N64 and b2_N128'),
               cases={})
    for n in SIZES:
        out['cases']['N%d' % n] = compare_pair(data['cpu', n][0], data['gpu', n][0],
                                               data['cpu', n][1], data['gpu', n][1])
    for c in CODES:
        e64 = normalized_energy(data[c, 64][0])[-1]
        e128 = normalized_energy(data[c, 128][0])[-1]
        out['resolution_%s' % c] = dict(e64=float(e64), e128=float(e128), abs_diff=float(abs(e64 - e128)),
                                        relative_to_128=float(abs(e64 - e128) / abs(e128)))
    for n in SIZES:
        r = out['cases']['N%d' % n]
        r['ratio_max_abs_de_to_gpu_resolution_diff'] = r['max_abs_de'] / out['resolution_gpu']['abs_diff']
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('ic')
    p.add_argument('dir_a')
    p.add_argument('dir_b')
    p.add_argument('--json')
    p = sub.add_parser('compare')
    p.add_argument('root')
    p.add_argument('--json')
    args = ap.parse_args()
    result = compare_ic(args.dir_a, args.dir_b) if args.cmd == 'ic' else compare(args.root)
    text = json.dumps(result, indent=1)
    if args.json:
        Path(args.json).write_text(text + '\n')
    print(text)


if __name__ == '__main__':
    main()
