#!/usr/bin/env python3
"""Inputs of A6 of SRMHD_COMP_ISOTH: decaying turbulence from transverse (Alfvenic) magnetic perturbations on a
strong guide field, with the measured dB_rms/B0 raised step by step. The criteria and the gates are in
tests/SRMHD_COMP_ISOTH/README.md (### A6 減衰乱流（TSUBAME）, written before the runs); analyze_a6.py applies them.
v1 has no forcing, so the turbulence decays; the Fortran is not changed.

    python3 gen_a6.py [--out DIR]     (default tests/SRMHD_COMP_ISOTH/runs/a6)
    python3 gen_a6.py --sigma0 S      (S = 1 or 100; default DIR tests/SRMHD_COMP_ISOTH/runs/a6_s<S>)

--sigma0 1 or 100 writes the sigma0 scan of v1 (README #### σ0 = 1、100（v1）): the runs of batch 1 only (A = 0.1, 0.3
and the f = 2 runs of A = 0.3) with B0 = sqrt(sigma0 h), the dt gate dt <= GATE_DT_SCAN dt_adv and only cases_1.txt;
everything else as for sigma0 = 10. Without --sigma0 (or with 10) the output is that of A6.

Initial condition: rho = 1, v = 0, B = B0 z + dB with B0 = sqrt(sigma0 h), sigma0 = 10. dB has dB_z = 0 and, for
k_perp != 0, the polarization z x k (the Alfven wave of the guide field; the modes with k_perp = 0 keep both
transverse components), so k.dB = 0. Its amplitude spectrum is k exp(-k^2/4) on 1 <= |k| <= 4 (that of
tests/MHD_COMP_ISOTH/stages/gen_stage4.solenoidal_k) shaped from white noise of default_rng(20261103) on 16^3
and embedded in the grid of the run, so that every N has the same modes (k_c >= 10 > 4). The factor of dB is set
so that rms|dB| = A B0, i.e. sqrt(col 13/col 12) of conservation.dat = A at t = 0. v = 0 splits dB into
counter-propagating Alfven waves; velocities and Mach numbers are measured, not set.

writes
  DIR/<state>_A<A>_N<N>_f<f>      state hot (Theta = 1) or cold (Theta = 0.01), A = 0.1, 0.3, 1, 2,
                                  N = 32, 64, 128 on 8, 32, 64 ranks at f = 1, and N = 64 at f = 2 for A = 0.3, 1;
                                  dt = T_A/(13 N f) (T_A = 2 pi/v_A), 26 N f steps (t_end = 2 T_A); out3d at
                                  t = 0, T_A/4, ..., 2 T_A (and the final state again); the hyperdissipation of the
                                  rule of A3c (cutoff.hyper_coeff, all fields, exponent 4).
  Each run: calliope.in, nproc, ic/, case.json.
  DIR/gates.json; DIR/cases_1.txt (batch 1: A = 0.1, 0.3 and the f = 2 runs of A = 0.3) and DIR/cases_2.txt
  (batch 2: A = 1, 2 and the f = 2 runs of A = 1), run directories relative to the root of the repository, by
  decreasing cost.
Stops with exit 1, after writing everything, if a gate fails (the runs must not be submitted then).
Needs tests/SRMHD_COMP_ISOTH/ref/srmhd_ref.py (mpmath), so it runs on the local machine.
"""
import argparse
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'ref'))
import cutoff as K            # noqa: E402
import gen_a1a3 as GA         # noqa: E402
import gen_a4a5 as G45        # noqa: E402
import gen_ic as G            # noqa: E402
import srmhd_ref as R         # noqa: E402
import srmhd_rhs3d as S3      # noqa: E402

STATES = (('hot', 1.0), ('cold', 0.01))     # (name, Theta)
SIGMA0 = 10.0
SCAN_SIGMA0 = (1.0, 100.0)                  # sigma0 scan of v1: batch 1 only, in runs/a6_s<sigma0>
AMPS = (0.1, 0.3, 1.0, 2.0)                 # target dB_rms/B0 ("1 超" is 2)
NS = (32, 64, 128)
NPROC = G45.NPROC_A5B                       # {32: 8, 64: 32, 128: 64}
F2 = ((64, 0.3), (64, 1.0))                 # (N, A) also run at dt/2, both states
BATCH1 = (0.1, 0.3)                         # the rest is batch 2
SEED = 20261103                             # TURB_SEED of tests/MHD_COMP_ISOTH/stages/gen_stage4.py
GRID0 = 16                                  # the modes are drawn on GRID0^3 (TURB_GRID of gen_stage4.py)
KP, KMIN, KMAX = 2.0, 1.0, 4.0
DIV = 13                                    # dt = T_A/(DIV N f)
NPER = 26                                   # nstep = NPER N f: t_end = 2 T_A
NREC = 8                                    # records every NPER N f/NREC steps: t = 0, T_A/4, ..., 2 T_A
DELTA = 0.05                                # write_intvl_3D = (NPER N/NREC + DELTA) T_A/(DIV N); see record_sim

# gates
TOL_AMP = 1e-12         # |sqrt(col 13/col 12) - A|/A
TOL_ZERO = 1e-12        # dB_z, k.dB, div B (cols 26, 27), |v|, |rho - 1| (recovery of the initial state)
GATE_DT = 0.5           # dt <= GATE_DT dt_adv
GATE_DT_SCAN = 0.7      # the same for the sigma0 scan (dt/dt_adv = 0.6527 at sigma0 = 1; the code needs dt <= dt_adv)


def transverse_db(g0, rng):
    """(dBx_k, dBy_k) on g0: white noise of rng in real space (x, then y), shaped by k exp(-k^2/kp^2) on
    kmin <= |k| <= kmax and projected on the polarization z x k (k_perp != 0); k_perp = 0 keeps both. Unit factor."""
    k2 = g0.kx**2 + g0.ky**2 + g0.kz**2
    kk = np.sqrt(k2)
    amp = np.where((kk >= KMIN) & (kk <= KMAX), kk*np.exp(-k2/KP**2), 0.0)
    bx, by = (g0.fft(rng.standard_normal(g0.X.shape))*amp for _ in range(2))
    kp2 = (g0.kx**2 + g0.ky**2)*np.ones(bx.shape)
    pos = kp2 > 0
    c = np.where(pos, (-g0.ky*bx + g0.kx*by)/np.where(pos, kp2, 1.0), 0.0)
    return np.where(pos, -g0.ky*c, bx), np.where(pos, g0.kx*c, by)


def embed(g0, f0, g):
    """gen_stage4.embed: the coefficients f0 of g0 at the same wavenumbers on the finer grid g."""
    f = np.zeros((g.nkx, g.nkz, g.nky), complex)
    f[np.ix_(g0.ikx % g.nkx, g0.ikz % g.nkz, g0.iky)] = f0
    return f


def base_field():
    """(dBx_k, dBy_k) on GRID0^3 with rms|dB| = 1 (real space of GRID0^3, which resolves |k| <= 4)."""
    g0 = G.Grid(GRID0, GRID0, GRID0)
    bk = transverse_db(g0, np.random.default_rng(SEED))
    rms = math.sqrt(float(np.mean(sum(g0.ifft(c)**2 for c in bk))))
    return g0, tuple(c/rms for c in bk)


def speeds(th, sig):
    h = R.enthalpy(th)
    a2, va2 = R.sound_speed2(th), R.alfven_speed2(sig)
    return dict(h=h, B0=math.sqrt(sig*h), a=math.sqrt(a2), v_A=math.sqrt(va2),
                c_f_perp=R.magnetosonic_speeds(th, sig, math.pi/2)[1], beta0=2*th/(sig*h),
                T_A=2*math.pi/math.sqrt(va2))


def record_sim(dt, n, intvl):
    """Steps at which the code writes out3d: t = 0, every step istep after which check_write_now (floor(tt/I) /=
    floor((tt + dt)/I), tt accumulated as advance.F90:221) is true, and the final state (calliope.F90:50-105)."""
    tt, out = 0.0, [0]
    for istep in range(1, n + 1):
        tt = tt + dt
        if math.floor(tt/intvl) != math.floor((tt + dt)/intvl):
            out.append(istep)
    return out + [n]


def setup(N, th, A, base, sigma0=SIGMA0):
    """Grid, map, initial state and info of one case."""
    g0, bk0 = base
    g = G.Grid(N, N, N)
    sp = speeds(th, sigma0)
    B0 = sp['B0']
    s = A*B0
    db = [g.ifft(embed(g0, s*c, g)) for c in bk0]
    B = (db[0], db[1], B0 + np.zeros(g.X.shape))
    zero = np.zeros(g.X.shape)
    lk, sk, bk = G.state_from_prim(g, th, np.ones(g.X.shape), (zero, zero, zero), B)
    ch = K.hyper_coeff(g)
    m = S3.Map(g, th, S3.hyper(ch))
    u0 = m.state(lk, sk, bk)
    sS = sp['h'] + B0**2                       # h W^2 + B0^2 at W = 1 (the scales of A5)
    info = dict(test='A6', theta=th, sigma0=sigma0, A=A, seed=SEED, grid0=GRID0, kp=KP, kmin=KMIN, kmax=KMAX,
                dB_factor=s, c_h=ch, k_c=K.kmax_of(g), scales=[1.0, sS, math.sqrt(sS)], **sp)
    return g, m, u0, info


def gates(g, m, u0, info, dt, n, intvl, keep, gate_dt=GATE_DT):
    """Gate values and failures of one case; the monitors at t = 0 go to info."""
    p = m.prim(u0)
    mo = m.monitors(p)
    A, B0 = info['A'], info['B0']
    amp = math.sqrt(mo['EdB']/mo['EBm'])
    k0 = (g.kx**2 + g.ky**2 + g.kz**2) > 0
    dbz = float(np.abs(u0[6][k0]).max())/(A*B0)
    kdb = float(np.abs(g.kx*u0[4] + g.ky*u0[5] + g.kz*u0[6]).max())/(A*B0*info['k_c'])
    vmax = float(np.sqrt((p['v']**2).sum(0)).max())
    drho = float(np.abs(p['rho'] - 1).max())
    rec = record_sim(dt, n, intvl)
    r = dict(dB_rel=abs(amp/A - 1), dBz=dbz, kdB=kdb, divb_rms=mo['divb_rms'], divb_max=mo['divb_max'],
             v_max=vmax, rho_dev=drho, lnD_max=float(np.abs(u0[0]).max()), S_max=float(np.abs(u0[1:4]).max()),
             dt_over_adv=dt/GA.dt_adv(g), records=sorted(set(rec)))
    fails = []
    if not r['dB_rel'] <= TOL_AMP:
        fails.append('dB_rms/B0 = %.17g' % amp)
    for k in ('dBz', 'kdB', 'divb_rms', 'divb_max', 'v_max', 'rho_dev'):
        if not r[k] <= TOL_ZERO:
            fails.append('%s = %.3g' % (k, r[k]))
    if not r['dt_over_adv'] <= gate_dt:
        fails.append('dt/dt_adv = %.4f' % r['dt_over_adv'])
    if r['records'] != keep:
        fails.append('records at %s, expected %s' % (r['records'], keep))
    v = g.Lx*g.Ly*g.Lz
    info.update(M0=mo['M'], E0=mo['E'], E_dB0=mo['EdB'], E_Bmean0=mo['EBm'],
                E_fluc0=mo['E'] - mo['M']*(1 + 3*info['theta']) - mo['EBm'],
                sigma_b0=mo['b2']/(info['h']*mo['rho']), beta_b0=2*info['theta']*mo['rho']/mo['b2'],
                dB_rms0=amp, volume=v)
    return r, fails


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out')
    ap.add_argument('--sigma0', type=float, default=SIGMA0)
    args = ap.parse_args()
    sig = args.sigma0
    scan = sig != SIGMA0
    if scan and sig not in SCAN_SIGMA0:
        sys.exit('--sigma0 must be %g or one of %s' % (SIGMA0, ', '.join('%g' % x for x in SCAN_SIGMA0)))
    out = Path(args.out or REPO / ('tests/SRMHD_COMP_ISOTH/runs/a6_s%g' % sig if scan
                                   else 'tests/SRMHD_COMP_ISOTH/runs/a6')).resolve()
    if out.exists() and any(out.iterdir()):
        sys.exit('%s exists and is not empty' % out)
    amps = BATCH1 if scan else AMPS
    gate_dt = GATE_DT_SCAN if scan else GATE_DT
    base = base_field()
    runs = [(N, A, 1) for A in amps for N in NS] + [(N, A, 2) for N, A in F2 if A in amps]
    jobs = {1: [], 2: []}
    recs = []
    for name, th in STATES:
        for N, A, f in runs:
            g, m, u0, info = setup(N, th, A, base, sig)
            TA = info['T_A']
            dt, n = TA/(DIV*N*f), NPER*N*f
            R0 = NPER*N//NREC
            assert NPER*N % NREC == 0
            intvl = (R0 + DELTA)*TA/(DIV*N)
            keep = [R0*f*j for j in range(NREC + 1)]
            case = '%s_A%g_N%d_f%d' % (name, A, N, f)
            path = out / case
            r, fails = gates(g, m, u0, info, dt, n, intvl, keep, gate_dt)
            info.update(case=case, state=name, N=N, f=f, t_end=n*dt, write_intvl_3D=intvl, record_steps=keep)
            cost = G45.write_sr(path, g, NPROC[N], dt, n, th, u0, info,
                                'A6 %s: decaying turbulence, dB_rms/B0 = %g, sigma0 = %g, dt = T_A/%d, %d steps, '
                                'out3d' % (case, A, sig, DIV*N*f, n), S3.hyper(info['c_h']),
                                diag=dict(write_intvl_3D=intvl))
            jobs[1 if A in BATCH1 else 2].append((cost, path))
            recs.append(dict(case=case, nstep=n, cost=cost, gate_fails=fails, **r))
            print('  %-20s dt %.6g (%.4f dt_adv) n %5d dB/B0 %.15f (rel %.1e) dBz %.1e k.dB %.1e divB %.1e/%.1e '
                  'v %.1e rho-1 %.1e beta_b %.4g sigma_b %.4g %s'
                  % (case, dt, r['dt_over_adv'], n, info['dB_rms0'], r['dB_rel'], r['dBz'], r['kdB'],
                     r['divb_rms'], r['divb_max'], r['v_max'], r['rho_dev'], info['beta_b0'], info['sigma_b0'],
                     '; '.join(fails)), flush=True)
    sp = {name: speeds(th, sig) for name, th in STATES}
    (out / 'gates.json').write_text(json.dumps(dict(speeds=sp, runs=recs), indent=1))
    for b in (1,) if scan else (1, 2):
        rr = sorted(jobs[b], key=lambda x: -x[0])
        (out / ('cases_%d.txt' % b)).write_text('\n'.join(os.path.relpath(p, REPO) for _, p in rr) + '\n')
        steps = sum(json.load(open(p / 'case.json'))['nstep'] for _, p in rr)
        print('batch %d: %d runs, %d steps, %.4g cell-steps' % (b, len(rr), steps, sum(c for c, _ in rr)))
    for name, s in sp.items():
        print('%s: %s' % (name, ' '.join('%s %.6g' % kv for kv in s.items())))
    nfail = sum(len(r['gate_fails']) for r in recs)
    print('gate failures: %d' % nfail)
    sys.exit(1 if nfail else 0)


if __name__ == '__main__':
    main()
