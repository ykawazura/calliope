#!/usr/bin/env python3
"""Check reduce_a6.py on a fabricated out3d (no Calliope run) against values computed without it.

    python3 test_reduce_a6.py WORK        (WORK: an empty or absent directory)

The run is hot_A0.3_N32 of gen_a6.py (Theta = 1, the initial condition u0 of gen_a6.setup). Its out3d holds three
states in the layout of the code (a zero record after each record, test_analyze_a4a5.write_out3d): chunk_1/out3d has
u0 at t = 0 and u1 at t = 1; the run directory has u1 at t = 1 again (the first record of the continuation), u2 at
t = 2 and u2 at t = 2 again (the final record). u1 and u2 have the magnetic field of u0 and
  rho = exp(0.2 sin(x + 2 y)),  v = s [v_c + v_s],  v_c = -0.05 sin(x + 2 y) (1, 2, 0) = grad(0.05 cos(x + 2 y)),
  v_s = (0.1 sin z, 0, 0.1 cos x)  (div v_s = 0),
with s = 1 (u1) and 2 (u2); their S and ln D are the FFT of the real fields without the 2/3 mask, so that the
recovery returns these v and rho to roundoff. ln rho is one Fourier mode, so that its spectral gradient, and n, are
exact to roundoff (with rho = 1 + 0.2 sin(x + 2 y), the modes of ln rho beyond the Nyquist mode of 32^3 give an
error of 7e-9 in n). Checked:
  records     t = 0, 1, 2 and two records dropped;
  u0          dB_rms/B0 from play (B_par and B_perp over |k|_inf >= 1) equals A = 0.3 (1e-12); vc = vs = 0; the
              (k_perp, k_par) sums of B_perp equal those of a complex FFT of the real fields over the full grid
              (1e-12 of the total); c_f of the cell of largest bound equals srmhd_ref.magnetosonic_speeds at
              sigma = B^2/(rho h) and 90 degrees (1e-12); n and o are 0 (rho is uniform);
  u1, u2      vc only in the layer |k|_inf = 2 and vs only in the layer 1, each equal to the mean square of v_c and
              v_s (1e-10); the sum of play lnrho is the mean of (ln rho)^2; rho_min, rho_max, divv_min = -0.25 s,
              Ms_max and gap_min against the analytic fields on the grid (1e-10); the 16 cells of smallest div v have
              div v = -0.25 s, n = (1, 2, 0)/sqrt 5, o = (1, 2, 0) and the analytic states at the cell and at the
              cell -/+ o, both through the array layout and from the physical coordinates of (ix, iy, iz) (where
              cos(x + 2 y) = 1); the 64 cells of largest bound hold the analytic states (both ways), their gap
              recomputed from the stored states equals top_gap, and they are sorted; for them, max |lambda| along
              x, y and z (srmhd_ref.char_speeds) is at most the bound (1 + 1e-12);
  all         nfail = 0; mon (M, E, EdB, v2) equal Map.monitors of the state (1e-12).
Exit code 0 only if every check passes. Needs srmhd_ref.py (mpmath), so it runs on the local machine.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'ref'))
import gen_a6 as G6              # noqa: E402
import gen_ic as G               # noqa: E402
import reduce_a6 as RA           # noqa: E402
import srmhd_ref as R            # noqa: E402
import srmhd_rhs3d as S3         # noqa: E402
import test_analyze_a4a5 as TA   # noqa: E402

TH, A, N = 1.0, 0.3, 32
FAILS = []


def check(name, ok, detail=''):
    print('  %-58s %s  %s' % (name, 'PASS' if ok else 'FAIL', detail), flush=True)
    if not ok:
        FAILS.append(name)


def fields(g, s):
    """Analytic rho, v, v_c, v_s and div v on the grid of g for the factor s."""
    ph = g.X + 2*g.Y
    rho = np.exp(0.2*np.sin(ph))
    vc = np.array([-0.05*np.sin(ph), -0.1*np.sin(ph), 0*ph])*s
    vs = np.array([0.1*np.sin(g.Z), 0*ph, 0.1*np.cos(g.X)])*s
    div = -0.25*np.cos(ph)*s
    return rho, vc + vs, vc, vs, div


def at_xyz(g, idx, s):
    """Analytic (rho, v) at the cells idx (k, 3) = (ix, iy, iz), from their physical coordinates (no array layout)."""
    i = idx % np.array([g.nlx, g.nly, g.nlz])
    x, y, z = g.x[i[:, 0]], g.y[i[:, 1]], g.z[i[:, 2]]
    ph = x + 2*y
    return np.column_stack([np.exp(0.2*np.sin(ph)), s*(-0.05*np.sin(ph) + 0.1*np.sin(z)), -s*0.1*np.sin(ph),
                            s*0.1*np.cos(x)])


def moving_state(g, u0, s):
    B = np.array([g.ifft(u0[n]) for n in (4, 5, 6)])
    rho, v, _, _, _ = fields(g, s)
    D, S = G.cons_from_prim(TH, rho, v, B)
    return np.array([g.fft(np.log(D))] + [g.fft(c) for c in S] + [u0[4], u0[5], u0[6]])


def full_spec(g, f):
    """sum of |F|^2 over round(sqrt(kx^2 + ky^2)) and |kz| with the complex FFT over the full grid."""
    F = np.fft.fftn(f)/g.ntot                               # axes (x, z, y)
    ix = np.rint(np.fft.fftfreq(g.nlx)*g.nlx).astype(int)
    iz = np.rint(np.fft.fftfreq(g.nlz)*g.nlz).astype(int)
    iy = np.rint(np.fft.fftfreq(g.nly)*g.nly).astype(int)
    kp = np.rint(np.sqrt(ix[:, None, None]**2 + iy[None, None, :]**2) + 0*iz[None, :, None]).astype(int)
    ka = np.abs(iz)[None, :, None] + 0*kp
    out = np.zeros((kp.max() + 1, ka.max() + 1))
    np.add.at(out, (kp.ravel(), ka.ravel()), (np.abs(F)**2).ravel())
    return out


def main():
    work = Path(sys.argv[1]).resolve()
    if work.exists() and any(work.iterdir()):
        sys.exit('%s exists and is not empty' % work)
    run = work / 'hot_A0.3_N32_f1'
    run.mkdir(parents=True)
    g, m, u0, info = G6.setup(N, TH, A, G6.base_field())
    (run / 'case.json').write_text(json.dumps(dict(grid=[N, N, N], theta=TH)))
    u1, u2 = moving_state(g, u0, 1.0), moving_state(g, u0, 2.0)
    TA.write_out3d(run / 'chunk_1' / 'out3d', [0.0, 1.0], [u0, u1])
    TA.write_out3d(run / 'out3d', [1.0, 2.0, 2.0], [u1, u2, u2])
    RA.reduce_run(run)
    r = dict(np.load(run / 'reduced_a6.npz'))
    P = list(r['PNAMES'])
    check('records t = 0, 1, 2, two dropped', list(r['t']) == [0.0, 1.0, 2.0] and int(r['n_dropped']) == 2,
          't %s dropped %d' % (list(r['t']), r['n_dropped']))
    check('nfail = 0', int(r['nfail'].sum()) == 0)
    B0 = info['B0']
    for j, u in enumerate((u0, u1, u2)):
        mo = m.monitors(m.prim(u))
        d = max(abs(r['mon'][j][list(r['MONS']).index(k)] - mo[k])/abs(mo[k]) for k in ('M', 'E', 'EdB', 'v2')
                if mo[k] != 0)
        check('record %d: mon against Map.monitors' % j, d <= 1e-12, '%.2e' % d)
    # u0
    play = r['play'][0]
    amp = math.sqrt(play[P.index('Bpar')][1:].sum() + play[P.index('Bperp')][1:].sum())/B0
    check('u0: dB_rms/B0 from play = A', abs(amp/A - 1) <= 1e-12, '%.17g' % amp)
    check('u0: vc = vs = 0', not np.any(play[P.index('vc')]) and not np.any(play[P.index('vs')]))
    sp = full_spec(g, g.ifft(u0[4])) + full_spec(g, g.ifft(u0[5]))
    ps = r['pspec'][0][P.index('Bperp')]
    n1, n2 = min(sp.shape[0], ps.shape[0]), min(sp.shape[1], ps.shape[1])
    d = max(np.abs(sp[:n1, :n2] - ps[:n1, :n2]).max(), np.abs(sp[n1:]).sum(), np.abs(ps[n1:]).sum(),
            np.abs(sp[:, n2:]).sum(), np.abs(ps[:, n2:]).sum())/sp.sum()
    check('u0: pspec B_perp against the full complex FFT', d <= 1e-12, '%.2e' % d)
    tp = r['top_prim'][0][0]
    h = 1 + 4*TH
    cf_ref = R.magnetosonic_speeds(TH, (tp[4:]**2).sum()/(tp[0]*h), math.pi/2)[1]
    gap = r['top_gap'][0][0]
    check('u0: c_f of the top cell = magnetosonic_speeds(90 deg)', abs((1 - gap)/cf_ref - 1) <= 1e-12,
          'c_f %.15f ref %.15f' % (1 - gap, cf_ref))
    check('u0: n = 0 and o = 0', not np.any(r['shk_n'][0]) and not np.any(r['shk_off'][0]))
    # u1, u2
    for j, s in ((1, 1.0), (2, 2.0)):
        rho, v, vc, vs, div = fields(g, s)
        play = r['play'][j]
        mc, ms = float(np.mean((vc**2).sum(0))), float(np.mean((vs**2).sum(0)))
        lc, ls = play[P.index('vc')], play[P.index('vs')]
        d = max(abs(lc[2]/mc - 1), abs(ls[1]/ms - 1), (lc.sum() - lc[2])/mc, (ls.sum() - ls[1])/ms)
        check('u%d: vc in layer 2, vs in layer 1, mean squares' % j, d <= 1e-10, '%.2e' % d)
        ml = float(np.mean(np.log(rho)**2))
        d = abs(play[P.index('lnrho')].sum()/ml - 1)
        check('u%d: sum of play lnrho = mean (ln rho)^2' % j, d <= 1e-10, '%.2e' % d)
        pt = dict(zip(r['PTS'], r['pt'][j]))
        vabs = np.sqrt((v**2).sum(0))
        Bg = np.array([g.ifft(u0[n]) for n in (4, 5, 6)])
        W = 1/np.sqrt(1 - vabs**2)
        a, cf = RA.fast_speed(TH, rho, v, Bg, W)
        ref = dict(rho_min=rho.min(), rho_max=rho.max(), divv_min=div.min(), Ms_max=(vabs/a).max(),
                   gap_min=((1 - vabs)*(1 - cf)/(1 + vabs*cf)).min())
        d = max(abs(pt[k]/ref[k] - 1) for k in ref)
        check('u%d: rho_min, rho_max, divv_min, Ms_max, gap_min' % j, d <= 1e-10 and abs(ref['divv_min'] + 0.25*s)
              <= 1e-12, '%.2e' % d)
        prim = np.concatenate([rho[None], v, Bg])

        def at(idx):
            return prim[:, idx[:, 0], idx[:, 2], idx[:, 1]].T
        si, off = r['shk_idx'][j], r['shk_off'][j]
        Nv = np.array([N, N, N])
        d = max(np.abs(r['shk_div'][j] + 0.25*s).max(),
                np.abs(r['shk_n'][j] - np.array([1, 2, 0])/math.sqrt(5)).max(),
                np.abs(r['shk_c'][j] - at(si)).max(), np.abs(r['shk_m'][j] - at((si - off) % Nv)).max(),
                np.abs(r['shk_p'][j] - at((si + off) % Nv)).max())
        check('u%d: 16 cells of smallest div v (div, n, states)' % j,
              d <= 1e-10 and np.all(off == np.array([1, 2, 0])), '%.2e, o %s' % (d, off[0]))
        d = max(np.abs(r['shk_c'][j][:, :4] - at_xyz(g, si, s)).max(),
                np.abs(r['shk_m'][j][:, :4] - at_xyz(g, si - off, s)).max(),
                np.abs(r['shk_p'][j][:, :4] - at_xyz(g, si + off, s)).max(),
                np.abs(np.cos(g.x[si[:, 0]] + 2*g.y[si[:, 1]]) - 1).max())
        check('u%d: the 16 cells and -/+ o in physical coordinates' % j, d <= 1e-10, '%.2e' % d)
        ti, tg = r['top_idx'][j], r['top_gap'][j]
        tp = r['top_prim'][j]
        tv = np.sqrt((tp[:, 1:4]**2).sum(1))
        _, tcf = RA.fast_speed(TH, tp[:, 0], tp[:, 1:4].T, tp[:, 4:7].T, 1/np.sqrt(1 - tv**2))
        d = max(np.abs(tp - at(ti)).max(), np.abs(tp[:, :4] - at_xyz(g, ti, s)).max(),
                np.abs(((1 - tv)*(1 - tcf)/(1 + tv*tcf))/tg - 1).max())
        check('u%d: 64 cells of largest bound (states, gap, order)' % j, d <= 1e-10 and np.all(np.diff(tg) >= 0)
              and abs(tg[0]/ref['gap_min'] - 1) <= 1e-10, '%.2e' % d)
        bound = 1 - tg
        worst = 0.0
        for ax in range(3):
            perm = [ax, (ax + 1) % 3, (ax + 2) % 3]
            Pd = np.array([tp[:, 0], *tp[:, 1:4][:, perm].T, *tp[:, 4:7][:, perm[1:]].T])
            lam = np.abs(np.real(R.char_speeds(TH, Pd, tp[:, 4 + ax]))).max(1)
            worst = max(worst, float((lam/bound).max()))
        check('u%d: max |lambda| along x, y, z <= bound' % j, worst <= 1 + 1e-12, 'max ratio %.15f' % worst)
    print('%d failures' % len(FAILS))
    sys.exit(1 if FAILS else 0)


if __name__ == '__main__':
    main()
