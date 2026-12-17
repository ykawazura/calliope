#!/usr/bin/env python3
"""Checks of srmhd_reg (the regularization candidates of stage 0 on the numpy copy of the map).

1. v1: RegMap without sensor and floor, and with sensor R at C1 = 0 (nu = 0), gives the right-hand side and the
   step of srmhd_rhs3d.Map bit for bit.
2. <f>: RegMap.smooth equals a loop copy of get_zeta/pass_1d (shock_viscosity.F90, shock_nmax = shock_nsmooth =
   1: copy to a halo array, then f_j <- max(f_{j-1}, f_j, f_{j+1}) and f_j <- 0.5 (f_j + 0.5 (f_{j-1} + f_{j+1}))
   along y, z, x) bit for bit, and keeps a uniform field; the viscosities of R and RJ equal loop copies of the
   README formulas to 1e-15 of C2 Delta and lie in [0, C2 Delta].
3. A uniform state: every candidate adds exactly 0.
4. Constant nu (sensor const): the terms equal -nu k_d^2 S_k, -nu (k_d^2 B_k - k_d (k_d.B_k)), -nu k_d^2 lnD_k
   (form L) mode by mode to 1e-13 of the largest coefficient, and nu lap(D)/D of the exact D (form D) to 1e-13.
5. A CP Alfven wave (hot, sigma0 = 1, eta = 1e-3, k = 1 on (32, 2, 2)) under constant nu: the amplitudes of
   B_perp and S_perp at k = 1, divided by those of the ideal run, decay as exp(-nu k^2 t) to 1e-5 of the rate,
   and eps_reg < 0.
6. Identities (README Q3, single tests) for every name that 0b can run.
   The 10 floorless candidates of jobs('0b1') on a compressive 16^3 state (checked to have nu > 0 somewhere): the
   k = 0 coefficients of the S and B terms are 0, k.(B term) is 0 to 1e-13 of max|k||B term|, int D R_lnD dV of
   form D is 0 to 1e-13 of int |D R_lnD| dV.
   The 22 names of jobs('0b2') with the 10 as cands (any 2 of them chosen in 0b1 are among these) on a state with
   cells of rho < 1e-4: a floor alone has S and B terms 0 and the ln D term F(src); a floor with a candidate has
   the S and B terms of the candidate alone bit for bit and the ln D term of the candidate plus F(src) to 1e-13.
7. Floor: only ln D changes; the source is ln(rho_f/rho)/Delta in the cells with rho < rho_f and 0 elsewhere;
   floor_n and floor_M = int D src dV agree.
8. Names and jobs: parse_cand of the README names; 01, 01r, 0b1, 0b2, 0b3 give 16, 10, 80, 48, 16 jobs; 0a gives
   39 jobs (fabricated 01); the output files of all jobs are distinct and save appends .json and .npz to the name.
9. Runner (if runs/a6/cold_A1_N32_f1 exists): run_case without candidate equals check_stop_a6.run_map (rows bit
   for bit, same stop step and stage); 5 steps of R4-0.5L+F1e-3 give finite rows and statistics; run_pool (the path of
   batch: spawn pool, _job, save, log) runs v1 and R4-0.5L for 3 steps in 2 processes, writes the 4 files and the
   log lines, the v1 rows equal the first 4 rows of run_map bit for bit, and _job skips a job whose .json exists.
10. Budget of v2 (README v2: 入力と出力), RJD on the state of 6: at one stage, the entries of stage_budget other than
   dM/dt_N and eps_N equal those of Map.stage_budget with the v1 right-hand side bit for bit, eps_N - eps_reg equals
   eps_N of v1 to 1e-12 and dM/dt_N - dM/dt_reg equals dM/dt_N of v1 to 1e-13 of int |D R_lnD| dV, dM/dt_reg is 0
   to 1e-13 of the same (form D), and eps_reg of the statistics equals that of stage_budget bit for bit; over one
   step, the entries 9-10 are the B_RK sums of the 3 stages and budget_row has 22 columns, the first 20 those of
   Map.budget_row; a run of 2 steps gives 2 rows of 22 columns; RegMap without candidate gives the 20 columns of
   Map.run bit for bit.
Exit status 0 if all pass.
"""
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'ref'))
import check_stop_a6 as CS    # noqa: E402
import gen_ic as G            # noqa: E402
import srmhd_ref as R         # noqa: E402
import srmhd_reg as RG        # noqa: E402
import srmhd_rhs3d as S3      # noqa: E402

RUNS = HERE.parent / 'runs'
results = []


def check(name, value, tol):
    ok = bool(value <= tol)
    results.append(ok)
    print('%-4s %-60s %.3e (tol %.0e)' % ('OK' if ok else 'FAIL', name, value, tol))


def rel(a, b):
    return float(np.max(np.abs(a - b)))/max(float(np.max(np.abs(b))), 1e-300)


def compressive(g, theta=0.01, B0=3.0, amp=0.3, seed=1, lnrho=0.25):
    """A smooth state with div v != 0, a density contrast and a transverse field."""
    rng = np.random.default_rng(seed)
    X, Y, Z = g.X, g.Y, g.Z

    def field():
        f = 0*X
        for _ in range(4):
            k = rng.integers(-2, 3, 3)
            f = f + rng.normal()*np.cos(k[0]*X + k[1]*Y + k[2]*Z + rng.uniform(0, 2*np.pi))
        return f
    rho = np.exp(lnrho*field())
    v = tuple(amp*field()/4 for _ in range(3))
    B = (0.2*field(), 0.2*field(), B0 + 0.2*field())
    return theta, G.state_from_prim(g, theta, rho, v, B)


def make_map(g, theta, cand=None, **kw):
    a = RG.parse_cand(cand)
    a.update(kw)
    return RG.RegMap(g, theta, **a)


# ---------------------------------------------------------------- 1. v1 bit for bit

def test_v1():
    g = G.Grid(16, 16, 16)
    th, (lk, sk, bk) = compressive(g)
    ref = S3.Map(g, th, S3.hyper(1e3))
    u = ref.filter_state(np.asarray(ref.state(lk, sk, bk), dtype=complex))
    p = ref.prim(u)
    r0 = ref.rhs(p)['exp']
    u0, _ = ref.step(p, 0.0, 0.01, budget=True)
    for name, kw in (('no sensor, no floor', {}), ('sensor R, C1 = 0', dict(sensor='R', C1=0.0))):
        m = RG.RegMap(g, th, S3.hyper(1e3), **kw)
        pm = m.prim(u)
        d1 = float(np.max(np.abs(m.rhs(pm)['exp'] - r0)))
        u1, _ = m.step(pm, 0.0, 0.01, budget=True)
        check('v1: rhs = Map.rhs (%s), max diff' % name, d1, 0.0)
        check('v1: step = Map.step (%s), max diff' % name, float(np.max(np.abs(u1 - u0))), 0.0)


# ---------------------------------------------------------------- 2. <f> and the sensors

def pass_ref(f, axes):
    """Loop copy of get_zeta/pass_1d: Jacobi passes (the halo copy g), max then [1, 2, 1]/4."""
    f = f.copy()
    for op in ('m', 's'):
        for ax in axes:
            gg = f.copy()
            n = f.shape[ax]
            out = np.empty_like(f)
            for idx in np.ndindex(*f.shape):
                lo, hi = list(idx), list(idx)
                lo[ax], hi[ax] = (idx[ax] - 1) % n, (idx[ax] + 1) % n
                a, c, b = gg[tuple(lo)], gg[idx], gg[tuple(hi)]
                out[idx] = max(a, c, b) if op == 'm' else 0.5*(c + 0.5*(a + b))
            f = out
    return f


def test_sensors():
    g = G.Grid(8, 6, 4)          # Delta differs between the directions: smooth only (RegMap is not built here)
    rng = np.random.default_rng(3)
    f = np.maximum(0.0, rng.normal(size=(g.nlx, g.nlz, g.nly)))
    g16 = G.Grid(16, 16, 16)
    m = make_map(g16, 0.01, 'R4-0.5D')
    m.axes = [2, 1, 0]
    check('<f> = loop copy of pass_1d on (8, 4, 6), max diff', float(np.max(np.abs(m.smooth(f) - pass_ref(f, [2, 1, 0])))),
          0.0)
    one = np.full(f.shape, 0.37)
    check('<f> keeps a uniform field, max diff', float(np.max(np.abs(m.smooth(one) - one))), 0.0)
    # viscosities on a compressive state
    th, (lk, sk, bk) = compressive(g16, amp=0.6, seed=5)
    Dl = 2*np.pi/16
    for cand in ('R4-0.5D', 'R1-0.25L', 'RJD'):
        m = make_map(g16, th, cand)
        u = m.filter_state(np.asarray(m.state(lk, sk, bk), dtype=complex))
        p = m.prim(u)
        nu = m.viscosity(p)
        if m.sensor == 'R':
            F, Fi = g16.fft, g16.ifft
            div = sum(Fi(1j*k*F(p['v'][d])*g16.mask) for d, k in enumerate((m.kxd, m.kyd, m.kzd)))
            zeta = np.maximum(0.0, -div)
            ref = np.minimum(m.C2*Dl, m.C1*Dl*Dl*pass_ref(zeta, [2, 1, 0]))
            off = zeta == 0
        else:
            lr = np.log(p['rho'])
            J = np.zeros(lr.shape)
            for idx in np.ndindex(*lr.shape):
                for ax in range(3):
                    for s in (-1, 1):
                        nb = list(idx)
                        nb[ax] = (idx[ax] + s) % lr.shape[ax]
                        J[idx] = max(J[idx], abs(lr[tuple(nb)] - lr[idx]))
            phi = np.minimum(1.0, np.maximum(0.0, 2*J - 1))
            ref = m.C2*Dl*pass_ref(phi, [2, 1, 0])
            off = J <= 0.5
        check('%s: nu = loop copy, max diff/(C2 Delta)' % cand, float(np.max(np.abs(nu - ref)))/(m.C2*Dl), 1e-15)
        check('%s: 0 <= nu <= C2 Delta, excess/(C2 Delta)' % cand,
              max(0.0, float(nu.max()) - m.C2*Dl, -float(nu.min()))/(m.C2*Dl), 0.0)
        print('     %s: max nu/Delta %.4f, frac(nu > 0) %.3f, cells off before <> %d of %d'
              % (cand, nu.max()/Dl, np.count_nonzero(nu > 0)/nu.size, int(off.sum()), off.size))


# ---------------------------------------------------------------- 3. uniform state

def test_uniform():
    g = G.Grid(16, 16, 16)
    th = 0.01
    shp = (g.nlx, g.nlz, g.nly)
    lk, sk, bk = G.state_from_prim(g, th, np.full(shp, 0.8), (0.1 + 0*g.X, -0.2 + 0*g.X, 0.05 + 0*g.X),
                                   (0.3 + 0*g.X, 0.0*g.X, 3.0 + 0*g.X))
    for cand in ('R4-0.5D', 'R4-0.5L', 'RJD', 'RJL', 'R1-0.25D+F1e-3'):
        m = make_map(g, th, cand)
        u = m.filter_state(np.asarray(m.state(lk, sk, bk), dtype=complex))
        add, _, _, _ = m.reg_terms(m.prim(u))
        check('uniform: %s adds 0, max |term|' % cand, float(np.max(np.abs(add))), 0.0)
    m = RG.RegMap(g, th, sensor='const', C2=0.5, form='D')
    add, _, _, _ = m.reg_terms(m.prim(m.filter_state(np.asarray(m.state(lk, sk, bk), dtype=complex))))
    check('uniform: const nu, form D adds 0, max |term|', float(np.max(np.abs(add))), 1e-15)


# ---------------------------------------------------------------- 4. constant nu

def test_const_nu():
    g = G.Grid(16, 16, 16)
    th = 0.01
    X, Y, Z = g.X, g.Y, g.Z
    ph = X + 2*Y - Z
    eps = 1e-3
    a = np.array([1.0, 0.0, 1.0])                     # a.k = 0, k = (1, 2, -1)
    D = 1.0 + 0.1*np.cos(ph)
    S = (eps*np.sin(ph), eps*np.cos(ph), 0*X)
    B = (a[0]*eps*np.cos(ph), 0*X, 3.0 + a[2]*eps*np.cos(ph))
    u = np.array([g.fft(np.log(D))] + [g.fft(c)*g.mask for c in S] + [g.fft(c)*g.mask for c in B])
    for form in ('L', 'D'):
        m = RG.RegMap(g, th, sensor='const', C2=0.5, form=form)
        nu = 0.5*m.Delta
        p = m.prim(u)
        add, RlnD, _, _ = m.reg_terms(p)
        kd = (m.kxd, m.kyd, m.kzd)
        kd2 = kd[0]**2 + kd[1]**2 + kd[2]**2
        kdB = kd[0]*u[4] + kd[1]*u[5] + kd[2]*u[6]
        expS = np.array([-nu*kd2*u[1 + i] for i in range(3)])
        expB = np.array([-nu*(kd2*u[4 + i] - kd[i]*kdB) for i in range(3)])
        check('const nu (%s): S terms = -nu k^2 S_k (3 components)' % form, rel(add[1:4], expS), 1e-13)
        check('const nu (%s): B terms = -nu (k^2 B - k k.B) (3 components)' % form, rel(add[4:7], expB), 1e-13)
        if form == 'L':
            check('const nu (L): lnD term = -nu k^2 lnD_k', rel(add[0], -nu*kd2*u[0]), 1e-13)
        else:
            exact = -nu*0.1*6*np.cos(ph)/D
            check('const nu (D): R_lnD = nu lap(D)/D (exact D)', rel(g.ifft(add[0]), exact), 1e-13)


# ---------------------------------------------------------------- 5. CP wave decay

def test_cp_decay():
    g = G.Grid(32, 2, 2)
    th, sig, eta = 1.0, 1.0, 1e-3
    B0 = math.sqrt(sig*R.enthalpy(th))
    rho, v, B = R.cp_alfven_fields(th, 1.0, B0, eta, g.X)
    lk, sk, bk = G.state_from_prim(g, th, rho, v, B)
    dt, n = 0.01, 100
    amp = {}
    eps_reg = None
    for name, kw in (('ideal', {}), ('const', dict(sensor='const', C2=0.5, form='L'))):
        m = RG.RegMap(g, th, **kw)
        u = m.filter_state(np.asarray(m.state(lk, sk, bk), dtype=complex))
        tsc = 0.0
        for istep in range(n):
            p = m.prim(u)
            m.want_stats = m.reg_on
            u, _ = m.step(p, tsc, dt, budget=False)
            if m.reg_on and istep == 0:
                eps_reg = m.last_stats[RG.STATS.index('eps_reg')]
            tsc += dt
        amp[name] = [math.sqrt(sum(abs(u[c][j, 0, 0])**2 for c in comps for j in (1, -1)))
                     for comps in ((5, 6), (2, 3))]
        nu = m.Delta*0.5
    t = n*dt
    for j, lab in enumerate(('B_perp', 'S_perp')):
        rate = -math.log(amp['const'][j]/amp['ideal'][j])/t
        check('CP wave: decay rate of %s / (nu k^2) - 1' % lab, abs(rate/nu - 1), 1e-5)
    check('CP wave: eps_reg < 0 (value as -eps_reg <= 0)', -1.0 if eps_reg < 0 else 1.0, 0.0)
    print('     CP wave: nu = %.6f, eps_reg at step 1 = %.6e' % (nu, eps_reg))


# ---------------------------------------------------------------- 6. identities

def test_identities():
    g = G.Grid(16, 16, 16)
    th, (lk, sk, bk) = compressive(g, amp=0.6, seed=7, lnrho=1.5)
    base = list(dict.fromkeys(j['cand'] for j in RG.jobs('0b1', '/nonexistent/runs', '/nonexistent/out')))
    nfl = sum('rho_floor' in RG.parse_cand(c) for c in base)
    check('0b1: 10 floorless names (%d, with a floor %d)' % (len(base), nfl), float(len(base) != 10 or nfl > 0), 0.0)
    for cand in base:
        m = make_map(g, th, cand)
        u = m.filter_state(np.asarray(m.state(lk, sk, bk), dtype=complex))
        p = m.prim(u)
        m.want_stats = True               # R_lnD of form L is computed only for the statistics
        add, RlnD, nu, _ = m.reg_terms(p)
        check('%s: the state has nu > 0 somewhere (value: -max nu/Delta)' % cand, -float(nu.max())/m.Delta, -1e-3)
        z = max(float(np.max(np.abs(add[n][0, 0, 0]))) for n in range(1, 7))
        check('%s: k = 0 of the S and B terms' % cand, z, 0.0)
        kd = (m.kxd, m.kyd, m.kzd)
        for kk, lab in ((kd, 'k_d'), ((m.kx, m.ky, m.kz), 'k')):
            div = sum(kk[i]*add[4 + i]*m.mask for i in range(3))
            scale = float(np.max(np.sqrt(m.kx**2 + m.ky**2 + m.kz**2)*np.sqrt(sum(abs(add[4 + i])**2 for i in range(3)))))
            check('%s: %s.(B term)/max(|k||B term|) (masked)' % (cand, lab), float(np.max(np.abs(div)))/scale, 1e-13)
        if m.form == 'D':
            DR = p['D']*g.ifft(add[0])
            check('%s: int D R_lnD dV / int |D R_lnD| dV' % cand, abs(float(DR.sum()))/float(np.abs(DR).sum()), 1e-13)
        print('     %s: max nu/Delta %.4f, frac %.3f, max|R_lnD| %.3e'
              % (cand, nu.max()/m.Delta, np.count_nonzero(nu > 0)/nu.size, np.max(np.abs(RlnD))))
    # the floors of 0b2, alone and with each of the 10 (0b2 runs them with the 2 chosen in 0b1)
    fl = list(dict.fromkeys(j['cand'] for j in RG.jobs('0b2', '/nonexistent/runs', '/nonexistent/out', base)))
    check('0b2 with the 10 as cands: 22 names (%d)' % len(fl), float(len(fl) != 22), 0.0)
    th2, (lk2, sk2, bk2) = compressive(g, amp=0.3, seed=7, lnrho=2.8)
    m0 = make_map(g, th2)
    p2 = m0.prim(m0.filter_state(np.asarray(m0.state(lk2, sk2, bk2), dtype=complex)))
    check('floor state: cells with rho < 1e-4 (value: -count)', -float(np.count_nonzero(p2['rho'] < 1e-4)), -1.0)

    def terms(c):
        m = make_map(g, th2, c)
        m.want_stats = True
        add, _, _, src = m.reg_terms(p2)
        return add, src
    nbad = 0
    for c in fl:
        add, src = terms(c)
        parts = c.split('+')
        if len(parts) == 1:
            check('%s: S and B terms are 0, max' % c, float(np.max(np.abs(add[1:]))), 0.0)
            check('%s: ln D term = F(src) (%d cells)' % (c, np.count_nonzero(src > 0)), rel(add[0], g.fft(src)), 1e-13)
        else:
            addb, _ = terms(parts[0])
            check('%s: S and B terms = those of %s, max diff' % (c, parts[0]),
                  float(np.max(np.abs(add[1:] - addb[1:]))), 0.0)
            check('%s: ln D term = that of %s + F(src)' % (c, parts[0]), rel(add[0], addb[0] + g.fft(src)), 1e-13)
        nbad += int(np.count_nonzero(src > 0) == 0)
    check('every floor of 0b2 acts on the state (names without a cell: %d)' % nbad, float(nbad), 0.0)


# ---------------------------------------------------------------- 7. floor

def test_floor():
    g = G.Grid(16, 16, 16)
    th = 0.01
    rho = np.exp(-6.0 + 4.0*np.cos(g.X)*np.cos(g.Y))   # 4.5e-5 ... 0.135
    lk, sk, bk = G.state_from_prim(g, th, rho, (0.1*np.sin(g.Z), 0*g.X, 0*g.X), (0*g.X, 0.1*np.cos(g.X), 3.0 + 0*g.X))
    m = make_map(g, th, 'F1e-3')
    u = m.filter_state(np.asarray(m.state(lk, sk, bk), dtype=complex))
    p = m.prim(u)
    m.want_stats = True
    r = m.rhs(p)
    st = dict(zip(RG.STATS, m.last_stats))
    add, RlnD, _, src = m.reg_terms(p)
    check('floor: S and B terms are 0, max', float(np.max(np.abs(add[1:]))), 0.0)
    low = p['rho'] < 1e-3
    ref = np.where(low, np.log(1e-3/p['rho']), 0.0)/m.Delta
    check('floor: source = ln(rho_f/rho)/Delta on rho < rho_f', rel(g.ifft(add[0]), ref), 1e-13)
    check('floor: floor_n = number of cells with rho < rho_f', abs(st['floor_n'] - low.sum()), 0.0)
    check('floor: floor_M = int D src dV (relative)',
          abs(st['floor_M'] - float(np.sum(p['D']*ref))*g.dV)/abs(st['floor_M']), 1e-13)
    check('floor: rhs = Map.rhs + source', rel(r['exp'], S3.Map.rhs(m, p)['exp'] + add), 1e-15)
    print('     floor: %d cells, floor_M = %.6e, floor_E = %.6e' % (low.sum(), st['floor_M'], st['floor_E']))


# ---------------------------------------------------------------- 8. names and jobs

def test_names():
    exp = {'v1': {}, 'R4-0.5L': dict(sensor='R', C1=4.0, C2=0.5, form='L'),
           'R1-0.25D': dict(sensor='R', C1=1.0, C2=0.25, form='D'), 'RJD': dict(sensor='RJ', C2=0.5, form='D'),
           'F1e-4': dict(rho_floor=1e-4),
           'R4-0.25D+F1e-3': dict(sensor='R', C1=4.0, C2=0.25, form='D', rho_floor=1e-3)}
    bad = [k for k, v in exp.items() if RG.parse_cand(k) != v]
    check('parse_cand of %d names, mismatches' % len(exp), len(bad), 0)
    n = {ph: len(RG.jobs(ph, '/nonexistent/runs', '/nonexistent/out', ['R4-0.5L', 'RJD']))
         for ph in ('01', '01r', '0b1', '0b2', '0b3')}
    check('jobs: 01, 01r, 0b1, 0b2, 0b3 = 16, 10, 80, 48, 16 (%s)' % n,
          float(n != {'01': 16, '01r': 10, '0b1': 80, '0b2': 48, '0b3': 16}), 0.0)
    # output files: <out>.json and <out>.npz distinct over all jobs of all phases (0a from a fabricated 01 with
    # t_stop = 10 dt), and save writes exactly these names for the groups A0.1 and A0.3
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / 'out'
        for grp in RG.GROUPS_STOP:
            for N in (32, 64):
                f = RG.out_paths(out / '01' / 'v1' / ('%s_N%d_m1' % (grp, N)))[1]
                f.parent.mkdir(parents=True, exist_ok=True)
                f.write_text('{"stop": {"t": 0.1}, "dt": 0.01}')
        js = RG.jobs('0a', '/nonexistent/runs', out)
        bad = [j for j in js if j['nmax'] != 30*j['m']]
        check('jobs: 0a = 39 jobs with nmax = 3 t_stop/(dt/m) (%d jobs, %d mismatches)' % (len(js), len(bad)),
              float(len(js) != 39 or len(bad) > 0), 0.0)
        for ph in ('01', '01r', '0b1', '0b2', '0b3'):
            js += RG.jobs(ph, '/nonexistent/runs', out, ['R4-0.5L', 'RJD'])
        names = [str(p) for j in js for p in RG.out_paths(j['out'])]
        check('output files of %d jobs distinct (%d names, %d distinct)' % (len(js), len(names), len(set(names))),
              float(len(set(names)) != len(names)), 0.0)
        res = dict(rows=np.zeros((2, 3)), stats=np.zeros((0, len(RG.STATS))), meta={})
        for a in ('0.1', '0.3'):
            RG.save(res, out / 'x' / ('cold_A%s_N32_m1' % a))
        got = sorted(p.name for p in (out / 'x').iterdir())
        exp_names = sorted('cold_A%s_N32_m1.%s' % (a, e) for a in ('0.1', '0.3') for e in ('json', 'npz'))
        check('save writes <out>.json and <out>.npz for A0.1 and A0.3 (%s)' % got, float(got != exp_names), 0.0)


# ---------------------------------------------------------------- 9. runner

def test_runner():
    run = RUNS / 'a6' / 'cold_A1_N32_f1'
    if not (run / 'case.json').exists():
        print('SKIP runner: %s not found (not counted)' % run)
        return
    cj, rows, stop = CS.run_map(run, 100.0)
    res = RG.run_case(run)
    same = rows.shape == res['rows'].shape and bool(np.all(rows == res['rows']))
    check('runner v1 = run_map: rows bit for bit (%d rows)' % len(rows), 0.0 if same else 1.0, 0.0)
    st = res['meta']['stop']
    check('runner v1 = run_map: stop step and stage (%s, %s)' % ((stop or {}).get('step'), (st or {}).get('step')),
          0.0 if (stop and st and stop['step'] == st['step'] and stop['stage'] == st['stage']) else 1.0, 0.0)
    r2 = RG.run_case(run, 'R4-0.5L+F1e-3', nmax=5)
    ok = (r2['rows'].shape[0] == 6 and r2['stats'].shape == (5, len(RG.STATS)) and r2['meta']['stop'] is None
          and np.all(np.isfinite(r2['rows'])) and np.all(np.isfinite(r2['stats'])))
    check('runner R4-0.5L+F1e-3: 5 steps, 6 rows, 5 x 7 finite statistics', 0.0 if ok else 1.0, 0.0)
    import json
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        js = [dict(run=str(run), cand=c, m=1, nmax=3, out=str(Path(td) / (c or 'v1') / 'cold_A1_N32_m1'), N=32)
              for c in (None, 'R4-0.5L')]
        log = Path(td) / 'ph' / 'log.txt'
        RG.run_pool(js, 2, log)
        files = [p for j in js for p in RG.out_paths(j['out'])]
        check('run_pool: 4 output files written (%d)' % sum(p.exists() for p in files),
              float(not all(p.exists() for p in files)), 0.0)
        lines = log.read_text().splitlines()
        nj = sum(1 for ln in lines if ' wall ' in ln)
        check('run_pool: log has the header, 2 job lines, done (%d lines)' % len(lines),
              float(not (len(lines) == 4 and nj == 2 and lines[0].startswith('# ') and lines[-1].startswith('# done'))),
              0.0)
        if all(p.exists() for p in files):
            a = np.load(RG.out_paths(js[0]['out'])[0])['rows']
            meta = json.loads(RG.out_paths(js[1]['out'])[1].read_text())
            same = a.shape == rows[:4].shape and bool(np.all(a == rows[:4]))
            check('run_pool: v1 rows = first 4 rows of run_map, bit for bit', 0.0 if same else 1.0, 0.0)
            check('run_pool: R4-0.5L meta (cand, n, steps_done = R4-0.5L, 3, 3)',
                  float((meta['cand'], meta['n'], meta['steps_done']) != ('R4-0.5L', 3, 3)), 0.0)
        check('_job skips a job whose .json exists', float(RG._job(js[0])[1] != 'exists'), 0.0)


# ---------------------------------------------------------------- 10. budget of v2

def test_budget():
    g = G.Grid(16, 16, 16)
    th, (lk, sk, bk) = compressive(g, amp=0.6, seed=7, lnrho=1.5)
    m = make_map(g, th, 'RJD', dissip=S3.hyper(1e3))
    u = m.filter_state(np.asarray(m.state(lk, sk, bk), dtype=complex))
    p = m.prim(u)
    m.want_stats = True
    r = m.rhs(p)
    b = m.stage_budget(p, r)
    b1 = S3.Map.stage_budget(m, p, S3.Map.rhs(m, p))
    DR = float(np.sum(np.abs(p['D']*g.ifft(r['reg'][0]))))*m.dV
    check('budget: frac of the state (value: -frac)', -m.last_stats[RG.STATS.index('frac')], -0.05)
    check('budget: %d and 8 entries' % len(b), float(len(b) != 10 or len(b1) != 8), 0.0)
    k = [1, 3, 4, 5, 6, 7]
    check('budget: entries other than dM/dt_N, eps_N = Map.stage_budget, max diff',
          float(np.max(np.abs(b[k] - b1[k]))), 0.0)
    check('budget: (eps_N - eps_reg) - eps_N(v1), relative', abs(b[2] - b[8] - b1[2])/max(abs(b1[2]), abs(b[8])), 1e-12)
    check('budget: (dM_N - dM_reg) - dM_N(v1) / int |D R_lnD|', abs(b[0] - b[9] - b1[0])/DR, 1e-13)
    check('budget: dM/dt_reg (form D) / int |D R_lnD|', abs(b[9])/DR, 1e-13)
    check('budget: eps_reg of stats = of stage_budget, diff', abs(m.last_stats[RG.STATS.index('eps_reg')] - b[8]), 0.0)
    print('     budget: eps_N %.6e, eps_reg %.6e, dM/dt_reg %.3e, int |D R_lnD| dV %.3e' % (b[2], b[8], b[9], DR))
    dt = 0.005
    rec = []
    orig = m.reg_budget
    m.reg_budget = lambda pp, add: rec.append(orig(pp, add)) or rec[-1]
    m0 = m.monitors(p)
    u1, bgt = m.step(p, 0.0, dt, budget=True)
    m.reg_budget = orig
    sums = [0.0, 0.0]
    for i in range(min(len(rec), 3)):    # in the order of step (sum() of Python >= 3.12 compensates the rounding)
        sums = [sums[j] + S3.B_RK[i]*rec[i][j] for j in (0, 1)]
    check('budget: step entries 9-10 = B_RK sums over %d stages, max diff' % len(rec),
          max(abs(bgt[8] - sums[0]), abs(bgt[9] - sums[1])) + float(len(rec) != 3), 0.0)
    m1 = m.monitors(m.prim(u1))
    row = m.budget_row(0.0, dt, m0, m1, bgt)
    same = len(row) == 22 and row[:20] == S3.Map.budget_row(0.0, dt, m0, m1, bgt) and row[20:] == list(bgt[8:10])
    check('budget: budget_row = Map.budget_row + entries 9-10 (%d columns)' % len(row), 0.0 if same else 1.0, 0.0)
    st = np.asarray(m.state(lk, sk, bk), dtype=complex)
    res = m.run(st, dt, 2)['budget']
    check('budget: run of 2 steps gives (2, 22) rows (%s)' % (res.shape,), float(res.shape != (2, 22)), 0.0)
    mv = RG.RegMap(g, th, S3.hyper(1e3))
    a, c = mv.run(st, dt, 2)['budget'], S3.Map(g, th, S3.hyper(1e3)).run(st, dt, 2)['budget']
    check('budget: no candidate = Map.run, (2, 20) rows, max diff',
          float(np.max(np.abs(a - c))) + float(a.shape != (2, 20) or c.shape != (2, 20)), 0.0)


if __name__ == '__main__':
    for t in (test_v1, test_sensors, test_uniform, test_const_nu, test_cp_decay, test_identities, test_floor,
              test_names, test_runner, test_budget):
        t()
    nf = results.count(False)
    print('%d failures of %d checks' % (nf, len(results)))
    sys.exit(0 if nf == 0 else 1)
