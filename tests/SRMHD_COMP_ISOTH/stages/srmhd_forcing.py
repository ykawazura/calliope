#!/usr/bin/env python3
"""Independent prescribed-forcing extension of the checked, regularized SR map.

The callback ``forcing_k(time)`` returns normalized Fourier momentum-density
rates, with shape (3, nkx, nkz, nky). It cannot depend on the current RK state.
Projection uses the fixed mean-field direction z, not the local magnetic field.
This module does not implement or approximate the common stochastic OU process.
"""
import math

import numpy as np

import srmhd_rhs3d as S3
from srmhd_reg import RegMap


def project_transverse(g, raw):
    """Apply P=e e^T, e=(-ky,kx,0)/|kperp| to normalized Fourier data.

The undefined kperp=0 direction and Nyquist planes are zero. The latter are
excluded by force_common.is_stirred too; keeping them could break Hermitian
symmetry with the signed wave-number convention. No dealias mask is applied.
For Hermitian input this real, even projector preserves Hermitian symmetry.
"""
    raw = np.asarray(raw)
    shape = (3, g.nkx, g.nkz, g.nky)
    if raw.shape != shape or not np.issubdtype(raw.dtype, np.number):
        raise ValueError('forcing must be a numeric Fourier vector of shape %s' % (shape,))
    if not np.isfinite(raw).all():
        raise ValueError('non-finite forcing')
    kp2 = g.kx**2 + g.ky**2
    c = (-g.ky*raw[0] + g.kx*raw[1])/np.where(kp2 > 0, kp2, 1.0)
    out = np.zeros(shape, dtype=complex)
    out[0], out[1] = -g.ky*c, g.kx*c
    keep = np.broadcast_to(kp2 > 0, shape[1:]).copy()
    for ik, n, axis in ((g.ikx, g.nlx, 0), (g.ikz, g.nlz, 1), (g.iky, g.nly, 2)):
        if n % 2 == 0:
            dims = [1, 1, 1]
            dims[axis] = len(ik)
            keep &= (np.abs(ik).reshape(dims) != n//2)
    return out*keep


class ForcedMap(RegMap):
    """RegMap plus prescribed transverse forcing and its heat-bath response.

RJD is the default (sensor RJ, form D); reg_on=False selects the checked v1
    map. forcing_k=None is exactly the base RHS, with five zero diagnostic rates.
The final five budget columns are direct energy derivative, mechanical work,
and three integrated momentum sources, after the momentum equation's mask.
"""

    NBGT = 15

    def __init__(self, g, theta, dissip=None, forcing_k=None, reg_on=True, **kwargs):
        if not isinstance(reg_on, (bool, np.bool_)):
            raise ValueError('reg_on must be boolean')
        if reg_on:
            kwargs.setdefault('sensor', 'RJ')
            kwargs.setdefault('form', 'D')
        elif kwargs.get('sensor') is not None or kwargs.get('rho_floor') is not None:
            raise ValueError('reg_on=False conflicts with regularization parameters')
        super().__init__(g, theta, dissip, **kwargs)
        if bool(self.reg_on) != bool(reg_on):
            raise ValueError('reg_on and regularization parameters disagree')
        if forcing_k is not None and not callable(forcing_k):
            raise ValueError('forcing_k must be callable or None')
        self.forcing_k = forcing_k
        self._force_k = None
        self.force_time = None

    def set_force_time(self, time):
        """Sample the state-independent callback once; own the resulting cache."""
        time = float(time)
        if not math.isfinite(time):
            raise ValueError('non-finite force time')
        if self.forcing_k is None:
            self._force_k = None
        else:
            force = project_transverse(self.g, self.forcing_k(time))
            # A callback must represent real fields. This checks compatibility,
            # without replacing the supplied coefficients by a round-trip FFT.
            back = np.array([self.g.fft(self.g.ifft(f)) for f in force])
            scale = float(np.max(np.abs(force)))
            if np.max(np.abs(back - force)) > 64*S3.EPS*max(scale, S3.TINY):
                raise ValueError('forcing is not Hermitian')
            self._force_k = force.copy()
        self.force_time = time

    def rhs(self, p):
        r = super().rhs(p)
        if self.forcing_k is None:
            return r
        if self.force_time is None:
            raise ValueError('set_force_time is required before a standalone forced rhs')
        f = np.array([self.g.ifft(self.mfilt*a) for a in self._force_k])
        _, rS, _ = S3.drho_dU(self.h, p['rho'], p['v'], p['B'], p['W'])
        den = 1.0 + self.theta*p['W']**2*np.sum(p['v']*rS, axis=0)
        q_force = -self.theta*p['W']*np.sum(rS*f, axis=0)/den
        if not ((den > 0).all() and np.isfinite(q_force).all()):
            raise S3.MapError('forced closure failed')
        qW = q_force*p['W']
        qWv = qW*p['v']
        for i in range(3):
            r['exp'][1+i] += self._force_k[i] + self.g.fft(qWv[i])
        r['q'] = r['q'] + q_force
        r['qW'] = r['qW'] + float(np.sum(qW))*self.dV
        r['qWv'] = r['qWv'] + np.sum(qWv, axis=(1, 2, 3))*self.dV
        r.update(force=f, force_k=self._force_k.copy(), q_force=q_force)
        return r

    def stage_budget(self, p, r):
        b = super().stage_budget(p, r)
        extra = np.zeros(5)
        if 'force' in r:
            f = r['force']
            eS = S3.dE_dU(self.theta, p['rho'], p['v'], p['B'], p['W'])[1]
            extra[0] = np.sum(eS*f)*self.dV
            extra[1] = np.sum(p['v']*f)*self.dV
            extra[2:] = np.sum(f, axis=(1, 2, 3))*self.dV
        return np.concatenate((b, extra))

    def budget_row(self, t, dt, m0, m1, bgt):
        return super().budget_row(t, dt, m0, m1, bgt) + list(bgt[10:15])

    def step(self, p0, tsc, dt, budget=True, tstate=None):
        """The base eSSPIFRK3, sampling at tn and tn+2dt/3 only.

        tsc is the integrating-factor clock. tstate independently gives the
        physical callback clock (default tsc), for restarts with different clocks.
        Exceptions from CheckedMap/Map propagate; stage identifies failed recovery.
        """
        tn = tsc if tstate is None else tstate
        self.set_force_time(tn)
        self.stage = 1
        u0 = p0['u']
        r0 = self.rhs(p0)
        bgt = np.zeros(self.NBGT)
        if budget:
            bgt = bgt + S3.B_RK[0]*self.stage_budget(p0, r0)
        i0 = -self.rate*tsc
        i1 = -self.rate*(tsc + 2.0/3.0*dt)
        i3 = -self.rate*(tsc + dt)
        u1 = np.exp(i1-i0)*(u0 + 2.0/3.0*dt*r0['exp'])
        u1 = self.filter_state(u1)
        p1 = self.prim(u1)
        self.set_force_time(tn + 2.0/3.0*dt)
        r1 = self.rhs(p1)
        if budget:
            bgt = bgt + S3.B_RK[1]*self.stage_budget(p1, r1)
        u2 = 2.0/3.0*np.exp(i1-i0)*u0 + 1.0/3.0*u1 + 4.0/9.0*dt*r1['exp']
        u2 = self.filter_state(u2)
        p2 = self.prim(u2)
        r2 = self.rhs(p2)
        if budget:
            bgt = bgt + S3.B_RK[2]*self.stage_budget(p2, r2)
        unew = (np.exp(i3-i0)*(37.0/64.0*u0 + 5.0/32.0*dt*r0['exp'])
                + np.exp(i3-i1)*(27.0/64.0*u2 + 9.0/16.0*dt*r2['exp']))
        return self.div_free(self.filter_state(unew)), bgt

    def run(self, u0, dt, nstep, tt=0.0, tsc=0.0, budget=True, keep=None, tstate=None):
        """Base run schema; forcing starts at tt, or the explicit tstate clock.

        Stops propagate rather than returning a truncated successful run. As in
        the base map, initial filtering is performed exactly once.
        """
        u = self.filter_state(np.asarray(u0, dtype=complex))
        rows_b, rows_c, kept = [], [], {}
        keep = set(keep or ())
        prev, M0 = None, None
        force_t = tt if tstate is None else tstate
        for istep in range(nstep+1):
            self.stage = 0
            if istep in keep:
                kept[istep] = u.copy()
            p = self.prim(u)
            m = self.monitors(p)
            if M0 is None:
                M0 = m['M']
            if prev is not None and budget:
                rows_b.append(self.budget_row(prev[0], dt, prev[1], m, prev[2]))
            rows_c.append(self.cons_row(tt, dt, m, M0))
            if istep == nstep:
                break
            u, bgt = self.step(p, tsc, dt, budget, tstate=force_t)
            prev = (tt, m, bgt)
            tt, tsc, force_t = tt+dt, tsc+dt, force_t+dt
        return dict(u=u, budget=np.array(rows_b), cons=np.array(rows_c), kept=kept, t=tt)
