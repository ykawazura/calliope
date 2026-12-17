#!/usr/bin/env python3
"""Initial conditions of SRMHD_COMP_ISOTH in the restart format, and readers of its output
(the form of tests/MHD_COMP_ISOTH/stages/gen_ic.py; no mpmath, so that it runs on ps1 as well).

The fields are given in real space on the grid of the code and written as the Fourier coefficients that
fields.F90 (restart) reads:

    restart_dir/{lnD,sx,sy,sz,bx,by,bz}.dat  complex*16, global array (nkx, nkz, nky) (Fortran order),
                                             f_k = FFT(f)/(nlx nly nlz)
    restart_dir/time.dat                     1 header line, then tt tsc in es30.21

Index convention: real arrays have shape (nlx, nlz, nly) indexed [i, k, j] (the C view of the Fortran array
(nly, nlz, nlx)); Fourier arrays have shape (nkx, nkz, nky) indexed [i, k, j], as in the code. y is the r2c
direction (nky = nly/2 + 1).

    g = Grid(nlx=32, nly=2, nlz=2)
    lk, sk, bk = state_from_prim(g, theta, rho, v, B)
    write_restart('.../ic', g, lk, sk, bk)
"""
import os
import numpy as np


class Grid:
    """Grid and wavenumbers of grid.F90 (pruned = F), the 2/3 mask of dealias.F90 and the derivative
    wavenumbers k_d of srmhd_util (Nyquist set to 0). lx, ly, lz are the input values (box length 2 pi lx)."""

    def __init__(self, nlx, nly, nlz, lx=1.0, ly=1.0, lz=1.0):
        self.nl = (nlx, nly, nlz)
        self.nlx, self.nly, self.nlz = nlx, nly, nlz
        self.Lx, self.Ly, self.Lz = 2*np.pi*lx, 2*np.pi*ly, 2*np.pi*lz
        self.nkx, self.nky, self.nkz = nlx, nly//2 + 1, nlz
        self.ntot = nlx*nly*nlz
        self.dV = self.Lx*self.Ly*self.Lz/self.ntot

        self.x = self.Lx*np.arange(nlx)/nlx
        self.y = self.Ly*np.arange(nly)/nly
        self.z = self.Lz*np.arange(nlz)/nlz
        self.X, self.Z, self.Y = np.meshgrid(self.x, self.z, self.y, indexing='ij')

        def full(n):
            i = np.arange(1, n + 1)
            return np.where(i <= n//2 + 1, i - 1, i - n - 1)
        self.ikx, self.ikz = full(self.nkx), full(self.nkz)
        self.iky = np.arange(self.nky)
        kx = 2*np.pi*self.ikx/self.Lx
        ky = 2*np.pi*self.iky/self.Ly
        kz = 2*np.pi*self.ikz/self.Lz
        self.kx, self.ky, self.kz = (a.reshape(s) for a, s in
                                     ((kx, (-1, 1, 1)), (ky, (1, 1, -1)), (kz, (1, -1, 1))))

        kmx = 2*np.pi*(nlx//2)/self.Lx
        kmy = 2*np.pi*(nly//2)/self.Ly
        kmz = 2*np.pi*(nlz//2)/self.Lz
        self.mask = ((np.abs(self.kx) < kmx*2/3) & (np.abs(self.ky) < kmy*2/3)
                     & (np.abs(self.kz) < kmz*2/3)).astype(float)

    def fft(self, f):
        """Real (nlx, nlz, nly) -> Fourier (nkx, nkz, nky), normalized as the code."""
        return np.fft.rfftn(np.broadcast_to(f, (self.nlx, self.nlz, self.nly)), axes=(0, 1, 2))/self.ntot

    def ifft(self, fk):
        return np.fft.irfftn(fk*self.ntot, s=(self.nlx, self.nlz, self.nly), axes=(0, 1, 2))

    def project_divfree(self, bk):
        """Remove the k-parallel part with the k of the code (div_free in advance.F90)."""
        bx, by, bz = bk
        k2 = self.kx**2 + self.ky**2 + self.kz**2
        k2inv = np.where(k2 > 0, 1/np.where(k2 > 0, k2, 1), 0.0)
        phi = (self.kx*bx + self.ky*by + self.kz*bz)*k2inv
        return bx - self.kx*phi, by - self.ky*phi, bz - self.kz*phi


def cons_from_prim(theta, rho, v, B):
    """D, S of (rho, v, B) (arrays or scalars): D = rho W, S = (Z + B^2) v - (v.B) B, Z = h rho W^2."""
    h = 1 + 4*theta
    vv = v[0]*v[0] + v[1]*v[1] + v[2]*v[2]
    W = 1/np.sqrt(1 - vv)
    Z = h*rho*W*W
    B2 = B[0]*B[0] + B[1]*B[1] + B[2]*B[2]
    vB = v[0]*B[0] + v[1]*B[1] + v[2]*B[2]
    return rho*W, tuple((Z + B2)*v[i] - vB*B[i] for i in range(3))


def state_from_prim(g, theta, rho, v, B, divfree=True):
    """Fourier state (lnD_k, S_k, B_k) of real (rho, v, B), with the 2/3 mask applied to S and B (apply_filter
    with filter_mom = filter_mag = T) and B projected on div B = 0. ln D is not filtered (filter_lnD = F).
    The initial condition is not projected by the code (div_free runs after each step only)."""
    shape = (g.nlx, g.nlz, g.nly)
    rho = np.broadcast_to(rho, shape)
    v = tuple(np.broadcast_to(c, shape) for c in v)
    B = tuple(np.broadcast_to(c, shape) for c in B)
    D, S = cons_from_prim(theta, rho, v, B)
    lk = g.fft(np.log(D))
    sk = tuple(g.fft(c)*g.mask for c in S)
    bk = tuple(g.fft(c)*g.mask for c in B)
    if divfree:
        bk = tuple(c*g.mask for c in g.project_divfree(bk))
    return lk, sk, bk


def _write_k(path, fk):
    # (nkx, nkz, nky) [i, k, j] -> Fortran order: i fastest
    np.ascontiguousarray(fk.transpose(2, 1, 0)).astype('<c16').tofile(path)


def _read_k(path, g):
    a = np.fromfile(path, dtype='<c16')
    return a.reshape(-1, g.nky, g.nkz, g.nkx).transpose(0, 3, 2, 1)


NAMES = ('lnD', 'sx', 'sy', 'sz', 'bx', 'by', 'bz')


def write_restart(path, g, lk, sk, bk, tt=0.0, tsc=0.0):
    os.makedirs(path, exist_ok=True)
    for name, fk in zip(NAMES, (lk,) + tuple(sk) + tuple(bk)):
        assert fk.shape == (g.nkx, g.nkz, g.nky), (name, fk.shape)
        _write_k(os.path.join(path, name + '.dat'), fk)
    with open(os.path.join(path, 'time.dat'), 'w') as f:
        f.write('   tt                            tst\n')
        f.write('%30.21E%30.21E\n' % (tt, tsc))


def read_restart(path, g):
    """(lnD_k, S_k, B_k, tt) of a restart directory."""
    fk = {n: _read_k(os.path.join(path, n + '.dat'), g)[0] for n in NAMES}
    with open(os.path.join(path, 'time.dat')) as f:
        f.readline()
        tt = float(f.readline().split()[0])
    return fk['lnD'], (fk['sx'], fk['sy'], fk['sz']), (fk['bx'], fk['by'], fk['bz']), tt


def read_table(path):
    """Numeric rows of a .dat file with '#' header lines (2D even for one row)."""
    return np.atleast_2d(np.loadtxt(path, comments='#'))
