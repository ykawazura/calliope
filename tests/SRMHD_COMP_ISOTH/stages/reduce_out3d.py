#!/usr/bin/env python3
"""Reduce the out3d records of an SRMHD_COMP_ISOTH run (A5b) to a small file, so that only it leaves TSUBAME.

    python3 reduce_out3d.py RUN [RUN ...]       writes RUN/reduced.npz

RUN holds case.json (grid) and out3d/ (time.dat, {lnD,sx,sy,sz,bx,by,bz}.dat, written by io.F90 loop_io_3D:
Fourier, as the restart files, with a gap of one record after each record, see read_records). If the run was split
into chunks by job.pbs-ps-fes-dev, the records of chunk_<k>/out3d (k = 1, 2, ...) come first; a record whose time
equals that of the record before it (the final record of a chunk and the first of the next, or the final record
and the last periodic one) is dropped, and the number dropped is stored. reduced.npz holds, for each record r:
  t[r]                       tt of time.dat
  layer[r, n, l]             sum over |k|_inf = l (integer box wavenumbers) of |u_n|^2 with the Parseval weights
                             (srmhd_rhs3d.layer_energy, unscaled, per field n = lnD, Sx, Sy, Sz, Bx, By, Bz)
  spec2d[r, n, i, j]         the same sum over round(sqrt(kx^2 + ky^2)) = i and |kz| = j (B0 is along z)
  low[r, n, i, j, ky]        the coefficients with |k|_inf <= K = 10: i, j run over kx, kz = 0..K, -K..-1 (the
                             order of the code), ky = 0..K (index_low; low_to_full puts them back on a grid)
and n_dropped, K. Only numpy (and gen_ic, srmhd_rhs3d of this folder) is needed.
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gen_ic as G            # noqa: E402
import srmhd_rhs3d as S3      # noqa: E402

K = 10


def read_records(path, g, nrec):
    """(nrec, nkx, nkz, nky) of one out3d file, read with a memory map. mpiio_write_var (src/mpiio_write_var.F90)
    advances the offset by two records per record, so record r starts at 2 r records and the gaps are zero; a file
    without the gaps is accepted as well (copied from tests/MHD_COMP_ISOTH/stages/gen_ic.py _read_out3d_k)."""
    a = np.memmap(path, dtype='<c16', mode='r').reshape(-1, g.nky*g.nkz*g.nkx)
    if len(a) == 2*nrec - 1 and nrec > 1:
        assert not np.any(a[1::2]), str(path) + ': nonzero data between the records'
        a = a[::2]
    assert len(a) == nrec, '%s: %d records for %d times' % (path, len(a), nrec)
    return a.reshape(-1, g.nky, g.nkz, g.nkx).transpose(0, 3, 2, 1)


def out3d_dirs(run):
    chunks = sorted(run.glob('chunk_*/out3d'), key=lambda p: int(p.parent.name.split('_')[1]))
    return [d for d in chunks + [run / 'out3d'] if (d / 'time.dat').exists()]


def index_low(g):
    assert min(g.nkx, g.nkz) >= 2*K + 1 and g.nky >= K + 1, 'grid too small for K = %d' % K
    ix = np.concatenate([np.arange(0, K + 1), np.arange(g.nkx - K, g.nkx)])
    iz = np.concatenate([np.arange(0, K + 1), np.arange(g.nkz - K, g.nkz)])
    return ix, iz, np.arange(0, K + 1)


class Reducer:
    """The reduction of one record (7, nkx, nkz, nky) on the grid g: (layer, spec2d, low) of the docstring."""

    def __init__(self, g):
        self.w = S3.hermitian_weight(g)
        self.kinf = S3.shell_inf(g).ravel()
        self.nl = int(self.kinf.max()) + 1
        kperp = np.rint(np.sqrt(g.ikx.reshape(-1, 1, 1)**2 + g.iky.reshape(1, 1, -1)**2)
                        + 0*g.ikz.reshape(1, -1, 1)).astype(int)
        kpar = np.broadcast_to(np.abs(g.ikz).reshape(1, -1, 1), kperp.shape)
        self.npe, self.npa = int(kperp.max()) + 1, int(kpar.max()) + 1
        self.flat2 = (kperp*self.npa + kpar).ravel()
        self.ix, self.iz, self.iy = index_low(g)

    def field(self, c):
        e = (np.abs(c)**2*self.w).ravel()
        return (np.bincount(self.kinf, weights=e, minlength=self.nl),
                np.bincount(self.flat2, weights=e, minlength=self.npe*self.npa).reshape(self.npe, self.npa),
                c[np.ix_(self.ix, self.iz, self.iy)])

    def __call__(self, u):
        lay, sp, lo = zip(*(self.field(np.asarray(c)) for c in u))
        return np.array(lay), np.array(sp), np.array(lo)


def pack(t, recs):
    """reduced.npz contents from the times and the reduced records, dropping a record whose time equals that of the
    record before it."""
    t = np.array(t)
    keep = np.concatenate([[True], t[1:] != t[:-1]]) if len(t) else np.zeros(0, bool)
    layer, spec, low = (np.array([r[i] for r in recs]) for i in range(3))
    return dict(t=t[keep], layer=layer[keep], spec2d=spec[keep], low=low[keep], n_dropped=int((~keep).sum()), K=K)


def reduce_run(run):
    run = Path(run)
    cj = json.load(open(run / 'case.json'))
    g = G.Grid(*cj['grid'])
    red = Reducer(g)
    t, recs = [], []
    for d in out3d_dirs(run):
        td = np.atleast_2d(np.loadtxt(d / 'time.dat'))[:, 0]
        fs = [read_records(d / (name + '.dat'), g, len(td)) for name in G.NAMES]
        for r in range(len(td)):
            t.append(td[r])
            recs.append(red([f[r] for f in fs]))
    out = pack(t, recs)
    np.savez_compressed(run / 'reduced.npz', **out)
    return out


def low_to_full(low, g):
    """Put the coefficients of reduced.npz (one record, (7, 2K + 1, 2K + 1, K + 1)) on the Fourier grid of g, zero
    elsewhere."""
    u = np.zeros((low.shape[0], g.nkx, g.nkz, g.nky), complex)
    ix, iz, iy = index_low(g)
    u[np.ix_(range(low.shape[0]), ix, iz, iy)] = low
    return u


def main():
    for run in sys.argv[1:]:
        o = reduce_run(run)
        print('%s: %d records (%d dropped), t = %s' % (run, len(o['t']), o['n_dropped'],
                                                       ' '.join('%.6g' % x for x in o['t'])), flush=True)


if __name__ == '__main__':
    main()
