#!/usr/bin/env python3
"""Trajectory of each rerun of a stopped A6 run against the original run (tests/SRMHD_COMP_ISOTH/README.md, A6,
#### 停止した実行の走らせ直し). The criteria were written before the reruns.

    python3 compare_rerun_a6.py [--orig DIR] [--rerun DIR2] [--out FILE]
        (default tests/SRMHD_COMP_ISOTH/runs/a6, tests/SRMHD_COMP_ISOTH/runs/a6_rerun, DIR2/rerun_identity.json)

Every DIR2/<case>/case.json with the key rerun_of is compared with DIR/<case>. Classes:
  identical       conservation.dat, cfl.dat and budget.dat are equal byte for byte, the failure files
                  (recovery_fail_p*.dat, closure_fail_p*.dat) have the same names and are equal byte for byte, the
                  stop lines of calliope.out.std (ABORT, "invalid state", "invalid values on this rank"; the cells
                  of a non-finite value are listed there only) are the same, and exit_status is the same. Not given
                  if either run has chunk_1 (a note is written then).
  same_stop       not identical, but both runs stopped (analyze_a6.status_of) with the cause found (stop_info) and
                  the same cause, step, stage, number of points and set of cells: the cells (ix, iy, iz) of the rows
                  of the failure files for a recovery or closure failure, those of the "invalid state" lines for a
                  non-finite value.
  different_stop  any other case, including a rerun that completed or failed to run.
For every case: max |rerun - orig|/|orig| over the common rows of conservation.dat (repeated rows at seams dropped)
for each column of check_stop_a6.COLS, the row of the maximum (= steps from t = 0) and its t; the first row at
which any column differs; max |t_rerun - t_orig| over the common rows; the numbers of rows. No threshold is applied.
Also checked and noted (not classified): the md5 of DIR/<case>/calliope.in against rerun_of.calliope_in_md5.
Exit code 0 unless a rerun directory has no original.
"""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
import analyze_a6 as A6        # noqa: E402
import check_stop_a6 as CS     # noqa: E402

TABLES = ('conservation.dat', 'cfl.dat', 'budget.dat')
FAIL_PATTERNS = dict(recovery='recovery_fail_p*.dat', closure='closure_fail_p*.dat')


def read_bytes(run, name):
    p = run / name
    return p.read_bytes() if p.exists() else None


def fail_files(run):
    return {p.name: p.read_bytes() for pat in FAIL_PATTERNS.values() for p in sorted(run.glob(pat))}


def stop_lines(run):
    text = A6.stdout_of(run)
    return sorted(m.group(0) for rx in (A6.RE_ABORT, A6.RE_BAD, A6.RE_NBAD) for m in rx.finditer(text))


def stop_key(run):
    """(class, exit_status, found, key): key has the cause, step, stage, number of points and sorted cells."""
    cls, st = A6.status_of(run)
    if cls != 'stopped':
        return cls, st, False, None
    found, notes, info = A6.stop_info(run, st)
    cause = info.get('cause')
    if cause in FAIL_PATTERNS:
        cells = {tuple(int(x) for x in r[2:5]) for r in A6.fail_rows(run, FAIL_PATTERNS[cause])[0]}
    elif cause == 'invalid_state':
        cells = {tuple(int(x) for x in b[4:7]) for b in (m.groups() for m in A6.RE_BAD.finditer(A6.stdout_of(run)))}
    else:
        cells = set()
    key = dict(cause=cause, step=info.get('step'), stage=info.get('stage'), n_points=info.get('n_points'),
               cells=sorted(cells))
    return cls, st, found, key


def cons_diff(orig, rerun):
    a, b = A6.tables(orig)[1], A6.tables(rerun)[1]
    out = dict(rows_orig=0 if a is None else len(a), rows_rerun=0 if b is None else len(b))
    if a is None or b is None:
        return out
    nr = min(len(a), len(b))
    a, b = a[:nr], b[:nr]
    neq = np.nonzero((a != b).any(axis=1))[0]
    out.update(rows_common=nr, t_mismatch=float(np.abs(a[:, 0] - b[:, 0]).max()) if nr else 0.0,
               first_diff_row=int(neq[0]) if len(neq) else None,
               first_diff_t=float(a[neq[0], 0]) if len(neq) else None)
    for name, c in CS.COLS.items():
        rel = np.abs(b[:, c] - a[:, c])/np.maximum(np.abs(a[:, c]), 1e-300)
        i = int(rel.argmax())
        out[name] = dict(max_rel=float(rel[i]), row=i, t=float(a[i, 0]))
    return out


def classify(orig, rerun):
    notes = []
    chunks = [str(r.name) for r in (orig, rerun) if (r / 'chunk_1').exists()]
    if chunks:
        notes.append('chunk_1 in %s: not classified as identical' % ', '.join(chunks))
    same_bytes = {n: read_bytes(orig, n) is not None and read_bytes(orig, n) == read_bytes(rerun, n) for n in TABLES}
    fo, fr = fail_files(orig), fail_files(rerun)
    same_fail = fo == fr
    same_stop_lines = stop_lines(orig) == stop_lines(rerun)
    so, sr = read_bytes(orig, 'exit_status'), read_bytes(rerun, 'exit_status')
    same_status = so is not None and so == sr
    ko, kr = stop_key(orig), stop_key(rerun)
    if all(same_bytes.values()) and same_fail and same_stop_lines and same_status and not chunks:
        cls = 'identical'
    elif ko[0] == kr[0] == 'stopped' and ko[2] and kr[2] and ko[3] == kr[3]:
        cls = 'same_stop'
    else:
        cls = 'different_stop'
    for k, (c, st, found, key) in (('orig', ko), ('rerun', kr)):
        if c == 'stopped' and not found:
            notes.append('%s: stopped, cause not found' % k)
    res = dict(cls=cls, notes=notes, same_bytes=same_bytes, fail_files_orig=sorted(fo), fail_files_rerun=sorted(fr),
               same_fail_files=same_fail, same_stop_lines=same_stop_lines, same_exit_status=same_status,
               orig=dict(cls=ko[0], exit_status=ko[1], found=ko[2]), rerun=dict(cls=kr[0], exit_status=kr[1],
                                                                                 found=kr[2]))
    for k, key in (('orig', ko[3]), ('rerun', kr[3])):
        if key is not None:
            res[k].update({x: key[x] for x in ('cause', 'step', 'stage', 'n_points')}, n_cells=len(key['cells']))
    if ko[3] is not None and kr[3] is not None:
        co, cr = set(map(tuple, ko[3]['cells'])), set(map(tuple, kr[3]['cells']))
        res.update(cells_only_orig=sorted(co - cr)[:20], cells_only_rerun=sorted(cr - co)[:20])
    res['cons'] = cons_diff(orig, rerun)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--orig', default=str(REPO / 'tests/SRMHD_COMP_ISOTH/runs/a6'))
    ap.add_argument('--rerun', default=str(REPO / 'tests/SRMHD_COMP_ISOTH/runs/a6_rerun'))
    ap.add_argument('--out')
    args = ap.parse_args()
    orig, rerun = Path(args.orig), Path(args.rerun)
    out = Path(args.out) if args.out else rerun / 'rerun_identity.json'
    res, missing = {}, []
    for p in sorted(rerun.glob('*/case.json')):
        cj = json.load(open(p))
        if 'rerun_of' not in cj:
            continue
        r = p.parent
        o = orig / r.name
        if not o.is_dir():
            missing.append(r.name)
            continue
        x = classify(o, r)
        if hashlib.md5((o / 'calliope.in').read_bytes()).hexdigest() != cj['rerun_of']['calliope_in_md5']:
            x['notes'].append('md5 of the original calliope.in differs from rerun_of.calliope_in_md5')
        x['rerun_div'] = cj.get('rerun_div')
        res[r.name] = x
        c = x['cons']
        print('  %-20s %-14s orig %s/%s rerun %s/%s; rows %s/%s, first diff row %s, max rel E %.3g rho_min %.3g '
              'W_max %.3g %s'
              % (r.name, x['cls'], x['orig'].get('cause'), x['orig'].get('step'), x['rerun'].get('cause'),
                 x['rerun'].get('step') if x['rerun']['cls'] == 'stopped' else x['rerun']['exit_status'],
                 c['rows_orig'], c['rows_rerun'], c.get('first_diff_row'),
                 c.get('E', {}).get('max_rel', float('nan')), c.get('rho_min', {}).get('max_rel', float('nan')),
                 c.get('W_max', {}).get('max_rel', float('nan')), '; '.join(x['notes'])), flush=True)
    counts = {k: sum(x['cls'] == k for x in res.values()) for k in ('identical', 'same_stop', 'different_stop')}
    out.write_text(json.dumps(dict(counts=counts, missing=missing, runs=res), indent=1))
    print('%d reruns: %s; without an original: %s' % (len(res), counts, missing or 'none'))
    sys.exit(1 if missing else 0)


if __name__ == '__main__':
    main()
