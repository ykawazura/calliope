#!/usr/bin/env python3
"""Inputs of the reruns of the stopped A6 runs of SRMHD_COMP_ISOTH (tests/SRMHD_COMP_ISOTH/README.md, A6,
#### 停止した実行の走らせ直し): each run of RERUNS starts again from its initial condition with out3d every T_A/D
in place of every T_A/4. Nothing else changes: dt, nstep, the dissipation, the ranks, the binary and the initial
condition are those of the original run, so the out3d records show the fields before the stop at finer times.

    python3 gen_a6_rerun.py [--orig DIR] [--out DIR2]
        (default tests/SRMHD_COMP_ISOTH/runs/a6 and tests/SRMHD_COMP_ISOTH/runs/a6_rerun)

writes, for each case of RERUNS,
  DIR2/<case>/calliope.in   DIR/<case>/calliope.in with the line of write_intvl_3D replaced
  DIR2/<case>/nproc         copied
  DIR2/<case>/case.json     DIR/<case>/case.json with write_intvl_3D and record_steps replaced and two keys added:
                            rerun_div (D) and rerun_of (the original run directory relative to the root of the
                            repository, the md5 of its calliope.in, the md5 of each file of its ic/, and the step,
                            stage and cause of its stop from analyze_a6.stop_info)
  not ic/: it is copied on TSUBAME from DIR/<case>/ic and checked with md5sum -c DIR2/ic.md5.
and DIR2/cases.txt (run directories relative to the root of the repository, by decreasing N^3 S, S the step at
which the original run stopped), DIR2/ic.md5 (rerun_of.ic_md5 of every case in the format of md5sum -c, the
paths DIR2/<case>/ic/<file> relative to the root of the repository) and DIR2/gates.json.

write_intvl_3D = (R + EPS) dt with R = 13 N f/D steps (dt = T_A/(13 N f) as in gen_a6.py). check_write_now writes
out3d after the step istep at which floor(tt/I) /= floor((tt + dt)/I), i.e. after the steps floor(k (R + EPS)),
k = 1, 2, ..., which are floor(k R) = (13 N f k)//D while frac(k R) + k EPS < 1 (frac(k R) <= 7/8 and k <= 2 D
<= 512 give at most 0.93). With the DELTA = 0.05 of gen_a6.py in place of EPS, the k-th record would come up to
ceil(0.05 k) steps late (26 steps at k = 2 D = 512).

Gates (exit 1, after writing everything, if one fails; the runs must not be submitted then):
  (a) calliope.in differs from DIR/<case>/calliope.in in the line of write_intvl_3D only, and its dt reads as dt
      of case.json;
  (b) the steps of gen_a6.record_sim(dt, nstep, write_intvl_3D) are {0} U {(13 N f k)//D <= nstep, k >= 1} U
      {nstep}, computed in integers;
  (c) case.json equals DIR/<case>/case.json except write_intvl_3D and record_steps (replaced) and rerun_div,
      rerun_of (added).
The original run must have stopped with a cause found (analyze_a6.status_of, stop_info); otherwise exit 1 as well.
Printed and stored in gates.json: the number of records at steps <= S - 1 (the records the rerun writes before
the step at which the original run stopped, if it follows the same trajectory).
Imports analyze_a6 (srmhd_ref, mpmath), so it runs on the local machine.
"""
import argparse
import hashlib
import json
import os
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
import analyze_a6 as A6       # noqa: E402
import gen_a6 as G6           # noqa: E402
import srmhd_case as C        # noqa: E402

STOPPED_1 = ['cold_A0.3_N32_f1', 'cold_A0.3_N64_f1', 'cold_A0.3_N64_f2', 'cold_A0.3_N128_f1']
STOPPED_2 = ['%s_A%g_N%d_f%d' % (s, A, N, f) for s in ('hot', 'cold') for A in (1.0, 2.0)
             for N, f in ((32, 1), (64, 1), (128, 1), (64, 2)) if f == 1 or A == 1.0]
RERUNS = {64: STOPPED_1, 256: STOPPED_2}     # D: cases (batch 1 at T_A/64, batch 2 at T_A/256)
EPS = 1e-4
RE_INTVL = re.compile(r'^(\s*write_intvl_3D\s*=\s*)\S+(.*)$')
RE_DT = re.compile(r'^\s*dt\s*=\s*(\S+)')


def md5(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def expected_steps(N, f, D, n):
    ks = range(1, D*n//(13*N*f) + 2)            # 13 N f k/D = n at k = 2 D
    return sorted({0, n} | {13*N*f*k//D for k in ks if 13*N*f*k//D <= n})


def make(orig, out, D):
    """Writes out/ for the original run directory orig; returns the gate record."""
    cj = json.load(open(orig / 'case.json'))
    N, f, dt, n = cj['N'], cj['f'], cj['dt'], cj['nstep']
    R = 13*N*f/D
    intvl = (R + EPS)*dt
    fails = []
    # the stop of the original run
    cls, st = A6.status_of(orig)
    found, notes, info = A6.stop_info(orig, st) if cls == 'stopped' else (False, ['class %s' % cls], {})
    if not (found and 'step' in info):
        fails.append('original run: %s, %s' % (cls, '; '.join(notes)))
    S = info.get('step')
    # calliope.in: replace the line, write, read back
    lines = (orig / 'calliope.in').read_text().splitlines(keepends=True)
    out.mkdir(parents=True)
    (out / 'calliope.in').write_text(''.join(RE_INTVL.sub(lambda m: m.group(1) + C.fmt(intvl) + m.group(2), ln)
                                             for ln in lines))
    new = (out / 'calliope.in').read_text().splitlines(keepends=True)
    diff = [i for i, (a, b) in enumerate(zip(lines, new)) if a != b]
    if not (len(new) == len(lines) and len(diff) == 1 and RE_INTVL.match(lines[diff[0]])
            and float(RE_INTVL.match(new[diff[0]]).group(0).split('=')[1].split()[0].replace('d', 'e')) == intvl):
        fails.append('(a) calliope.in: %d lines changed (%d and %d lines)' % (len(diff), len(lines), len(new)))
    dts = [float(d.group(1).replace('d', 'e').replace('D', 'e')) for d in map(RE_DT.match, new) if d]
    if dts != [dt]:
        fails.append('(a) dt of calliope.in %s, case.json %r' % (dts, dt))
    (out / 'nproc').write_bytes((orig / 'nproc').read_bytes())
    # record steps
    rec = sorted(set(G6.record_sim(dt, n, intvl)))
    exp = expected_steps(N, f, D, n)
    if rec != exp:
        bad = sorted(set(rec) ^ set(exp))
        fails.append('(b) record steps: %d simulated, %d expected, differ at %s' % (len(rec), len(exp), bad[:10]))
    # case.json: write, read back
    add = dict(rerun_div=D,
               rerun_of=dict(run=os.path.relpath(orig, REPO), calliope_in_md5=md5(orig / 'calliope.in'),
                             ic_md5={p.name: md5(p) for p in sorted((orig / 'ic').iterdir())},
                             stop_step=S, stop_stage=info.get('stage'), stop_cause=info.get('cause')))
    (out / 'case.json').write_text(json.dumps(dict(cj, write_intvl_3D=intvl, record_steps=rec, **add), indent=1))
    back = json.load(open(out / 'case.json'))
    kept = set(cj) - {'write_intvl_3D', 'record_steps'}
    if not (set(back) == set(cj) | set(add) and all(back[k] == cj[k] for k in kept)
            and back['write_intvl_3D'] == intvl and back['record_steps'] == rec and back['rerun_div'] == D):
        fails.append('(c) case.json')
    before = sum(s <= S - 1 for s in rec) if S else None
    return dict(case=cj['case'], D=D, R=R, write_intvl_3D=intvl, n_records=len(rec), stop_step=S,
                stop_cause=info.get('cause'), records_before_stop=before, cost=N**3*(S or n), N=N, f=f,
                ic_md5=add['rerun_of']['ic_md5'], gate_fails=fails)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--orig', default=str(REPO / 'tests/SRMHD_COMP_ISOTH/runs/a6'))
    ap.add_argument('--out', default=str(REPO / 'tests/SRMHD_COMP_ISOTH/runs/a6_rerun'))
    args = ap.parse_args()
    orig, out = Path(args.orig).resolve(), Path(args.out).resolve()
    if out.exists() and any(out.iterdir()):
        sys.exit('%s exists and is not empty' % out)
    recs = []
    for D, cases in RERUNS.items():
        for c in cases:
            r = make(orig / c, out / c, D)
            recs.append(r)
            print('  %-20s D %3d R %6.3f intvl %.17g records %3d, %3d before step S = %s (%s) %s'
                  % (c, D, r['R'], r['write_intvl_3D'], r['n_records'], r['records_before_stop'] or 0,
                     r['stop_step'], r['stop_cause'], '; '.join(r['gate_fails'])), flush=True)
    recs.sort(key=lambda r: -r['cost'])
    (out / 'cases.txt').write_text('\n'.join(os.path.relpath(out / r['case'], REPO) for r in recs) + '\n')
    (out / 'ic.md5').write_text(''.join('%s  %s\n' % (h, os.path.relpath(out / r['case'] / 'ic' / name, REPO))
                                        for r in recs for name, h in sorted(r['ic_md5'].items())))
    (out / 'gates.json').write_text(json.dumps(dict(EPS=EPS, runs=recs), indent=1))
    for N in (128, 64, 32):
        rr = [r for r in recs if r['N'] == N]
        print('N = %3d: %2d runs, %5d steps to the original stops, %.4g cell-steps'
              % (N, len(rr), sum(r['stop_step'] or 0 for r in rr), sum(r['cost'] for r in rr)))
    nfail = sum(len(r['gate_fails']) for r in recs)
    print('%d runs, gate failures: %d' % (len(recs), nfail))
    sys.exit(1 if nfail else 0)


if __name__ == '__main__':
    main()
