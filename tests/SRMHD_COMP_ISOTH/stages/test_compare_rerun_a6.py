#!/usr/bin/env python3
"""Check compare_rerun_a6.py on fabricated run directories (no Calliope run).

    python3 test_compare_rerun_a6.py WORK        (WORK: an empty or absent directory)

The tables are random rows (conservation.dat with 27 columns, t = i dt in column 1; cfl.dat with 7; budget.dat with
20) written by test_analyze_a4a5.savetab; the stops are written by test_analyze_a6.stop_files (a recovery failure
at 3 points in two files, a closure failure at 1 point, a non-finite value with two "invalid state" lines) at step
STOP = 9, with the tables to step STOP - 1. Pairs WORK/orig/<name>, WORK/rerun/<name> (expected class):
  rec_copy, clo_copy, nan_copy   the rerun is a copy (identical)
  rec_pert, clo_pert, nan_pert   the copy with one value of conservation.dat (row 5, column E) times 1 + 1e-14
                                 (same_stop; that difference recorded at E, row 5, 0 in the other columns)
  rec_chunk                      the copy with an empty chunk_1 (same_stop, with a note)
  rec_step                       the stop at step 10 with the tables to step 9 (different_stop; no differing row)
  rec_abort                      the copy with the step of the ABORT line changed only (different_stop; the
                                 cause of the rerun not found)
  rec_cell, nan_cell             one cell of a failure file or of an "invalid state" line changed, the tables
                                 equal (different_stop; that cell in cells_only_orig and cells_only_rerun)
  rec_exit0                      the rerun completed (exit 0, all rows) (different_stop)
The command line is run on WORK (counts, classes as above, the md5 note for a wrong rerun_of.calliope_in_md5,
exit 0), and again with a rerun without an original (exit 1, listed as missing).
Exit code 0 only if every check passes.
"""
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check_stop_a6 as CS         # noqa: E402
import compare_rerun_a6 as CR      # noqa: E402
import test_analyze_a4a5 as TA     # noqa: E402
import test_analyze_a6 as TA6      # noqa: E402

NROW, DT = 16, 0.01
RNG = np.random.default_rng(20261204)
CONS = RNG.uniform(0.5, 1.5, (NROW, 27))
CONS[:, 0] = DT*np.arange(NROW)
CFL = RNG.uniform(0.5, 1.5, (NROW, 7))
CFL[:, 0] = CONS[:, 0]
BUD = RNG.uniform(-1, 1, (NROW, 20))
BUD[:, 0] = CONS[:, 0]
PERT = (5, CS.COLS['E'], 1e-14)
FAILS = []


def check(name, ok, detail=''):
    print('  %-62s %s  %s' % (name, 'PASS' if ok else 'FAIL', detail), flush=True)
    if not ok:
        FAILS.append(name)


def make_run(run, kind, stop=None):
    """A run stopped at step stop (default TA6.STOP) by kind ('rec', 'clo', 'nan'), or completed ('exit0')."""
    run.mkdir(parents=True)
    (run / 'calliope.in').write_text('&fake\n/\n')
    if kind == 'exit0':
        n = NROW
        (run / 'exit_status').write_text('exit 0\n')
        (run / 'calliope.out.std').write_text(' fake run\nwall 1 s\n')
    else:
        old, TA6.STOP = TA6.STOP, stop or TA6.STOP
        try:
            n = TA6.STOP
            TA6.stop_files(run, None, dict(cons=CONS), kind)
        finally:
            TA6.STOP = old
        (run / 'exit_status').write_text('exit 1\n')
    TA.savetab(run / 'conservation.dat', CONS[:n])
    TA.savetab(run / 'cfl.dat', CFL[:n - 1])
    TA.savetab(run / 'budget.dat', BUD[:n - 1])


def replace(path, old, new):
    s = path.read_text()
    assert s.count(old) == 1, (path, old)
    path.write_text(s.replace(old, new))


def build(work):
    """WORK/orig/<name> and WORK/rerun/<name>; returns the expected classes."""
    o, r = work / 'orig', work / 'rerun'
    exp = {}
    for kind in ('rec', 'clo', 'nan'):
        for v in ('copy', 'pert'):
            name = '%s_%s' % (kind, v)
            make_run(o / name, kind)
            shutil.copytree(o / name, r / name)
            exp[name] = 'identical' if v == 'copy' else 'same_stop'
            if v == 'pert':
                c = CONS[:TA6.STOP].copy()
                c[PERT[0], PERT[1]] *= 1 + PERT[2]
                TA.savetab(r / name / 'conservation.dat', c)
    make_run(o / 'rec_chunk', 'rec')
    shutil.copytree(o / 'rec_chunk', r / 'rec_chunk')
    (r / 'rec_chunk' / 'chunk_1').mkdir()
    exp['rec_chunk'] = 'same_stop'
    make_run(o / 'rec_step', 'rec')
    make_run(r / 'rec_step', 'rec', stop=TA6.STOP + 1)
    make_run(o / 'rec_abort', 'rec')
    shutil.copytree(o / 'rec_abort', r / 'rec_abort')
    replace(r / 'rec_abort' / 'calliope.out.std', '(step %10d, stage  2); see' % TA6.STOP,
            '(step %10d, stage  2); see' % (TA6.STOP + 1))
    make_run(o / 'rec_cell', 'rec')
    shutil.copytree(o / 'rec_cell', r / 'rec_cell')
    replace(r / 'rec_cell' / 'recovery_fail_p000000.dat', '%7d%7d%7d' % (1, 2, 3), '%7d%7d%7d' % (1, 2, 4))
    make_run(o / 'nan_cell', 'nan')
    shutil.copytree(o / 'nan_cell', r / 'nan_cell')
    replace(r / 'nan_cell' / 'calliope.out.std', '(%8d,%8d,%8d)' % (4, 5, 6), '(%8d,%8d,%8d)' % (4, 5, 7))
    make_run(o / 'rec_exit0', 'rec')
    make_run(r / 'rec_exit0', 'exit0')
    for name in ('rec_step', 'rec_abort', 'rec_cell', 'nan_cell', 'rec_exit0'):
        exp[name] = 'different_stop'
    for name in exp:
        md5 = CR.hashlib.md5((o / name / 'calliope.in').read_bytes()).hexdigest()
        if name == 'rec_cell':
            md5 = '0'*32
        (r / name / 'case.json').write_text(json.dumps(dict(case=name, rerun_div=64, rerun_of=dict(
            run='orig/' + name, calliope_in_md5=md5))))
    return exp


def main():
    work = Path(sys.argv[1]).resolve()
    if work.exists() and any(work.iterdir()):
        sys.exit('%s exists and is not empty' % work)
    work.mkdir(parents=True, exist_ok=True)
    exp = build(work)
    o, r = work / 'orig', work / 'rerun'
    res = {}
    for name, cls in exp.items():
        res[name] = x = CR.classify(o / name, r / name)
        check('%s: class %s' % (name, cls), x['cls'] == cls, '%s; %s' % (x['cls'], '; '.join(x['notes'])))

    for name in ('rec_pert', 'clo_pert', 'nan_pert'):
        c = res[name]['cons']
        e = c['E']
        others = max(v['max_rel'] for k, v in c.items() if k in CS.COLS and k != 'E')
        check('%s: E max_rel about 1e-14 at row 5, t, 0 elsewhere' % name,
              0.5e-14 < e['max_rel'] < 2e-14 and e['row'] == PERT[0] and e['t'] == CONS[PERT[0], 0] and others == 0
              and c['first_diff_row'] == PERT[0] and c['first_diff_t'] == CONS[PERT[0], 0] and c['t_mismatch'] == 0
              and c['rows_common'] == c['rows_orig'] == c['rows_rerun'] == TA6.STOP,
              'E %.3g row %d, others %.3g, first diff %s' % (e['max_rel'], e['row'], others, c['first_diff_row']))
    for name in ('rec_copy', 'clo_copy', 'nan_copy'):
        x = res[name]
        check('%s: no difference, keys of the stop' % name,
              x['cons']['first_diff_row'] is None and all(x['same_bytes'].values()) and x['same_fail_files']
              and x['same_stop_lines'] and x['orig']['cause'] == {'rec': 'recovery', 'clo': 'closure',
                                                              'nan': 'invalid_state'}[name[:3]]
              and x['orig']['step'] == TA6.STOP and x['orig']['n_cells'] == {'rec': 3, 'clo': 1, 'nan': 2}[name[:3]],
              '%s step %s cells %s' % (x['orig']['cause'], x['orig']['step'], x['orig']['n_cells']))
    x = res['rec_chunk']
    check('rec_chunk: note of chunk_1', any('chunk_1' in n for n in x['notes']) and all(x['same_bytes'].values()),
          '; '.join(x['notes']))
    x = res['rec_step']
    check('rec_step: steps 9 and 10, rows 9 and 10, no differing row',
          x['orig']['step'] == TA6.STOP and x['rerun']['step'] == TA6.STOP + 1 and x['cons']['rows_orig'] == TA6.STOP
          and x['cons']['rows_rerun'] == TA6.STOP + 1 and x['cons']['first_diff_row'] is None
          and not x['same_bytes']['conservation.dat'],
          'steps %s %s rows %s %s' % (x['orig']['step'], x['rerun']['step'], x['cons']['rows_orig'],
                                      x['cons']['rows_rerun']))
    x = res['rec_abort']
    check('rec_abort: ABORT lines differ, cause of the rerun not found',
          not x['same_stop_lines'] and x['rerun']['found'] is False and any('rerun: stopped, cause not found' in n
                                                                        for n in x['notes']), '; '.join(x['notes']))
    for name, a, b in (('rec_cell', (1, 2, 3), (1, 2, 4)), ('nan_cell', (4, 5, 6), (4, 5, 7))):
        x = res[name]
        check('%s: %s only in orig, %s only in rerun' % (name, a, b),
              [tuple(c) for c in x['cells_only_orig']] == [a] and [tuple(c) for c in x['cells_only_rerun']] == [b],
              '%s %s' % (x['cells_only_orig'], x['cells_only_rerun']))
    x = res['rec_exit0']
    check('rec_exit0: rerun complete, all rows', x['rerun']['cls'] == 'complete'
          and x['cons']['rows_rerun'] == NROW and x['cons']['first_diff_row'] is None, str(x['rerun']))

    cmd = [sys.executable, str(HERE / 'compare_rerun_a6.py'), '--orig', str(o), '--rerun', str(r)]
    p = subprocess.run(cmd + ['--out', str(work / 'id1.json')], capture_output=True, text=True)
    j = json.load(open(work / 'id1.json')) if (work / 'id1.json').exists() else {}
    cnt = {k: sum(v == k for v in exp.values()) for k in ('identical', 'same_stop', 'different_stop')}
    check('command line: exit 0, counts, classes', p.returncode == 0 and j.get('counts') == cnt and not j['missing']
          and all(j['runs'][k]['cls'] == v for k, v in exp.items()), '%s %s' % (j.get('counts'), p.stderr[-300:]))
    check('command line: md5 note on rec_cell only',
          [k for k, v in j.get('runs', {}).items() if any('md5' in n for n in v['notes'])] == ['rec_cell'])
    (r / 'zz_noorig').mkdir()
    (r / 'zz_noorig' / 'case.json').write_text(json.dumps(dict(case='zz_noorig', rerun_of=dict(run='x'))))
    p = subprocess.run(cmd + ['--out', str(work / 'id2.json')], capture_output=True, text=True)
    j = json.load(open(work / 'id2.json')) if (work / 'id2.json').exists() else {}
    check('command line: a rerun without an original gives exit 1', p.returncode == 1
          and j.get('missing') == ['zz_noorig'] and j.get('counts') == cnt, '%s %s' % (p.returncode, j.get('missing')))

    print('%d failures' % len(FAILS) + (': ' + '; '.join(FAILS) if FAILS else ''))
    sys.exit(1 if FAILS else 0)


if __name__ == '__main__':
    main()
