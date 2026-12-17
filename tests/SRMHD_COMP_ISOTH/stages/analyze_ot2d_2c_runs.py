#!/usr/bin/env python3
"""Native run and raw snapshot gates for the exploratory SR-only OT2D pilot.

No solver is started. Run scientific Python only in the isolated TSUBAME
environment. Fixed references are mandatory; runtime IC regeneration is absent.
The accepted records are the native, gapped Fourier records, including the
verified duplicate terminal record. Scientific accuracy is not assessed.
"""
import argparse
import hashlib
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gen_ot2d_2c as Q  # noqa: E402
import analyze_ot2d_2b_runs as R  # noqa: E402
import analyze_ot2d_parent_calib as U  # noqa: E402
import check_reg_stage_stats as RS  # noqa: E402
import gen_ic as G  # noqa: E402
import srmhd_case as C  # noqa: E402
import srmhd_rhs3d as S3  # noqa: E402
import stop_v2 as V  # noqa: E402
from check_stop_a6 import Stop as StateStop  # noqa: E402

SCHEMA = 'ot2d-2c-native-run-v1'
POSTCHECK = 'postcheck_2c.json'
TOL_REL, TOL_TIME_DT, TOL_DIVB = 1e-12, 1e-9, 1e-12
RE_STEPS = re.compile(r'^\s*# of steps advanced\s+(\d+)\s*$', re.M)
FLOAT_TOKEN = r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][+-]?\d+)?'


def parse_failure(text, exit_status='', *, complete=False):
    """Read native failure provenance, without inventing a stage time.

    Recovery point records start with step and stored tt; the shorter closure
    stderr record has stage only. Missing native times remain unknown. A
    walltime marker is distinguished from a termination-file marker and from
    an unspecified shared-runner ``incomplete`` status.
    """
    raw, observations, input_read_warnings = [], [], []
    for line in text.splitlines():
        low = line.lower()
        # force_common prints this for either namelist read without aborting.
        # Only independently verified completion makes it a nonfatal notice;
        # the log cannot identify the missing group or its iostat value.
        if complete and low.strip() == 'reading force_parameters failed':
            input_read_warnings.append(line[:500])
            continue
        if not any(s in low for s in ('invalid state at t', 'failure', 'failed', 'abort:',
                                      'wall time has exceeded', 'termination file has been detected',
                                      'this run is stopped', 'stage=')):
            continue
        raw.append(line[:500])
        cause, step, stage, time = None, None, None, None
        match = re.search(r'invalid state at t\s*=\s*('+FLOAT_TOKEN+r')\s*,\s*step\s+(\d+)\s*,\s*stage\s+(\d+)', line, re.I)
        if match:
            cause, step, stage = 'invalid_state', int(match[2]), int(match[3])
            value = float(match[1].replace('D', 'E').replace('d', 'e'))
            time = value if math.isfinite(value) else None
        elif 'invalid state at t' in low:
            cause = 'invalid_state'
        elif 'recovery' in low and ('failed' in low or 'failure' in low):
            cause = 'recovery_failure'
        elif 'closure' in low and ('failed' in low or 'failure' in low):
            cause = 'closure_failure'
        elif 'wall time has exceeded' in low:
            cause = 'walltime_limit'
        elif 'termination file has been detected' in low:
            cause = 'termination_file'
        elif 'abort:' in low and ('non-finite' in low or 'nonfinite' in low or 's_abort' in low):
            cause = 'nonfinite_or_s_abort'
        elif 'abort:' in low:
            cause = 'native_abort'
        if cause is None:
            cause = 'unknown_native_failure'
        match = re.search(r'\bstep\s*(?:=\s*)?(\d+)\s*[,)]?\s*stage\s*(?:=\s*)?(\d+)', line, re.I)
        if match:
            step, stage = int(match[1]), int(match[2])
        if cause == 'recovery_failure':
            match = re.search(r'recovery failure\s*\(stage\s+(\d+)\)\s*:\s*(\d+)\s+('+FLOAT_TOKEN+r')', line, re.I)
            if match:
                stage, step = int(match[1]), int(match[2])
                value = float(match[3].replace('D', 'E').replace('d', 'e'))
                time = value if math.isfinite(value) else None
        if stage is None:
            match = re.search(r'\bstage\s*(?:=\s*)?(\d+)', line, re.I)
            if match:
                stage = int(match[1])
        observations.append(dict(cause=cause, step=step, stage=stage, reported_native_time=time))
    if not complete and text and not raw:
        raw = [line[:500] for line in text.splitlines()[-20:]]
    priority = dict(invalid_state=0, recovery_failure=1, closure_failure=2, nonfinite_or_s_abort=3,
                    walltime_limit=4, termination_file=5, native_abort=6, unknown_native_failure=7)
    cause = min((o['cause'] for o in observations), key=lambda c: priority[c]) if observations else \
        ('incomplete_unspecified' if exit_status == 'incomplete' else
         ('unknown_native_failure' if not complete and (text or exit_status) else None))
    related = [o for o in observations if o['cause'] == cause]
    def first(key):
        return next((o[key] for o in related if o[key] is not None), None)
    time = first('reported_native_time')
    return dict(cause=cause, step=first('step'), stage=first('stage'), reported_native_time=time,
                time_origin='native_log_stored_tt' if time is not None else 'unknown',
                observations=observations, raw_lines=raw,
                input_read_warnings=input_read_warnings)


def reference_options(reference_manifest, reference_sha256):
    if reference_manifest is None or not isinstance(reference_sha256, str) or \
            re.fullmatch('[0-9a-f]{64}', reference_sha256) is None:
        raise ValueError('a reference manifest and its lowercase SHA256 pin are required')


def digest(path):
    return hashlib.md5(Path(path).read_bytes()).hexdigest()


def regular(path):
    path = Path(path)
    if path.is_symlink() or not path.is_file():
        raise ValueError('missing or symlinked file: '+path.name)
    return path


def state_hashes(path):
    return {p.name: digest(regular(p)) for p in sorted(Path(path).iterdir())}


def canonical_case(run, *, protocol=Q):
    run = Path(run)
    if run.is_symlink() or not run.is_dir():
        raise ValueError('run must be a plain directory')
    cj = json.loads(regular(run/'case.json').read_text())
    expected = protocol.expected_case(cj['N'], cj['eps'])
    identity = Q.case_name(cj['N'], cj['eps']) if protocol is Q else expected['case']
    if run.name != identity:
        raise ValueError('case directory differs from the canonical identity')
    # Canonical metadata has no numerical fitting tolerance.
    for key, value in expected.items():
        if json.dumps(cj.get(key), sort_keys=True, allow_nan=False) != json.dumps(value, sort_keys=True, allow_nan=False):
            raise ValueError('canonical metadata differs: '+key)
    return cj, expected


def input_check(run, cj, canonical, *, protocol=Q):
    notes, detail = [], {}
    wanted = U.parse_namelist(C.render(protocol.namelist(canonical)))
    actual = U.parse_namelist(regular(run/'calliope.in').read_text())
    executed = U.parse_namelist(regular(run/'calliope_run.in').read_text())
    notes.extend(U.input_changes(actual, wanted, set()))
    notes.extend('executed '+s for s in U.input_changes(executed, wanted, {('terminate', 'max_wall_time')}))
    wall = executed.get('terminate', {}).get('max_wall_time')
    if isinstance(wall, bool) or not isinstance(wall, (int, float)) or not math.isfinite(wall) or wall <= 0:
        notes.append('executed wall limit is not finite and positive')
    if regular(run/'nproc').read_text().strip() != '4' or \
            regular(run/'exe').read_text().strip() != canonical['exe']:
        notes.append('nproc or executable differs from the canonical NP4 setup')
    detail['binary_md5'] = protocol.binary_digest(canonical['exe'])
    if detail['binary_md5'] != canonical['exe_md5']:
        notes.append('actual executable MD5 differs')
    detail['calliope_in_md5'] = digest(run/'calliope.in')
    if detail['calliope_in_md5'] != cj.get('calliope_in_md5'):
        notes.append('input hash differs from generation metadata')
    gates = cj.get('gates', {})
    required = ('pass_', 'finite', 'recovery', 'readback_equal', 'independent_generation_equal', 'mpi_layout', 'initial_cfl')
    if protocol is not Q:
        required = protocol.generation_gate_names(cj)
    if any(gates.get(k) is not True for k in required) or gates.get('fails', []) != [] or \
            gates.get('schedule', {}).get('pass_') is not True:
        notes.append('generation gates failed')
    return dict(pass_=not notes, notes=notes, **detail)


def _state(run, canonical, location):
    path = run/location
    if path.is_symlink() or not path.is_dir():
        raise ValueError('state directory missing or symlinked')
    names = {n+'.dat' for n in G.NAMES}|{'time.dat'}
    if {p.name for p in path.iterdir()} != names:
        raise ValueError('state file set differs')
    hashes = state_hashes(path)
    g, _ = Q.model(canonical)
    size = g.nkx*g.nkz*g.nky*16
    if any((path/(n+'.dat')).stat().st_size != size for n in G.NAMES):
        raise ValueError('state field must contain one complete record')
    text = regular(path/'time.dat').read_text().splitlines()
    if len(text) != 2 or text[0].split() != ['tt', 'tst']:
        raise ValueError('restart time header or row count differs')
    values = np.asarray([float(s.replace('D', 'E').replace('d', 'e')) for s in text[1].split()])
    expected = 0. if location == 'ic' else Q.step_times(canonical)[-1]
    if values.shape != (2,) or not np.isfinite(values).all() or \
            not np.all(np.abs(values-expected) <= TOL_TIME_DT*canonical['dt']):
        raise ValueError('restart tt or tsc differs from the scheduled endpoint')
    lk, sk, bk, _ = G.read_restart(str(path), g)
    return np.asarray([lk]+list(sk)+list(bk)), dict(hashes=hashes, time=values, record_bytes=size)


def read_out3d(run, canonical):
    """Return native times, raw states, and hash/layout proof; never deduplicate.

    Gap contents are deliberately ignored. Packed streams are rejected.
    Only the final two records may have equal times, and their bytes must
    agree. Source offsets are 2*r*record_bytes, x fastest, then z, then y.
    """
    run = Path(run)
    if any(run.glob('chunk_*')):
        raise ValueError('chunks are outside the pilot protocol')
    path = run/'out3d'
    if path.is_symlink() or not path.is_dir():
        raise ValueError('out3d missing or symlinked')
    names = {n+'.dat' for n in G.NAMES}|{'time.dat'}
    if {p.name for p in path.iterdir()} != names:
        raise ValueError('out3d file set differs')
    rows = regular(path/'time.dat').read_text().splitlines()
    parsed = []
    for row in rows:
        words = row.split()
        if len(words) != 2:
            raise ValueError('out3d time must have exactly two columns and no header')
        parsed.append([float(s.replace('D', 'E').replace('d', 'e')) for s in words])
    times = np.asarray(parsed, dtype=float)
    expected = np.asarray(Q.scheduled_times(canonical), dtype=float)
    nr = canonical['expected_out3d_records']
    if expected.shape == (nr,):
        expected = np.column_stack((expected, expected))
    if expected.shape != (nr, 2) or times.shape != (nr, 2) or not np.isfinite(times).all() or \
            not np.all(np.abs(times-expected) <= TOL_TIME_DT*canonical['dt']):
        raise ValueError('out3d times differ from the exact scheduled records')
    if not np.all(np.diff(times[:-1, 0]) > 0) or not np.array_equal(times[-2], times[-1]):
        raise ValueError('only the exact terminal duplicate is permitted')
    N = canonical['N']
    shape, size = (N, 2, N//2+1), 16*N*2*(N//2+1)
    fields = []
    hashes = {'time.dat': digest(path/'time.dat')}
    for name in G.NAMES:
        p = regular(path/(name+'.dat'))
        if p.stat().st_size != (2*nr-1)*size:
            raise ValueError('out3d field has packed, incomplete or extra records: '+name)
        hashes[p.name] = digest(p)
        disk = np.memmap(p, dtype='<c16', mode='r').reshape(2*nr-1, shape[2], shape[1], shape[0])
        records = np.asarray(disk[::2]).transpose(0, 3, 2, 1).copy()
        if not np.isfinite(records).all():
            raise ValueError('nonfinite out3d coefficients: '+name)
        if records[-1].tobytes() != records[-2].tobytes():
            raise ValueError('terminal duplicate field differs bytewise: '+name)
        fields.append(records)
    states = np.stack(fields, axis=1)
    return times, states, dict(hashes=hashes, record_bytes=size, raw_records=nr, unique_records=nr-1,
                              duplicate_records=[nr-1], steps=canonical['expected_output_steps'],
                              layout='native complex128; Fortran x,z,y; offset=2*r*record_bytes')


def recover_frame(canonical, state, *, tt, tsc, M0):
    """Recover a raw evolved state, with no extra filtering or projection.

    Invalid input raises ValueError before any fields escape to diagnostics.
    The independently implemented native nit_mean is checked for bounds
    separately; its numerical value is never matched to Python recovery.
    """
    N = canonical['N']
    state = np.asarray(state)
    if state.shape != (7, N, 2, N//2+1) or state.dtype != np.dtype('complex128') or not np.isfinite(state).all():
        raise ValueError('invalid raw Fourier state shape, dtype or finite status')
    if not all(math.isfinite(t) for t in (tt, tsc, M0)) or M0 <= 0:
        raise ValueError('invalid frame time or reference mass')
    g, m = Q.model(canonical)
    try:
        with np.errstate(over='raise', invalid='raise', divide='raise', under='ignore'):
            p = m.prim(state)
            keys = ('w', 'rho', 'v', 'B', 'D', 'W')
            if not all(np.isfinite(p[k]).all() for k in keys) or not np.all(p['rho'] > 0) or not np.all(p['D'] > 0) \
                    or not np.all(p['W'] >= 1) or not np.all(np.sum(p['v']**2, axis=0) < 1):
                raise ValueError('invalid recovered density, Lorentz factor or velocity')
            if np.max(np.abs(p['w'][0])) > Q.namelist(canonical)['numerics_parameters']['s_abort']:
                raise ValueError('stored density variable exceeds canonical s_abort')
            row = R._native_row(canonical, g, m, p, tt, M0)
            if not np.isfinite(row).all() or not np.all((row[25:27] >= 0)&(row[25:27] <= TOL_DIVB)):
                raise ValueError('recovered magnetic divergence is invalid')
            fields = dict(rho=p['rho'].copy(), W=p['W'].copy(), lnrho=np.log(p['rho']),
                          velocity=p['v']/canonical['eps'],
                          magnetic=p['B']/(canonical['eps']*math.sqrt(canonical['sr_h'])))
            if not all(np.isfinite(a).all() for a in fields.values()):
                raise ValueError('scaled recovered fields are nonfinite')
    except (S3.MapError, StateStop, FloatingPointError, OverflowError) as err:
        raise ValueError('stored-state recovery failed: '+str(err)[:180]) from err
    return fields, V.jf(dict(pass_=True, tt=tt, tsc=tsc, t_parent=tt*canonical['eps'], native_cons=row,
                             rho_min=float(p['rho'].min()), rho_max=float(p['rho'].max()),
                             W_max=float(p['W'].max()), recovery=True, finite=True))


def table_checks(run, canonical, initial_row, final_row):
    notes, checks, tables = [], {}, {}
    dt, n = canonical['dt'], canonical['nstep']
    timeline = np.asarray(Q.step_times(canonical))
    for name, cols in {'conservation.dat': 27, 'cfl.dat': 7, 'reg.dat': 6, 'budget.dat': 22}.items():
        a = np.atleast_2d(np.loadtxt(regular(run/name)))
        nr = n+(name == 'conservation.dat')
        checks[name] = dict(rows=len(a), columns=a.shape[1], md5=digest(run/name))
        if a.shape != (nr, cols) or not np.isfinite(a).all():
            notes.append(name+': wrong shape or nonfinite values')
            continue
        if not np.all(np.abs(a[:, 0]-timeline[:nr]) <= TOL_TIME_DT*dt):
            notes.append(name+': time differs from the sequential fixed-step schedule')
        if not np.all(np.abs(a[:, 1]-dt) <= TOL_REL*dt):
            notes.append(name+': dt changed')
        tables[name] = a
    cons = tables.get('conservation.dat')
    if cons is not None:
        for name, got, want in (('initial', cons[0], initial_row), ('terminal', cons[-1], final_row)):
            check = R.compare_endpoint(got, want, 'sr', name, initial_reference=initial_row)
            checks[name+'_conservation'] = check
            if not check['pass_']:
                notes.append(name+' conservation physical columns differ')
        num = Q.namelist(canonical)['numerics_parameters']
        nit = R.iteration_checks(cons, math.prod(canonical['grid']), num['rec_maxit'])
        checks['iterations'] = nit
        if not nit['pass_']:
            notes.append('native recovery iteration bounds or exact mean granularity fail')
        if not np.all(cons[:, 17:21] > 0) or not np.all(cons[:, 21] >= 1) or \
                not np.all((cons[:, 22] >= 0)&(cons[:, 22] < 1)):
            notes.append('native density or subluminal bounds fail')
        if not np.all((cons[:, 25:27] >= 0)&(cons[:, 25:27] <= TOL_DIVB)):
            notes.append('native magnetic divergence exceeds the solenoidal condition')
    cfl = tables.get('cfl.dat')
    if cfl is not None:
        adv = canonical['dt_adv']
        if not np.all(np.abs(cfl[:, 2]-adv) <= TOL_REL*adv) or not np.all((cfl[:, 1] > 0)&(cfl[:, 1] <= cfl[:, 2])):
            notes.append('causal x/y time-step bound differs or is exceeded')
    reg = tables.get('reg.dat')
    if reg is not None:
        bound = canonical['dt_reg']
        if not np.all(np.abs(reg[:, 2]-bound) <= TOL_REL*bound) or not np.all(reg[:, 1] <= reg[:, 2]):
            notes.append('regularization time-step bound differs or is exceeded')
        if not np.all((reg[:, 3] >= 0)&(reg[:, 3] <= 1+TOL_REL)) or \
                not np.all((reg[:, 4] >= 0)&(reg[:, 4] <= 1)) or not np.all(reg[:, 5] >= 0):
            notes.append('stage-1 RJD observation has invalid ratio, fraction or magnitude')
    return dict(pass_=not notes, notes=notes, checks=checks), tables


def stats_check(text, canonical):
    values = RS.parse_stage_stats(text)
    calls = 3*canonical['nstep']
    good = values['reg_on'] is True and values['calls'] == calls and values['invalid_calls'] == 0 and \
        0 <= values['active_calls'] <= calls and 0 <= values['max_nu_ratio'] <= 1+TOL_REL
    return dict(pass_=bool(good), values=values, notes=[] if good else ['native all-stage RJD summary is invalid'])


def check_run(run, *, reference_manifest, reference_sha256, protocol=Q):
    reference_options(reference_manifest, reference_sha256)
    run = Path(run)
    result = dict(schema=getattr(protocol, 'RUN_SCHEMA', SCHEMA), case=run.name, pass_=False, notes=[], classification='reported_only',
                  scientific_verdict='not_assessed', input={}, initial={}, tables={}, stats={},
                  ic={}, restart={}, out3d={}, frames=[], native_status=dict(state='not_run'))
    notes = result['notes']
    try:
        protocol.read_reference_manifest(reference_manifest, reference_sha256)
        cj, canonical = canonical_case(run, protocol=protocol)
        result.update(N=canonical['N'], eps=canonical['eps'], code='sr', canonical=canonical)
        text = regular(run/'calliope.out.std').read_text(errors='replace') if (run/'calliope.out.std').exists() else ''
        status = regular(run/'exit_status').read_text().strip() if (run/'exit_status').exists() else ''
        steps = RE_STEPS.findall(text)
        complete = status == 'exit 0' and len(steps) == 1 and int(steps[0]) == canonical['nstep']
        output_present = any((run/name).exists() for name in
                             ('conservation.dat', 'cfl.dat', 'reg.dat', 'budget.dat', 'out3d', 'restart'))
        state = 'complete' if complete else ('incomplete_or_failed' if text or status else
                                            ('missing_status_with_outputs' if output_present else 'not_run'))
        failure = parse_failure(text, status, complete=complete)
        result['native_status'] = dict(state=state, exit_status=status, advanced_steps=[int(s) for s in steps],
                                       failure=failure, failure_lines=failure['raw_lines'])
        if not complete:
            notes.append('normal completion of all planned steps is not verified')
        wanted, initial, ref = protocol.load_reference(run, canonical, reference_manifest, reference_sha256)
        inp = input_check(run, cj, canonical, protocol=protocol)
        inp['reference'] = dict(manifest_sha256=reference_sha256, detail=ref)
        result['input'] = inp
        notes.extend(inp['notes'])
        if any(run.glob('chunk_*')):
            notes.append('chunked execution is outside the pilot protocol')
        if complete:
            stats = stats_check(text, canonical)
            result['stats'] = stats
            notes.extend(stats['notes'])
        if notes:
            return V.jf(result)
        observed_names = ('calliope.in', 'calliope_run.in', 'case.json', 'nproc', 'exe',
                          'exit_status', 'calliope.out.std', 'conservation.dat', 'cfl.dat', 'reg.dat', 'budget.dat')
        observed = {name: digest(regular(run/name)) for name in observed_names}
        result['observed_file_md5'] = observed
        if initial.get('pass_') is not True:
            raise ValueError('frozen generation initial gates failed')
        ui, ic = _state(run, canonical, 'ic')
        if ic['hashes'] != cj.get('ic_md5') or not R.same_state_bytes(ui, wanted):
            raise ValueError('actual IC differs bytewise from the fixed reference')
        M0 = initial['initial_cons'][2]
        _, first = recover_frame(canonical, ui, tt=0., tsc=0., M0=M0)
        uf, end = _state(run, canonical, 'restart')
        _, last = recover_frame(canonical, uf, tt=end['time'][0], tsc=end['time'][1], M0=M0)
        ic.update(first)
        end.update(last)
        result['initial'] = dict(pass_=True, origin='frozen_generation_metadata', diagnostics=initial)
        result['ic'], result['restart'] = ic, end
        tabs, tables = table_checks(run, canonical, np.asarray(first['native_cons']), np.asarray(last['native_cons']))
        result['tables'] = tabs
        notes.extend(tabs['notes'])
        times, states, odetail = read_out3d(run, canonical)
        result['out3d'] = odetail
        if not R.same_state_bytes(states[0], ui):
            raise ValueError('initial out3d differs bytewise from the actual IC')
        if not R.same_state_bytes(states[-1], uf) or not np.array_equal(times[-1], np.asarray(end['time'])):
            raise ValueError('terminal out3d differs from restart bytes or both times')
        cons = tables.get('conservation.dat')
        if cons is None:
            raise ValueError('native conservation table unavailable for snapshot matching')
        for index, step in enumerate(canonical['expected_output_steps'][:-1]):
            _, frame = recover_frame(canonical, states[index], tt=times[index, 0], tsc=times[index, 1], M0=M0)
            match = R.compare_endpoint(cons[step], np.asarray(frame['native_cons']), 'sr', 'snapshot',
                                       initial_reference=np.asarray(first['native_cons']))
            frame.update(record=index, step=step, conservation=match)
            result['frames'].append(frame)
            if not match['pass_']:
                notes.append('snapshot conservation physical columns differ at step '+str(step))
        if any(digest(regular(run/name)) != value for name, value in observed.items()):
            notes.append('native input or diagnostic files changed during verification')
        result['pass_'] = not notes
    except (OSError, ValueError, KeyError, TypeError, IndexError, AssertionError, S3.MapError, FloatingPointError) as err:
        notes.append('run cannot be verified: '+str(err)[:240])
    return V.jf(result)


def output_path(run, out=None):
    run = Path(run).resolve()
    path = run/POSTCHECK if out is None else Path(out)
    if path.name != POSTCHECK or path.is_symlink() or path.exists() or not path.parent.is_dir():
        raise ValueError('postcheck must be a new postcheck_2c.json file')
    if path.resolve() != run/POSTCHECK:
        raise ValueError('postcheck output must be the dedicated file in its run')
    return path


def write_postcheck(result, run, out=None):
    if result.get('schema') != SCHEMA or result.get('case') != Path(run).name or \
            result.get('classification') != 'reported_only' or result.get('scientific_verdict') != 'not_assessed':
        raise ValueError('postcheck identity, schema or scientific classification differs')
    path = output_path(run, out)
    payload = json.dumps(V.jf(result), sort_keys=True, indent=2, allow_nan=False)+'\n'
    with path.open('x') as f:
        f.write(payload)
    return path


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path)
    parser.add_argument('--manifest', type=Path, required=True)
    parser.add_argument('--sha256', required=True)
    parser.add_argument('--out', type=Path)
    args = parser.parse_args(argv)
    try:
        reference_options(args.manifest, args.sha256)
        output_path(args.run, args.out)
        result = check_run(args.run, reference_manifest=args.manifest, reference_sha256=args.sha256)
        write_postcheck(result, args.run, args.out)
    except (OSError, ValueError) as err:
        parser.error(str(err))
    return 0 if result['pass_'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
