#!/usr/bin/env python3
"""Freeze eight measured Mach-scan calibrations and distribute matching records.

    python calibrate_mach.py ROOT

Only healthy measured prefixes are accepted. Initial advective limits must
match the generator's sound-speed-aware prediction. All destinations and
existing JSON records are checked before any write; conflicting records are
never replaced. Rerunning after more turbulence cases are generated is safe.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'stages'))
import analyze_lowbeta_mach as mach_analysis  # noqa: E402
from analyze_lowbeta import read_tables  # noqa: E402


EXPECTED = {(beta, ms, N) for beta in (0.1, 0.01) for ms in (1.5, 2.0) for N in (64, 128)}
COST_NOTE = ('The short-calibration wall time per executed RK interval includes setup overhead. '
             'The extrapolation does not include additional timestep reduction or additional I/O '
             'in turbulence and is not a runtime upper bound.')


def require(condition, message):
    if not condition:
        raise ValueError(message)


def finite_positive(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value) and value > 0


def metadata(case, batch):
    info = json.loads((case / 'case.json').read_text())
    require(info.get('study') == 'lowbeta_mach' and info.get('batch') == batch,
            'unexpected study or batch: ' + case.name)
    require(finite_positive(info.get('beta0')) and finite_positive(info.get('Ms')),
            'invalid beta or sonic Mach metadata: ' + case.name)
    require(type(info.get('N')) is int and info.get('nl') == [info['N']]*3,
            'inconsistent grid metadata: ' + case.name)
    return info


def manifest_hash(case):
    return hashlib.sha256((case / 'generated.md5').read_bytes()).hexdigest()


def collect_calibrations(root):
    root = Path(root)
    files = sorted((root / 'calib').glob('*/case.json'))
    require(len(files) == 8, 'eight calibration cases are required')
    cases = []
    found = set()
    for path in files:
        case = path.parent
        info = metadata(case, 'calib')
        key = (info['beta0'], info['Ms'], info['N'])
        require(key in EXPECTED and key not in found, 'wrong or duplicate calibration metadata: ' + case.name)
        found.add(key)
        cases.append((case, info))
    require(found == EXPECTED, 'the calibration matrix is incomplete')
    result = {}
    for case, info in cases:
        run = mach_analysis.analyze_case(case)
        require(run.get('outcome') == 'measured' and run.get('prefix_ok') is True,
                'calibration is not a healthy measured prefix: ' + case.name)
        measured_info = run.get('info', {})
        require(all(measured_info.get(q) == info[q] for q in ('beta0', 'Ms', 'N')),
                'analysis and case metadata differ: ' + case.name)
        cfl = read_tables(case, 'cfl.dat', 17)
        require(cfl is not None and len(cfl) > 0, 'missing calibration CFL: ' + case.name)
        t0, adv, visc = (float(cfl[0, q]) for q in (0, 2, 3))
        require(math.isfinite(t0) and t0 == 0.0, 'first CFL time must be zero: ' + case.name)
        require(finite_positive(adv) and finite_positive(visc), 'invalid initial CFL limits: ' + case.name)
        require(finite_positive(info.get('dt')), 'invalid generator timestep: ' + case.name)
        predicted_adv = float(info['dt'])/0.25
        relative_error = abs(adv-predicted_adv)/predicted_adv
        require(relative_error <= 1e-12, 'initial advective CFL does not match physical prediction: ' + case.name)
        initial_limit = min(adv, visc)
        timing = run.get('timing', {})
        wall_per_interval = timing.get('wall_per_step')
        require(finite_positive(wall_per_interval), 'missing positive calibration wall time: ' + case.name)
        require(type(timing.get('completed_steps')) is int and timing['completed_steps'] > 0,
                'missing executed calibration intervals: ' + case.name)
        require(finite_positive(info.get('tau0')), 'invalid turnover-time metadata: ' + case.name)
        target = 2*float(info['tau0'])
        predicted_intervals = target/(0.8*initial_limit)
        predicted_wall = predicted_intervals*wall_per_interval
        require(math.isfinite(predicted_wall), 'non-finite cost extrapolation: ' + case.name)
        record = dict(beta0=info['beta0'], Ms=info['Ms'], N=info['N'],
                      source_case='calib/' + case.name,
                      ic_manifest_sha256=manifest_hash(case),
                      initial_adv=adv, initial_visc=visc, initial_limit=initial_limit,
                      cfl_t0=t0, predicted_initial_adv=predicted_adv,
                      adv_prediction_relative_error=relative_error,
                      status=run['status'], measurement_outcome=run['outcome'],
                      prefix_ok=True, timing=timing,
                      cost_extrapolation=dict(target_time=target, end_turnovers=2.0,
                                              assumed_dt=0.8*initial_limit,
                                              rk_intervals=predicted_intervals,
                                              wall_seconds=predicted_wall,
                                              gpu_hours=predicted_wall/3600,
                                              note=COST_NOTE))
        # Refuse invalid nested timing values instead of writing NaN/Infinity.
        json.dumps(record, allow_nan=False)
        result[case.name] = record
    return result


def same_or_absent(path, value):
    if path.exists():
        require(json.loads(path.read_text()) == value, 'refusing conflicting JSON: ' + path.name)


def distribute(root, records):
    """Validate every destination before creating the registry or case records."""
    root = Path(root)
    planned = [(root / 'calibrations.json', records)]
    for name, record in records.items():
        require(Path(name).name == name and record.get('source_case') == 'calib/' + name,
                'invalid calibration record name')
        case = root / 'turb' / name
        if not case.exists():
            continue
        info = metadata(case, 'turb')
        require(all(info[q] == record[q] for q in ('beta0', 'Ms', 'N')),
                'turbulence and calibration metadata differ: ' + name)
        require(manifest_hash(case) == record['ic_manifest_sha256'],
                'turbulence and calibration IC manifests differ: ' + name)
        planned.append((case / 'calibration.json', record))
    for path, value in planned:
        same_or_absent(path, value)
    written = 0
    for path, value in planned:
        if path.exists():
            continue
        # Exclusive creation also protects against a concurrent conflicting write.
        with path.open('x') as stream:
            stream.write(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + '\n')
        written += 1
    return dict(measured=len(records), dispatched=len(planned)-1, newly_written=written)


def calibrate(root):
    root = Path(root)
    records = collect_calibrations(root)
    counts = distribute(root, records)
    print('Mach calibrations: measured %(measured)d; dispatched %(dispatched)d; newly written %(newly_written)d'
          % counts)
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    args = parser.parse_args()
    calibrate(args.root.resolve())


if __name__ == '__main__':
    main()
