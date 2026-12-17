#!/usr/bin/env python3
"""Prepare/check four fresh N32 driven-amplitude runs without solver execution.

Reuse the immutable performance pilot's namelist/initial-state and diagnostic
helpers. No production global mutation, OU replay, or full reference evolution.
The three integer-index windows are reported only; two amplitudes at a common
seed are paired forcing, not independent realizations. All scientific execution
is TSUBAME-only; neither gen nor check implies permission to submit a job.
"""
import argparse
import copy
import hashlib
import json
import math
import os
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE))
import gen_driven_perf as Q  # noqa: E402
import check_driven_perf as K  # noqa: E402

SCHEMA, RUN_SCHEMA = 'srmhd-driven-amplitude-input-v1', 'srmhd-driven-amplitude-run-v1'
N, NSTEPS = 32, 1664
EXE, EXE_MD5 = Q.EXE, Q.EXE_MD5
DEFAULT_OUT = ROOT/'tests/SRMHD_COMP_ISOTH/runs/driven_amplitude_20261208'
CASEFILE, GATEFILE = 'cases_driven_amplitude.txt', 'gates_driven_amplitude.json'
POSTCHECK, SUMMARY = 'postcheck_driven_amplitude.json', 'summary_driven_amplitude.json'
INPUT_FILES = Q.INPUT_FILES
ERRORS = K.ERRORS + (OverflowError, ZeroDivisionError)
RATE_COLS = list(range(2, 18))+list(range(20, 27))

_PROTOCOL_JSON = r'''
{
  "Aeff": "sqrt(time-average(2*EdB/(V*B0**2)))",
  "Ms": "veff/a, a=sqrt(theta/h), not proper Mach",
  "N": 32,
  "RJD": "on, C2=.5,cfl_reg2,stats all-stage; active may0",
  "binary": "bin/calliope_srmhd_driven_8dae206",
  "binary_md5": "8b3e8550ea1653e6d2c5f38b57478ed4",
  "case_order": [
    "cold_chi0p01",
    "hot_chi0p01",
    "cold_chi0p03",
    "hot_chi0p03"
  ],
  "chi": [
    0.01,
    0.03
  ],
  "dims": [
    2,
    2
  ],
  "dt": "T_A/(13*32)",
  "early_inactive_core_h_equivalent": 0.157261312,
  "early_inactive_solve_estimate_seconds": 141.5351808,
  "force": "same band/frequency/seed/normalization as cost pilot; per field/per independent mode",
  "hyper": "unchanged N32 all-fields exponent4 cutoff rule",
  "independent_realizations": false,
  "initial_A": 0.1,
  "initial_memory_removed_claim": false,
  "long_time_upper_bound": false,
  "native_job_proposal": {
    "allocated_core_h_upper": 1.0,
    "approved": false,
    "budget_minutes": 12,
    "count": 1,
    "h_rt_s": 900,
    "par": 4,
    "points_upper": 0.003,
    "resource": "cpu_4",
    "retry": false
  },
  "nproc": 4,
  "nstep": 1664,
  "out3d_and_spatial_resolution_assessed": false,
  "output": "cons/budget/cfl/reg every step; no periodic out3d; final restart",
  "paired_noise": "same theta/dt/seed: external raw field proportional to chi up to roundoff; nonlinear response need not scale",
  "rate_integral": "RK weighted budget rows start:end multiplied by dt; 23 rates only",
  "reported_only": [
    "window mean/RMS/extrema/difference",
    "signed heat/force_direct/force_work/RJD/hyper/pure_alias/time_residual",
    "mass drift",
    "RJD stage1 active counts per window; global all-stage separate"
  ],
  "resume": false,
  "schema": "srmhd-driven-amplitude-plan-v1",
  "scientific_verdict": "not_assessed",
  "sigma0": 10.0,
  "sigma_b": "time average of instantaneous int b2/(h int rho)",
  "state_average": "trapezoid with both endpoints; fixed step indices, not floating comparison",
  "states": {
    "cold": 0.01,
    "hot": 1.0
  },
  "steps_per_TA": 416,
  "stopping": "native physical/CFL/finite failure or incomplete/postcheck failure; no new amplitude1 cutoff",
  "t_end_TA": 4.0,
  "ueff": "sqrt(time-average(int W**2*v**2 / V))",
  "veff": "sqrt(time-average(int v**2 / V))",
  "windows": [
    {
      "end_step": 1248,
      "name": "2_3TA",
      "start_step": 832
    },
    {
      "end_step": 1664,
      "name": "3_4TA",
      "start_step": 1248
    },
    {
      "end_step": 1664,
      "name": "2_4TA",
      "start_step": 832
    }
  ],
  "workflow_design": "single dedicated CLI + tests + thin job wrapper; reuse immutable perf pure helpers; no production global monkeypatch"
}
'''
PROTOCOL = json.loads(_PROTOCOL_JSON)


def protocol_definition():
    """A fresh canonical dict; public mutable annotations cannot change policy."""
    wanted = json.loads(_PROTOCOL_JSON)
    if PROTOCOL != wanted:
        raise ValueError('module canonical protocol was modified')
    return wanted


def protocol_hash():
    return hashlib.sha256(json.dumps(protocol_definition(), sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def case_names():
    return protocol_definition()['case_order']


def expected_case(name):
    if name not in case_names():
        raise ValueError('unknown dedicated amplitude case')
    state, tag = name.split('_chi'); chi = {'0p01': .01, '0p03': .03}[tag]
    cj = copy.deepcopy(Q.expected_case(state+'_N32_n110'))
    cj.update(schema=SCHEMA, test='driven_amplitude', case=name, nstep=NSTEPS,
              t_end=NSTEPS*cj['dt'], volume=(2*math.pi)**3, protocol_sha256=protocol_hash(),
              interpretation='paired input-amplitude response; no stationarity/accuracy verdict')
    cj['forcing'].update(chi=chi, amplitude=chi*(cj['h']+cj['B0']**2)/cj['T_A'])
    return cj


def namelist(cj):
    return Q.namelist(cj)


def binary_digest():
    p = Q._no_alias(ROOT/EXE)
    return Q.md5(p) if p.is_file() and os.access(p, os.X_OK) else None


def safe(root, rel):
    return Q.safe(root, rel)


def source_hashes():
    """Pin all old dependencies, this CLI and the dedicated shell wrapper."""
    hashes = Q._sources()
    for p in (Path(__file__), HERE/'job-driven-amplitude.sh'):
        hashes[p.relative_to(HERE.parents[2]).as_posix()] = Q.md5(Q._no_alias(p))
    return hashes


def _new_tree(path):
    p = Q._no_alias(path)
    if p.exists():
        raise ValueError('output tree must be new')
    protected = [ROOT/n for n in ('src', 'bin', 'tasks', 'tests/MHD_COMP_ISOTH',
                                 'tests/SRMHD_COMP_ISOTH/stages', 'tests/SRMHD_COMP_ISOTH/ref',
                                 'tests/SRMHD_COMP_ISOTH/unit')]
    for base in (ROOT/'tests/SRMHD_COMP_ISOTH/runs', ROOT/'runs'):
        if base.exists():
            protected += [base]+list(base.iterdir())
    protected += [d for d in ROOT.glob('check_*') if d.is_dir()]
    # New children of runs are allowed, existing run subtrees are protected.
    if any(p == d.resolve() or (d not in (ROOT/'tests/SRMHD_COMP_ISOTH/runs', ROOT/'runs')
                               and d.resolve() in p.parents) for d in protected):
        raise ValueError('old data/source/audit path is protected')
    return p


def write_json(path, value):
    path = Q._no_alias(path)
    payload = json.dumps(value, indent=2, allow_nan=False)+'\n'
    if path.exists() or not path.parent.is_dir():
        raise ValueError('output requires an existing parent and a new file')
    with path.open('x') as f:
        f.write(payload)


def generate(out=DEFAULT_OUT, reference_out=None):
    """Freeze two A6 ICs and four cases, all validation before output creation."""
    protocol_definition()
    if binary_digest() != EXE_MD5:
        raise ValueError('fixed executable hash/permission differs')
    sources = source_hashes(); out = _new_tree(out)
    ref = _new_tree(reference_out or out.with_name(out.name+'_reference'))
    Q._locations(out, ref/'manifest.json')
    prepared = {}
    for state in ('cold', 'hot'):
        cj = expected_case(state+'_chi0p01')
        g, _, u, info = Q.G6.setup(N, cj['theta'], Q.A, Q.G6.base_field(), Q.SIGMA0)
        again = Q.G6.setup(N, cj['theta'], Q.A, Q.G6.base_field(), Q.SIGMA0)[2]
        if u.shape != again.shape or u.dtype != again.dtype or u.tobytes() != again.tobytes():
            raise ValueError('A6 same-seed initial arrays differ bytewise')
        if any(not math.isclose(info[k], cj[k], rel_tol=1e-12, abs_tol=0.) for k in ('c_h', 'B0', 'T_A')):
            raise ValueError('A6 physical controls differ')
        prepared[state] = g, u
    initials = {name:Q.inspect_state(*prepared[expected_case(name)['state']], expected_case(name)) for name in case_names()}
    out.mkdir(parents=True); ref.mkdir(parents=True)
    refs, paths = {}, []
    for state, (_, u) in prepared.items():
        digest = hashlib.sha256(u.tobytes()).hexdigest(); p = ref/('array_'+digest+'.npy')
        with p.open('xb') as f:
            np.save(f, u, allow_pickle=False)
        refs[state] = dict(filename=p.name, shape=list(u.shape), dtype=u.dtype.str,
                           array_sha256=digest, file_sha256=Q.sha256(p))
    for name in case_names():
        cj = expected_case(name); g, u = prepared[cj['state']]; run = out/name
        run.mkdir(); (run/'nproc').write_text('4\n'); (run/'exe').write_text(EXE+'\n')
        (run/'calliope.in').write_text(Q.C.render(namelist(cj)))
        Q.G.write_restart(str(run/'ic'), g, u[0], tuple(u[1:4]), tuple(u[4:]), tt=0., tsc=0.)
        if Q.read_state(run, cj).tobytes() != u.tobytes():
            raise ValueError('IC native write/readback differs bytewise')
        initial = initials[name]
        cj.update(initial=initial, initial_cons=initial['initial_cons'],
                  ic_md5={p.name:Q.md5(p) for p in (run/'ic').iterdir()},
                  calliope_in_md5=Q.md5(run/'calliope.in'),
                  gates=dict(pass_=True, readback_equal=True, a6_regenerated_equal=True, physical=True))
        write_json(run/'case.json', cj); paths.append(run)
    report = dict(schema=SCHEMA, pass_=True, case_count=4, case_order=case_names(),
                  protocol=protocol_definition(), protocol_sha256=protocol_hash(),
                  native_jobs=0, scientific_verdict='not_assessed')
    write_json(out/GATEFILE, report)
    (out/CASEFILE).write_text(''.join(os.path.relpath(p, ROOT)+'\n' for p in paths))
    snapshot = {rel:Q.md5(safe(out, rel)) for rel in {CASEFILE, GATEFILE}|{n+'/'+f for n in case_names() for f in INPUT_FILES}}
    data = dict(schema=SCHEMA, protocol=protocol_definition(), protocol_sha256=protocol_hash(),
                case_order=case_names(), binary=dict(path=EXE, md5=EXE_MD5), references=refs,
                input_snapshot=snapshot, sources=sources)
    manifest = ref/'manifest.json'; write_json(manifest, data); pin = Q.sha256(manifest)
    verify_inputs(out, manifest, pin, fresh=True)
    return report, paths, manifest, pin


def read_manifest(path, pin):
    if not isinstance(pin, str) or re.fullmatch(r'[0-9a-f]{64}', pin) is None:
        raise ValueError('external SHA256 pin required')
    path = Q._no_alias(path)
    if not path.is_file() or Q.sha256(path) != pin:
        raise ValueError('manifest hash/path differs')
    d = json.loads(path.read_text())
    wanted = {CASEFILE, GATEFILE}|{n+'/'+f for n in case_names() for f in INPUT_FILES}
    if d.get('schema') != SCHEMA or d.get('protocol') != protocol_definition() or d.get('protocol_sha256') != protocol_hash() \
            or d.get('case_order') != case_names() or d.get('binary') != dict(path=EXE, md5=EXE_MD5) \
            or set(d.get('input_snapshot', {})) != wanted or set(d.get('references', {})) != {'cold', 'hot'}:
        raise ValueError('canonical manifest/protocol/matrix differs')
    if d.get('sources') != source_hashes() or binary_digest() != EXE_MD5:
        raise ValueError('source or binary hash changed')
    if any(not isinstance(h, str) or re.fullmatch(r'[0-9a-f]{32}', h) is None for h in d['input_snapshot'].values()):
        raise ValueError('invalid input hash')
    files = {'manifest.json'}
    for desc in d['references'].values():
        a, f = desc.get('array_sha256'), desc.get('file_sha256')
        if any(not isinstance(h, str) or re.fullmatch(r'[0-9a-f]{64}', h) is None for h in (a, f)) \
                or desc.get('filename') != 'array_'+a+'.npy':
            raise ValueError('unsafe fixed NPY descriptor')
        if Q.sha256(safe(path.parent, desc['filename'])) != f:
            raise ValueError('fixed NPY file hash changed')
        files.add(desc['filename'])
    if path.name != 'manifest.json' or {p.name for p in path.parent.iterdir()} != files:
        raise ValueError('external reference file set differs')
    return d


def load_reference(run, cj, manifest, pin):
    run = Q._no_alias(run); Q._locations(run.parent, manifest)
    d = read_manifest(manifest, pin); wanted = expected_case(run.name)
    if any(cj.get(k) != v for k, v in wanted.items()):
        raise ValueError('canonical amplitude metadata differs')
    for rel in INPUT_FILES:
        if Q.md5(safe(run, rel)) != d['input_snapshot'][run.name+'/'+rel]:
            raise ValueError('fixed case input changed')
    desc = d['references'][wanted['state']]
    u = np.load(safe(Path(manifest).parent, desc['filename']), allow_pickle=False)
    if u.shape != (7, N, N, N//2+1) or list(u.shape) != desc['shape'] or u.dtype != np.dtype('complex128') \
            or u.dtype.str != desc['dtype'] or not np.isfinite(u).all() \
            or hashlib.sha256(u.tobytes()).hexdigest() != desc['array_sha256']:
        raise ValueError('NPY shape/dtype/array hash/finite gate failed')
    if Q.read_state(run, cj).tobytes() != u.tobytes():
        raise ValueError('actual IC differs bytewise from fixed NPY')
    return u


def verify_inputs(runs, manifest, pin, fresh=False):
    runs = Q._no_alias(runs); Q._locations(runs, manifest)
    d = read_manifest(manifest, pin)
    if not runs.is_dir() or sorted(p.name for p in runs.iterdir() if p.is_dir()) != sorted(case_names()) \
            or any(p.is_symlink() for p in runs.iterdir()):
        raise ValueError('dedicated four-case matrix differs or is aliased')
    for rel, h in d['input_snapshot'].items():
        if Q.md5(safe(runs, rel)) != h:
            raise ValueError('pinned batch input changed')
    if [(ROOT/p).resolve() for p in safe(runs, CASEFILE).read_text().splitlines()] != [(runs/n).resolve() for n in case_names()]:
        raise ValueError('case list order/paths differ')
    gate = json.loads(safe(runs, GATEFILE).read_text())
    if gate.get('pass_') is not True or gate.get('protocol') != protocol_definition() or gate.get('protocol_sha256') != protocol_hash():
        raise ValueError('generation protocol gates differ')
    states = {}
    for name in case_names():
        run = runs/name; cj = json.loads(safe(run, 'case.json').read_text()); u = load_reference(run, cj, manifest, pin)
        if cj.get('gates') != dict(pass_=True, readback_equal=True, a6_regenerated_equal=True, physical=True) \
                or safe(run, 'calliope.in').read_text() != Q.C.render(namelist(cj)) \
                or safe(run, 'nproc').read_text() != '4\n' or safe(run, 'exe').read_text() != EXE+'\n':
            raise ValueError('canonical input/generation gates differ')
        actual = Q.inspect_state(Q.G.Grid(N, N, N), u, cj)
        if not Q._initial_agrees(actual, cj.get('initial')) or cj['initial']['initial_cons'] != cj.get('initial_cons'):
            raise ValueError('recovered initial annotations differ')
        if cj.get('calliope_in_md5') != Q.md5(safe(run, 'calliope.in')) \
                or cj.get('ic_md5') != {p.name:Q.md5(safe(run, 'ic/'+p.name)) for p in (run/'ic').iterdir()}:
            raise ValueError('input metadata hashes differ')
        if fresh and any(p.name not in {'case.json', 'calliope.in', 'nproc', 'exe', 'ic'} for p in run.iterdir()):
            raise ValueError('case is not fresh')
        record = (u.tobytes(), safe(run, 'ic/time.dat').read_bytes())
        if cj['state'] in states and states[cj['state']] != record:
            raise ValueError('paired chi cases do not have identical IC bytes')
        states[cj['state']] = record
    if fresh and {p.name for p in runs.iterdir()} != set(case_names())|{CASEFILE, GATEFILE}:
        raise ValueError('batch root is not fresh')
    return d


def _trapezoid_average(a):
    return (np.sum(a[1:-1], axis=0)+.5*a[0]+.5*a[-1])/(len(a)-1)


def window_report(cons, budget, reg, cj):
    """Three fixed windows: state endpoints trapezoidal, RK rates row-integrated.

    No scientific threshold is applied. A negative derived mean square has no
    real RMS: report None and its signed mean square, rather than flooring it.
    Energy normalizers are frozen IC EdB0; mass normalizers are frozen IC M0.
    """
    if cons.shape != (NSTEPS+1, 27) or budget.shape != (NSTEPS, 27) or reg.shape != (NSTEPS, 6) \
            or not all(np.isfinite(a).all() for a in (cons, budget, reg)):
        raise ValueError('window table shapes/finite values differ')
    if not (cons[:, 13] > 0).all() or not (cons[:, 14:17] >= 0).all():
        raise ValueError('rho integral must be positive and native quadratic sums nonnegative')
    volume, B0, h, dt = cj['volume'], cj['B0'], cj['h'], cj['dt']
    M0, EdB0 = cj['initial']['M0'], cj['initial']['initial_cons'][12]
    if not all(math.isfinite(x) and x > 0 for x in (volume, B0, h, dt, M0, EdB0, cj['theta'])):
        raise ValueError('invalid fixed window normalizers')
    records = []
    with np.errstate(over='raise', invalid='raise', divide='raise'):
        for win in protocol_definition()['windows']:
            start, end = win['start_step'], win['end_step']; c = cons[start:end+1]; b = budget[start:end]; r = reg[start:end]
            square = dict(Aeff=float(_trapezoid_average(2*c[:, 12]/(volume*B0**2))),
                          veff=float(_trapezoid_average(c[:, 15]/volume)),
                          ueff=float(_trapezoid_average(c[:, 16]/volume)))
            state = {key:math.sqrt(value) if value >= 0 else None for key, value in square.items()}
            state.update(mean_squares=square, a2=cj['theta']/h,
                         Ms=state['veff']/math.sqrt(cj['theta']/h) if state['veff'] is not None else None,
                         sigma_b_mean=float(_trapezoid_average(c[:, 14]/(h*c[:, 13]))),
                         rho_min=float(c[:, 17].min()), W_max=float(c[:, 21].max()), v_max=float(c[:, 22].max()))
            integrals = np.sum(b[:, RATE_COLS]*b[:, 1, None], axis=0)
            integ = lambda index:float(np.sum(b[:, index]*b[:, 1]))
            de = float(c[-1, 7]-c[0, 7]); dm = float(c[-1, 2]-c[0, 2])
            energy = dict(heat=integ(8), force_direct=integ(22), force_work=integ(23), RJD=integ(20),
                          hyper=integ(10), pure_alias=float(np.sum((b[:, 9]-b[:, 23]-b[:, 20])*b[:, 1])),
                          time_residual=integ(11), energy_change=de, energy_telescoping_error=integ(6)-de,
                          budget_initial_energy=float(b[0, 18]), budget_final_energy=float(b[-1, 19]),
                          budget_endpoint_change=float(b[-1, 19]-b[0, 18]))
            mass = dict(change=dm, drift_start=float(c[0, 2]-M0), drift_end=float(c[-1, 2]-M0),
                        actual_rate_integral=integ(2), hyper=integ(4), RJD=integ(21), residual=integ(5))
            record = dict(**win, duration=(end-start)*dt, state=state,
                          state_scope='trapezoid averages and extrema include both endpoints',
                          rate_stage1_scope='half-open rows start:end',
                          signed=dict(rate_columns_one_based=[i+1 for i in RATE_COLS], rate_integrals=integrals.tolist(),
                                      energy=energy, energy_over_EdB0={k:v/EdB0 for k, v in energy.items()},
                                      mass=mass, mass_over_M0={k:v/M0 for k, v in mass.items()}),
                          stage1=dict(active_steps=int(np.count_nonzero(r[:, 3] > 0)), steps=end-start,
                                      max_nu_ratio=float(r[:, 3].max()), max_fraction=float(r[:, 4].max())))
            json.dumps(record, allow_nan=False); records.append(record)
    return records


def check_run(run, manifest, pin):
    """Operational native gates only. No short/long pair or reference evolution."""
    run = Path(run); result = dict(case=run.name, pass_=False, notes=[], timer=dict(available=False))
    try:
        d = read_manifest(manifest, pin); cj = json.loads(safe(run, 'case.json').read_text()); u0 = load_reference(run, cj, manifest, pin)
        for file in (CASEFILE, GATEFILE):
            if Q.md5(safe(run.parent, file)) != d['input_snapshot'][file]:
                raise ValueError('pinned batch input changed')
        K.executed_input(run, cj)
        text = safe(run, 'calliope.out.std').read_text(errors='replace'); status = safe(run, 'exit_status').read_text().strip()
        complete = status == 'exit 0' and K.ST.RE_STEPS.findall(text) == [str(NSTEPS)]
        modes = re.findall(r'forcing: nk_stir = (\d+) modes per field, stir_seed = (\d+)', text)
        if modes != [(str(cj['initial']['forcing_initial']['raw_independent_modes']), str(cj['forcing']['stir_seed']))]:
            raise ValueError('native forcing mode-count/seed differs')
        failure = K.parse_failure(text, status, complete=complete)
        result['native_status'] = dict(complete=complete, exit_status=status, failure=failure)
        if not complete or failure['cause'] is not None or list(run.glob('chunk_*')):
            raise ValueError('normal single-attempt full completion not established')
        stats = K.ST.parse_stage_stats(text)
        if stats['reg_on'] is not True or stats['calls'] != 3*NSTEPS or stats['invalid_calls'] != 0 \
                or not 0 <= stats['active_calls'] <= stats['calls'] or not 0 <= stats['max_nu_ratio'] <= 1:
            raise ValueError('global all-stage RJD statistics invalid')
        tables = {}
        for name, shape in {'conservation.dat': (NSTEPS+1, 27), 'budget.dat': (NSTEPS, 27),
                            'cfl.dat': (NSTEPS, 7), 'reg.dat': (NSTEPS, 6)}.items():
            a = np.atleast_2d(np.loadtxt(safe(run, name)))
            if a.shape != shape or not np.isfinite(a).all() or not np.all(a[:, 1] == cj['dt']) \
                    or np.max(np.abs(a[:, 0]-np.arange(shape[0])*cj['dt'])) > K.CLOCK*cj['dt']:
                raise ValueError('table shape/clock/finite gate failed: '+name)
            tables[name] = a
        cons, cfl, reg = [tables[k] for k in ('conservation.dat', 'cfl.dat', 'reg.dat')]
        K.counts(cons, N**3); K.counts(cfl, N**3, 5, 6)
        if not ((cons[:, 17:21] > 0).all() and (cons[:, 21] >= 1).all() and ((cons[:, 22] >= 0)&(cons[:, 22] < 1)).all()):
            raise ValueError('positive density/subluminal monitors failed')
        for a, bound in ((cfl, cj['dt_adv']), (reg, cj['dt_reg'])):
            if not np.allclose(a[:, 2], bound, rtol=K.RTOL, atol=0.) or not np.all(a[:, 1] <= a[:, 2]):
                raise ValueError('fixed dt/CFL/RJD bound failed')
        if not (((reg[:, 3:5] >= 0)&(reg[:, 3:5] <= 1)).all() and (reg[:, 5] >= 0).all()) \
                or float(reg[:, 3].max()) > stats['max_nu_ratio']+K.RTOL:
            raise ValueError('RJD stage-one observations invalid')
        for name in ('out1d', 'out2d', 'out3d'):
            p = run/name
            if p.is_symlink() or (p.exists() and (not p.is_dir() or any(p.iterdir()))):
                raise ValueError('unexpected periodic field output')
        g, final = K.read_state(run, cj); num = namelist(cj)['numerics_parameters']
        m = Q.S3.Map(g, cj['theta'], dissip=None, rec_tol=num['rec_tol'], rec_maxit=num['rec_maxit'])
        with np.errstate(over='raise', invalid='raise', divide='raise'):
            p0, p = m.prim(m.filter_state(u0)), m.prim(final)
        if any(np.max(np.abs(v['w'][0])) > num['s_abort'] for v in (p0, p)):
            raise ValueError('lnD native state bound exceeded')
        for v in (p0, p):
            if any(not np.isfinite(v[k]).all() for k in ('D', 'rho', 'W', 'v', 'B', 'S')) \
                    or not (v['rho'] > 0).all() or not (v['D'] > 0).all() or not (np.sum(v['v']**2, axis=0) < 1).all():
                raise ValueError('recovery/positive/subluminal state gate failed')
        mo0, mo = m.monitors(p0), m.monitors(p)
        expected = np.asarray([m.cons_row(0., cj['dt'], mo0, mo0['M']), m.cons_row(cj['t_end'], cj['dt'], mo, mo0['M'])])
        recovery_error = K.physical_rows(cons[[0, -1]], expected, max(abs(mo0['M']), abs(mo0['E']), 1.))
        windows = window_report(cons, tables['budget.dat'], reg, cj)
        difference = {k:(windows[1]['state'][k]-windows[0]['state'][k]) if windows[0]['state'][k] is not None and windows[1]['state'][k] is not None else None
                      for k in ('Aeff', 'veff', 'ueff', 'Ms', 'sigma_b_mean')}
        walls = re.findall(r'^wall (\d+) s$', text, re.M)
        final_A2 = 2*mo['EdB']/(cj['volume']*cj['B0']**2)
        M0, EdB0 = cj['initial']['M0'], cj['initial']['initial_cons'][12]
        final_state = dict(rho_min=mo['rho_min'], W_max=mo['W_max'],
                           vrms=math.sqrt(mo['v2']/cj['volume']), urms=math.sqrt(mo['u2']/cj['volume']),
                           sigma_b=mo['b2']/(cj['h']*mo['rho']),
                           mass_drift_over_M0=(mo['M']-M0)/M0, energy_change_over_EdB0=(mo['E']-cj['initial']['E0'])/EdB0,
                           scope='recovered final restart at 4TA; fixed IC normalizers')
        report = dict(stats=stats, windows=windows, window_difference_3_4_minus_2_3=difference,
                      monitor_extrema=dict(rho_min=float(cons[:, 17].min()), W_max=float(cons[:, 21].max()),
                                           v_max=float(cons[:, 22].max()), scope='all state rows 0..1664 inclusive'),
                      final_state=final_state,
                      final_Aeff=math.sqrt(final_A2) if final_A2 >= 0 else None, final_Aeff_square=final_A2,
                      recovered_physical_max_abs=recovery_error, timer=K.timer_check(text, NSTEPS),
                      native_wall_s=int(walls[0]) if len(walls) == 1 else None,
                      observed_sha256={n:Q.sha256(safe(run, n)) for n in tables},
                      scientific_verdict='not_assessed', classification='operational_only')
        json.dumps(report, allow_nan=False); result.update(report, pass_=True)
    except ERRORS as err:
        result['notes'].append(type(err).__name__+': '+str(err)[:180])
    return result


def analyze(runs, manifest, pin):
    verify_inputs(runs, manifest, pin)
    cases = [check_run(Path(runs)/n, manifest, pin) for n in case_names()]
    verify_inputs(runs, manifest, pin)
    return dict(schema=RUN_SCHEMA, pass_=all(c['pass_'] for c in cases), cases=cases,
                protocol=protocol_definition(), protocol_sha256=protocol_hash(), reference_sha256=pin,
                interpretation='paired chi response only; no independent realization or stationarity claim',
                scientific_verdict='not_assessed')


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); sub = ap.add_subparsers(dest='command', required=True)
    gen = sub.add_parser('gen'); gen.add_argument('--out', type=Path, default=DEFAULT_OUT); gen.add_argument('--reference-out', type=Path)
    for command in ('verify', 'check', 'analyze'):
        p = sub.add_parser(command); p.add_argument('--manifest', type=Path, required=True); p.add_argument('--sha256', required=True)
        if command == 'check': p.add_argument('run', type=Path)
        else: p.add_argument('--runs', type=Path, default=DEFAULT_OUT)
        if command == 'verify': p.add_argument('--fresh', action='store_true')
    a = ap.parse_args(argv)
    if a.command == 'gen':
        _, _, manifest, pin = generate(a.out, a.reference_out)
        print(json.dumps(dict(manifest=str(manifest), sha256=pin))); return 0
    if a.command == 'verify':
        verify_inputs(a.runs, a.manifest, a.sha256, a.fresh); print('four fixed amplitude inputs verified'); return 0
    if a.command == 'check':
        if a.run.name not in case_names():
            raise ValueError('canonical dedicated case required')
        cj = json.loads(safe(a.run, 'case.json').read_text()); load_reference(a.run, cj, a.manifest, a.sha256)
        path = a.run/POSTCHECK
    else:
        verify_inputs(a.runs, a.manifest, a.sha256); path = a.runs/SUMMARY
    if path.exists() or path.is_symlink():
        raise ValueError('report already exists')
    result = check_run(a.run, a.manifest, a.sha256) if a.command == 'check' else analyze(a.runs, a.manifest, a.sha256)
    write_json(path, result); print('amplitude operational gates:', result['pass_'])
    return 0 if result['pass_'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
