#!/usr/bin/env python3
"""Guarded scalar mechanism probe; never runs or modifies a native solver.

The candidate log equation is semidiscretely conservative, not exactly mass
conservative at finite RK timestep. No floor, clipping, filtering or global
renormalization is applied. NumPy is imported only after allocation guards.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import re
import signal
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SPEC_SHA256 = '411d4e5e4c454f409b1cdf7585b1f292aa55c4df9ae4f282668bf9d6fa5e087a'
SOURCE_NAMES = tuple('tests/SRMHD_COMP_ISOTH/stages/'+n for n in (
    'density_diffusion_probe.py', 'test_density_diffusion_probe.py',
    'density_diffusion_probe_spec.json', 'job-density-diffusion-probe.sh'))
DEDICATED_ROOT = 'calliope_srmhd_density_probe_20261213'


def need(ok, message):
    if not ok:
        raise ValueError(message)


def plain(path):
    p = Path(os.path.abspath(path))
    need(not any(q.is_symlink() for q in (p, *p.parents)), 'aliased path rejected')
    return p


def digest(path):
    p = plain(path)
    need(p.is_file(), 'plain regular input required')
    return hashlib.sha256(p.read_bytes()).hexdigest()


def write_json(path, value):
    text = json.dumps(value, indent=2, sort_keys=True, allow_nan=False)+'\n'
    with plain(path).open('x') as handle:
        handle.write(text)


def load_spec(path):
    p = plain(path)
    need(digest(p) == SPEC_SHA256, 'canonical fixed spec SHA differs')
    return json.loads(p.read_text())


def validate_manifest(path, pin, spec_path, root=None):
    root = plain(ROOT if root is None else root)
    need(isinstance(pin, str) and re.fullmatch('[0-9a-f]{64}', pin), 'invalid external manifest pin')
    p = plain(path)
    need(digest(p) == pin, 'external manifest SHA differs')
    data = json.loads(p.read_text())
    need(type(data) is dict and set(data) == set(SOURCE_NAMES), 'exact four-source manifest required')
    for name, wanted in data.items():
        need(type(wanted) is str and re.fullmatch('[0-9a-f]{64}', wanted), 'invalid source SHA')
        need(digest(root/name) == wanted, 'manifest source hash differs')
    spec = load_spec(spec_path)
    need(plain(spec_path) == root/SOURCE_NAMES[2], 'spec must be canonical source path')
    for name, wanted in spec['baseline_sources'].items():
        need(digest(root/name) == wanted, 'baseline source hash differs')
    return data, spec


def science_guard(environ=None, isolated=None, no_bytecode=None, system=None, root_name=None):
    """Reject before NumPy import. Values of environment variables are never logged."""
    env = os.environ if environ is None else environ
    need((sys.flags.isolated if isolated is None else isolated) == 1, 'science requires -I')
    need(bool(sys.dont_write_bytecode if no_bytecode is None else no_bytecode), 'science requires -B')
    need((platform.system() if system is None else system) == 'Linux', 'science requires TSUBAME allocation')
    need((ROOT.name if root_name is None else root_name) == DEDICATED_ROOT, 'dedicated science root required')
    need(env.get('NSLOTS') == '4' and env.get('NHOSTS') == '1'
         and re.fullmatch('[1-9][0-9]*', env.get('JOB_ID', '')) is not None,
         'science requires allocated four slots and one host')


def new_output(path, inputs, root=None):
    root = plain(ROOT if root is None else root)
    p = plain(path)
    need(root in p.parents and not p.exists() and p.parent.is_dir(), 'new output directory inside dedicated root required')
    need(all(p != plain(q) and p not in plain(q).parents for q in inputs), 'output overlaps input authority')
    return p


def ratio_report(coarse, fine, eps, gates):
    """A roundoff branch is separate from an observed third-order ratio."""
    need(all(type(x) in (float, int) and math.isfinite(x) and x >= 0 for x in (coarse, fine)), 'invalid error metric')
    ratio = coarse/fine if fine > 0 else None
    if fine <= gates['roundoff_error_eps']*eps:
        return dict(ratio=ratio, classification='roundoff_limited', pass_=True)
    passed = ratio is not None and gates['convergence_ratio_lower'] <= ratio <= gates['convergence_ratio_upper']
    return dict(ratio=ratio, classification='third_order_ratio' if passed else 'not_demonstrated', pass_=bool(passed))


def mass_report(legacy, candidate, eps, gates):
    floor = gates['mass_comparison_floor_eps']*eps
    bound = max(gates['mass_reduction_factor']*abs(legacy), floor)
    return dict(legacy_signed=legacy, candidate_signed=candidate, comparison_floor=floor,
                bound=bound, classification='roundoff_limited' if abs(legacy) <= floor else 'reduction_target',
                pass_=bool(abs(candidate) <= bound),
                scope='Exploratory scalar target only; not a turbulent mass-loss acceptance criterion')


def run_probe(spec, progress=None):
    science_guard()
    import numpy as np

    eps = float(np.finfo(float).eps)
    tiny = float(np.finfo(float).tiny)
    gates = spec['gates']
    N = spec['grid']['N']
    x = np.arange(N, dtype=float)*(2*math.pi/N)
    k = np.fft.fftfreq(N)*N
    kd = k.copy(); kd[N//2] = 0
    rate = spec['operator']['maximum_rate']*(np.abs(k)/(N/2))**(2*spec['operator']['hyper_exponent'])
    ic = spec['initial_density']
    D0 = ic['mean']+ic['cosine_amplitude']*np.cos(ic['cosine_mode']*x)+ic['sine_amplitude']*np.sin(ic['sine_mode']*x)
    need(float(D0.min()) >= ic['analytic_lower_bound'], 'initial analytic positivity bound differs')
    partial = dict(cases=[], uniform=[], semidiscrete=[], diffusion_oracle={})
    def observe(event, value):
        if progress is not None:
            progress(dict(event=event, observation=value))
    observe('started', dict(methods=spec['methods'], native_solver_runs=0))

    def derivative(a):
        return np.fft.ifft(1j*kd*np.fft.fft(a)).real

    def hyper(a):
        return np.fft.ifft(-rate*np.fft.fft(a)).real

    def exact(t, velocity):
        q = x-velocity*t
        return ic['mean']+ic['cosine_amplitude']*np.cos(ic['cosine_mode']*q)*math.exp(-float(rate[ic['cosine_mode']])*t)+ic['sine_amplitude']*np.sin(ic['sine_mode']*q)*math.exp(-float(rate[ic['sine_mode']])*t)

    def evolve(method, velocity, nstep, initial):
        dt = spec['end_time']/nstep
        observe('evolution_begin', dict(method=method, velocity=velocity, nstep=nstep, dt=dt,
            initial_D_min=float(initial.min()), initial_D_max=float(initial.max())))
        logarithmic = method in ('legacy_log_ifrk', 'conservative_log_rk', 'conservative_log_ifrk')
        u = np.log(initial) if logarithmic else initial.copy()
        summary = dict(checked_states=0, D_min=None, D_max=None, lnD_abs_max=0.0, all_finite=True, all_positive=True)
        if method == 'conservative_log_ifrk':
            summary['split_stage_sums'] = []

        def checked(a):
            if not bool(np.all(np.isfinite(a))):
                observe('invalid_stage', dict(method=method, velocity=velocity, nstep=nstep,
                    checked_states=summary['checked_states'], finite=False))
            need(bool(np.all(np.isfinite(a))), 'nonfinite stage state')
            if logarithmic:
                log_bound = float(np.max(np.abs(a)))
                if log_bound > gates['lnD_abs_abort']:
                    observe('invalid_stage', dict(method=method, velocity=velocity, nstep=nstep,
                        checked_states=summary['checked_states'], finite=True,
                        lnD_abs_max=log_bound, reason='lnD range abort'))
                need(log_bound <= gates['lnD_abs_abort'], 'stage lnD range abort')
                d = np.exp(a)
            else:
                d = a
            if not bool(np.all(np.isfinite(d))) or not bool(np.all(d > 0)):
                finite = bool(np.all(np.isfinite(d)))
                observe('invalid_stage', dict(method=method, velocity=velocity, nstep=nstep,
                    checked_states=summary['checked_states'], finite=finite,
                    D_min=float(d.min()) if finite else None, D_max=float(d.max()) if finite else None,
                    reason='nonpositive or nonfinite density'))
            need(bool(np.all(np.isfinite(d))) and bool(np.all(d > 0)), 'nonpositive/nonfinite benign stage density')
            logmax = float(np.max(np.abs(np.log(d))))
            need(logmax <= gates['lnD_abs_abort'], 'stage density range abort')
            summary['checked_states'] += 1
            lo, hi = float(d.min()), float(d.max())
            summary['D_min'] = lo if summary['D_min'] is None else min(summary['D_min'], lo)
            summary['D_max'] = hi if summary['D_max'] is None else max(summary['D_max'], hi)
            summary['lnD_abs_max'] = max(summary['lnD_abs_max'], logmax)
            return d

        def rhs(a):
            d = checked(a)
            r = -velocity*derivative(d)
            if method in ('conservative_log_rk', 'conservative_log_ifrk', 'conservative_D_rk'):
                r = r+hyper(d)
            if logarithmic:
                r = r/d
            if method == 'conservative_log_ifrk':
                hs = hyper(a)
                r = r-hs
                b_if = d*hs
                b_corr = d*(hyper(d)/d-hs)
                b_adv = -velocity*derivative(d)
                total = b_if+b_corr+b_adv
                scale = max(float(np.sum(np.abs(b_if)))+float(np.sum(np.abs(b_corr)))+float(np.sum(np.abs(b_adv))), tiny)
                idx = len(summary['split_stage_sums'])
                split = dict(step=idx//3, stage=idx%3+1, rk_weight=(1/4,3/16,9/16)[idx%3],
                    B_IF=float(np.sum(b_if)), B_correction=float(np.sum(b_corr)), B_advection=float(np.sum(b_adv)),
                    B_total=float(np.sum(total)), scaled_total=float(abs(np.sum(total))/scale),
                    pass_=bool(abs(float(np.sum(total))) <= gates['scaled_semidiscrete_mass_rate_eps']*eps*scale))
                summary['split_stage_sums'].append(split)
                if not split['pass_']:
                    observe('failed_split_stage', split)
                need(split['pass_'], 'split semidiscrete mass identity failed')
            need(bool(np.all(np.isfinite(r))), 'nonfinite stage RHS')
            return r

        def IF(a, interval):
            return np.fft.ifft(np.exp(-rate*interval)*np.fft.fft(a)).real

        # Literal translation of advance_common.F90:26--51; IF=identity
        # for candidate logRK/directD controls. Stage clocks are 0,2/3,2/3.
        for _ in range(nstep):
            r0 = rhs(u)
            apply = IF if method in ('legacy_log_ifrk', 'conservative_log_ifrk', 'conservative_D_ifrk') else lambda a, interval: a
            u1 = apply(u+(2/3)*dt*r0, (2/3)*dt)
            r1 = rhs(u1)
            u2 = (2/3)*apply(u, (2/3)*dt)+(1/3)*u1+(4/9)*dt*r1
            r2 = rhs(u2)
            u = apply((37/64)*u+(5/32)*dt*r0, dt)+apply((27/64)*u2+(9/16)*dt*r2, (1/3)*dt)
            checked(u)
        final = checked(u)
        return final, u, summary

    with np.errstate(all='raise'):
        # Compare the instantaneous collocation equation, not finite-dt mass.
        for v in spec['velocities']:
            adv = -v*derivative(D0)
            for method in spec['methods']:
                hs = hyper(np.log(D0)); hd = hyper(D0)
                terms = adv+D0*hs if method == 'legacy_log_ifrk' else (adv+hd if method.startswith('conservative_D_') else D0*((adv+hd)/D0))
                scaled = float(abs(np.sum(terms))/max(float(np.sum(np.abs(terms))), tiny))
                # Uniform zero RHS is tested separately; this denominator
                # protects normalization only and never alters a state.
                row = dict(velocity=v, method=method,
                    mass_rate_sum=float(np.sum(terms)), scaled_mass_rate=scaled,
                    pass_=bool(scaled <= gates['scaled_semidiscrete_mass_rate_eps']*eps) if method != 'legacy_log_ifrk' else None,
                    classification='reference_only' if method == 'legacy_log_ifrk' else 'semidiscrete_identity')
                if method == 'conservative_log_ifrk':
                    split_if = D0*hs
                    split_correction = D0*(hd/D0-hs)
                    split_total = adv+split_if+split_correction
                    denom = max(float(np.sum(np.abs(split_if)))+float(np.sum(np.abs(split_correction)))+float(np.sum(np.abs(adv))), tiny)
                    row['split'] = dict(B_IF=float(np.sum(split_if)), B_correction=float(np.sum(split_correction)),
                        B_advection=float(np.sum(adv)), B_total=float(np.sum(split_total)),
                        total_scaled_abs=float(abs(np.sum(split_total))/denom),
                        pass_=bool(abs(float(np.sum(split_total))) <= gates['scaled_semidiscrete_mass_rate_eps']*eps*denom),
                        scope='Same initial stage; IF and explicit correction already included once in total. Finite-dt mass is separate.')
                    row['pass_'] = row['pass_'] and row['split']['pass_']
                partial['semidiscrete'].append(row); observe('semidiscrete', row)
            for method in spec['methods']:
                d, _, stages = evolve(method, v, spec['steps'][0], np.ones(N))
                err = float(np.max(np.abs(d-1)))
                row = dict(method=method, velocity=v, error=err, stages=stages,
                    pass_=bool(err <= gates['constant_state_eps']*eps))
                partial['uniform'].append(row); observe('uniform', row)
        _, y, st = evolve('legacy_log_ifrk', 0.0, spec['steps'][0], D0)
        want = np.fft.ifft(np.exp(-rate*spec['end_time'])*np.fft.fft(np.log(D0))).real
        oracle_error = float(np.max(np.abs(y-want)))/max(1.0, float(np.max(np.abs(want))))
        partial['diffusion_oracle'] = dict(log_relative_error=oracle_error, stages=st,
            pass_=bool(oracle_error <= gates['legacy_diffusion_oracle_eps']*eps),
            definition='lnD(t)=exp(Lt)lnD0 for diffusion-only legacy IF; not the D-diffusion analytic solution')
        observe('legacy_own_equation_diffusion_oracle', partial['diffusion_oracle'])
        for v in spec['velocities']:
            target = exact(spec['end_time'], v)
            for method in spec['methods']:
                for n in spec['steps']:
                    d, _, stages = evolve(method, v, n, D0)
                    diff = d-target
                    l2 = float(np.sqrt(np.mean(diff*diff))/np.sqrt(np.mean(target*target)))
                    linf = float(np.max(np.abs(diff))/np.max(np.abs(target)))
                    row = dict(method=method, velocity=v, nstep=n, dt=spec['end_time']/n,
                        mass_drift=float((np.sum(d)-np.sum(D0))/np.sum(D0)), stages=stages)
                    if method == 'legacy_log_ifrk':
                        row['model_difference'] = dict(relative_L2=l2, relative_Linf=linf,
                            scope='Different semidiscrete equation; not a legacy truncation error or convergence gate')
                    else:
                        row.update(relative_L2=l2, relative_Linf=linf, relative_error=max(l2,linf))
                    if method in ('conservative_D_rk','conservative_D_ifrk'):
                        row['linear_invariant_control'] = dict(bound=gates['mass_comparison_floor_eps']*eps,
                            pass_=abs(row['mass_drift']) <= gates['mass_comparison_floor_eps']*eps)
                    partial['cases'].append(row); observe('case',row)
        # Exact linear semigroup counterexample. Nyquist hyper is retained.
        ce = spec['counterexample']; t = 1/64; e = 2**-12
        kk = np.fft.fftfreq(4)*4; rr = (np.abs(kk)/2)**8
        initial = np.array([e,e,1.0,e]); reference = np.fft.ifft(np.exp(-rr*t)*np.fft.fft(initial)).real
        closed = e+(1-e)*(-2*math.expm1(-t/256)+math.expm1(-t))/4
        coefficient = float(np.fft.ifft(-rr).real[2])
        counterexample = dict(N=4, epsilon=e, time=t, opposite_generator_coefficient=coefficient,
            expected_generator_coefficient=-127/512, exact_index0=closed, spectral_index0=float(reference[0]),
            spectral_closed_abs_difference=abs(closed-float(reference[0])),
            pass_=bool(coefficient == -127/512 and closed < 0 and abs(closed-float(reference[0])) <= gates['roundoff_error_eps']*eps),
            classification='expected_negative_exact_reference', benign_positivity_gate_applies=False,
            conclusion='No unconditional positivity guarantee for this p4 collocation semigroup')
        observe('expected_negative_counterexample',counterexample)
        z = spec['linear_stability_probe']['z']
        rk_amp = 1-z+z*z/2-z*z*z/6
        if_amp = math.exp(-z)
        stability = dict(z=z, explicit_RK3_amplification=rk_amp, IF_amplification=if_amp,
            pass_=abs(rk_amp)>1 and 0<if_amp<1,
            scope='Scalar linear diffusion stability illustration only; nonlinear correction stiffness and production performance are unvalidated')
        observe('linear_stability',stability)
    convergence, mass = [], []
    for v in spec['velocities']:
        selected = {(c['method'],c['nstep']):c for c in partial['cases'] if c['velocity'] == v}
        for method in spec['methods'][1:]:
            rows = [selected[method,n] for n in spec['steps']]
            ratios = [ratio_report(a['relative_error'],b['relative_error'],eps,gates) for a,b in zip(rows,rows[1:])]
            convergence.append(dict(velocity=v, method=method, ratios=ratios,
                finest_relative_error=rows[-1]['relative_error'],
                pass_=bool(all(r['pass_'] for r in ratios) and rows[-1]['relative_error'] <= gates['state_relative_error_max_finest'])))
        for method in ('conservative_log_rk','conservative_log_ifrk'):
            mass.append(dict(velocity=v, method=method, **mass_report(selected['legacy_log_ifrk',spec['steps'][-1]]['mass_drift'],
                selected[method,spec['steps'][-1]]['mass_drift'],eps,gates)))
    integrity = bool(all(c['pass_'] for c in partial['uniform']) and partial['diffusion_oracle']['pass_']
        and all(c['pass_'] for c in partial['semidiscrete'] if c['method'] != 'legacy_log_ifrk') and counterexample['pass_'] and stability['pass_']
        and all(c['linear_invariant_control']['pass_'] for c in partial['cases'] if 'linear_invariant_control' in c))
    eligible = bool(all(c['pass_'] for c in convergence) and all(c['pass_'] for c in mass))
    return dict(schema='srmhd-density-diffusion-probe-result-v1', pass_=integrity and eligible,
        probe_integrity_pass=integrity, benign_eligibility=eligible, candidate_adoption=False,
        native_solver_runs=0, classification=spec['classification'], scope=spec['scope'],
        rk_scheme=spec['rk'],
        finite_dt_exact_mass_claim=False, clipping=False, renormalization=False, density_filter=False,
        errors_definition='Conservative methods: relative L2 and Linf versus analytic D advection+hyperdiffusion, gate uses max of both. Legacy discrepancy is model_difference only.',
        machine_epsilon=eps, results=partial, convergence=convergence, mass_improvement=mass,
        counterexample=counterexample, linear_stability=stability, interpretation=spec['interpretation'],
        production_stability_or_performance_validated=False,
        scientific_verdict='exploratory_scalar_only_no_production_adoption')


def run(spec_path, manifest, pin, out_dir):
    science_guard()  # Must precede NumPy import and output creation.
    sources, spec = validate_manifest(manifest, pin, spec_path)
    out = new_output(out_dir, [spec_path, manifest]+[ROOT/n for n in SOURCE_NAMES])
    out.mkdir()
    old_handler = signal.getsignal(signal.SIGALRM)
    def timeout(signum, frame):
        raise TimeoutError('scientific deadline exhausted')
    try:
        signal.signal(signal.SIGALRM, timeout)
        signal.alarm(spec['runtime']['scientific_timeout_seconds'])
        with (out/'observations.jsonl').open('x') as observations:
            def progress(value):
                observations.write(json.dumps(value,sort_keys=True,allow_nan=False)+'\n')
                observations.flush()
            result = run_probe(spec,progress=progress)
        validate_manifest(manifest, pin, spec_path)
        result.update(spec_sha256=SPEC_SHA256, source_manifest_sha256=pin, source_hashes=sources,
                      sources_unchanged=True, retries=0)
        write_json(out/'summary.json', result)
        return result
    except Exception as error:
        # No traceback/environment values are included in this bounded note.
        write_json(out/'failure.json', dict(pass_=False, candidate_adoption=False, native_solver_runs=0,
            error_type=type(error).__name__,
            message=str(error) if isinstance(error,(ValueError,TimeoutError)) else 'See preserved observations; unexpected exception', partial_outputs_preserved=True,
            partial_observations_file='observations.jsonl',
            partial_observations_exist=(out/'observations.jsonl').is_file()))
        raise
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, old_handler)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    describe = sub.add_parser('describe'); describe.add_argument('--spec', type=Path, required=True)
    execute = sub.add_parser('run')
    execute.add_argument('--spec', type=Path, required=True)
    execute.add_argument('--manifest', type=Path, required=True)
    execute.add_argument('--manifest-sha256', required=True)
    execute.add_argument('--out-dir', type=Path, required=True)
    args = parser.parse_args(argv)
    if args.command == 'describe':
        print(json.dumps(load_spec(args.spec), indent=2, sort_keys=True, allow_nan=False)); return 0
    try:
        result = run(args.spec, args.manifest, args.manifest_sha256, args.out_dir)
    except Exception as error:
        print(json.dumps(dict(pass_=False,error_type=type(error).__name__,candidate_adoption=False,native_solver_runs=0)))
        return 1
    print(json.dumps({k:result[k] for k in ('pass_','probe_integrity_pass','benign_eligibility','candidate_adoption','native_solver_runs')}, sort_keys=True))
    return 0 if (result['pass_'] is True and result['probe_integrity_pass'] is True
        and result['benign_eligibility'] is True and result['candidate_adoption'] is False
        and result['native_solver_runs'] == 0) else 1


if __name__ == '__main__':
    raise SystemExit(main())
