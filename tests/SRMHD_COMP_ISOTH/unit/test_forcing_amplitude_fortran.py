#!/usr/bin/env python3
"""Actual cold N64 OU amplitude-pair component tests; execute on TSUBAME only.

Reuse the unchanged grid driver and its byte readers. No solver, MPI launcher,
FFT or candidate evolution is run, and importing this module runs no driver.
Compare normalized absolute coefficient differences within each compiler build;
the numerical allowance checks implementation linearity, not MHD accuracy.
"""
import argparse
import copy
import importlib
import json
import math
import re
import struct
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import test_forcing_grid_fortran as T  # noqa: E402

N, NSTEPS, RECORDS, STAGES = 64, 3328, 6657, 9984
NORMALIZED_ATOL = 1e-11
CHI = {'weak': .01, 'strong': .03}
SCHEMA = 'srmhd-forcing-amplitude-component-v1'


def controls_from_strong(original):
    """Copy canonical data, never modify a shared production module/global."""
    controls = {}
    for label, chi in CHI.items():
        cj = copy.deepcopy(original)
        cj.update(nstep=NSTEPS, t_end=NSTEPS*cj['dt'])
        cj['forcing']['chi'] = chi
        cj['forcing']['amplitude'] = chi*(cj['h']+cj['B0']**2)/cj['T_A']
        controls[label] = cj
    return controls


def normalized_difference(a, b, amplitude_a, amplitude_b):
    """No near-zero coefficient or stochastic sample enters a denominator."""
    if len(a) != len(b) or not all(math.isfinite(v) and v > 0 for v in (amplitude_a, amplitude_b)):
        raise ValueError('invalid amplitude comparison dimensions/normalizers')
    if not all(math.isfinite(x) for x in (*a, *b)):
        raise ValueError('nonfinite amplitude comparison')
    return max((abs(x/amplitude_a-y/amplitude_b) for x, y in zip(a, b)), default=0.)


def coefficient_record(handle, header, expected):
    event = struct.unpack(T.ENDIAN+'q', T.exact_bytes(handle, 8))[0]
    if event != expected:
        raise ValueError('raw record order differs')
    count = 4*header['nfields']*header['raw_modes']
    values = struct.unpack(T.ENDIAN+str(count)+'d', T.exact_bytes(handle, 8*count))
    seed = T.exact_bytes(handle, 4*header['nseed'])
    return values, seed


def compare_raw_pair(weak, strong):
    """All 6657 a/b records and every exact fin_seed, not just trace headers."""
    maximum, worst_event = 0., 0
    with Path(weak).open('rb') as a, Path(strong).open('rb') as b:
        ha, hb = T.read_header(a, b'FORCOU01'), T.read_header(b, b'FORCOU01')
        if {k:v for k, v in ha.items() if k != 'amplitude'} != {k:v for k, v in hb.items() if k != 'amplitude'} \
                or ha['records'] != RECORDS:
            raise ValueError('pair controls/order/record count differ')
        aa, ab = ha['amplitude'], hb['amplitude']
        if aa != [aa[0]]*2 or ab != [ab[0]]*2:
            raise ValueError('the two canonical field amplitudes must agree')
        startup_error, first_update_error = None, None
        for event in range(RECORDS):
            va, sa = coefficient_record(a, ha, event)
            vb, sb = coefficient_record(b, hb, event)
            if sa != sb:
                raise ValueError('paired amplitude changed actual RNG states')
            error = normalized_difference(va, vb, aa[0], ab[0])
            if error > maximum:
                maximum, worst_event = error, event
            if event == 0:
                startup_error = error
            if event == 1:
                first_update_error = error
        if a.read(1) or b.read(1):
            raise ValueError('extra raw records')
    return dict(records=RECORDS, maximum_normalized_absolute_difference=maximum,
                worst_event=worst_event, startup_difference=startup_error, first_update_difference=first_update_error,
                rng_states_bit_equal_at_every_event=True,
                definition='max over every raw a/b Re/Im value of |weak/Aweak-strong/Astrong|; fixed positive raw amplitudes',
                tolerance=NORMALIZED_ATOL)


def first_two_records(path):
    with Path(path).open('rb') as f:
        header = T.read_header(f, b'FORCOU01')
        startup, _ = coefficient_record(f, header, 0)
        update, _ = coefficient_record(f, header, 1)
    return header, startup, update


@unittest.skipIf(T.COMPILER is None, 'gfortran unavailable; load the TSUBAME GNU compiler')
class ForcingAmplitudeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(T.STAGES))
        cls.P = importlib.import_module('gen_driven_perf')
        cls.original = cls.P.expected_case('cold_N64_n110')
        cls.controls = controls_from_strong(cls.original)
        paths = (T.MODULE, T.COMMON, T.ADVANCE, T.DRIVER, Path(T.__file__), Path(cls.P.__file__), Path(__file__))
        cls.sources = {p.relative_to(T.ROOT).as_posix(): T.sha256(p) for p in paths}
        cls.tmp = tempfile.TemporaryDirectory(prefix='forcing_amplitude_component_')
        cls.addClassCleanup(cls.tmp.cleanup)
        cls.top, cls.executables, cls.results = Path(cls.tmp.name), {}, {}
        version = subprocess.run([T.COMPILER, '--version'], text=True, capture_output=True, check=True, timeout=15)
        cls.evidence = dict(schema=SCHEMA, compiler=Path(T.COMPILER).name,
                            compiler_version=version.stdout.splitlines()[0], sources_sha256=cls.sources,
                            controls={label:dict(N=N, dt=cj['dt'], theta=cj['theta'], h=cj['h'], B0=cj['B0'],
                                                T_A=cj['T_A'], forcing=cj['forcing']) for label, cj in cls.controls.items()},
                            nstep=NSTEPS, raw_records=RECORDS, native_stage_count_reference=STAGES,
                            normalized_absolute_tolerance=NORMALIZED_ATOL, byte_order=sys.byteorder, builds={},
                            interpretation='actual unchanged forcing component, not production force-history dump or MHD amplitude response')
        for build, flags in T.FLAGS.items():
            work = cls.top/build
            work.mkdir()
            options = [*flags, *T.TRAPS, '-J', str(work), '-I', str(work), '-I', str(T.MODULE.parent)]
            commands = [[T.COMPILER, *options, '-DFORCING_GRID_STUBS', '-c', str(T.DRIVER), '-o', str(work/'stubs.o')],
                        [T.COMPILER, *options, '-c', str(T.MODULE), '-o', str(work/'actual.o')],
                        [T.COMPILER, *options, str(T.DRIVER), str(work/'stubs.o'), str(work/'actual.o'), '-o', str(work/'driver')]]
            for command in commands:
                result = subprocess.run(command, cwd=work, text=True, capture_output=True, timeout=90)
                if result.returncode:
                    raise RuntimeError(build+' actual forcing compile/link failed:\n'+result.stdout+result.stderr)
            cls.executables[build] = work/'driver'
            cls.evidence['builds'][build] = dict(flags=[*flags, *T.TRAPS], isolated_modules=True,
                                                 production_source_sha256=cls.sources, traces={}, raw_pair={},
                                                 projected_pair={}, startup={}, negative_seed={}, negative_dt={})

    def run_component(self, build, label, variant='canonical'):
        key = build, label, variant
        if key in self.results:
            return self.results[key]
        cj = self.controls[label]
        full_namelist = self.P.namelist(cj)
        nml = {k:copy.deepcopy(full_namelist[k]) for k in ('force', 'forced_fields')}
        dt = cj['dt']
        if variant == 'seed':
            nml['force']['stir_seed'] += 1
        elif variant == 'dt':
            dt *= .5
        elif variant != 'canonical':
            raise ValueError('unknown negative fixture')
        work = self.top/build/(label+'_'+variant)
        work.mkdir()
        input_path, raw_path, sample_path = work/'force.in', work/'raw.bin', work/'samples.bin'
        input_path.write_text(self.P.C.render(nml))
        # Common's filename argument is length100: use names local to cwd.
        run = subprocess.run([str(self.executables[build]), str(N), input_path.name, repr(dt), str(NSTEPS),
                              raw_path.name, sample_path.name], cwd=work, text=True, capture_output=True, timeout=90)
        self.assertEqual(run.returncode, 0, build+'/'+label+'/'+variant+' '+run.stdout+run.stderr)
        self.assertNotIn('ASSERT', run.stdout)
        self.assertNotIn('ABORT', run.stdout)
        self.assertEqual(re.findall(r'^GRID\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s*$', run.stdout, re.M),
                         [('64', '64', '64', '64', '33', '64')])
        self.assertEqual(re.findall(r'^COUNTS\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s*$', run.stdout, re.M),
                         [('6657', '6656', '9984', '7')])
        raw, sample = T.inspect_raw(raw_path), T.inspect_samples(sample_path)
        for header in (raw['header'], sample['header']):
            self.assertEqual(header['dt'], dt)
            self.assertEqual(header['Lz'], 2*math.pi)
            self.assertEqual(header['amplitude'], [cj['forcing']['amplitude']]*2)
            self.assertEqual(header['frequency'], [cj['forcing']['frequency']]*2)
            self.assertEqual(header['stir_seed'], nml['force']['stir_seed'])
        result = dict(raw=raw, sample=sample, raw_path=raw_path, sample_path=sample_path,
                      forcing_input_sha256=T.sha256(input_path))
        self.results[key] = result
        self.evidence['builds'][build]['traces'][label+'_'+variant] = dict(
            raw=raw, sample=sample, forcing_input_sha256=result['forcing_input_sha256'])
        return result

    def test_controls_use_same_cold_grid_dt_and_only_changed_raw_amplitude(self):
        self.assertEqual(self.P.expected_case('cold_N64_n110'), self.original)
        for label, chi in CHI.items():
            cj = self.controls[label]
            self.assertEqual((cj['N'], cj['theta'], cj['h'], cj['sigma0'], cj['A']), (64, .01, 1.04, 10., .1))
            self.assertEqual(cj['dt'], cj['T_A']/832)
            self.assertEqual(cj['forcing']['chi'], chi)
            self.assertEqual(cj['forcing']['fields'], ['mx', 'my'])
            self.assertEqual(cj['forcing']['stir_seed'], 314159)
            self.assertEqual(cj['forcing']['kmin'], [0., 0., 1.])
            self.assertEqual(cj['forcing']['kmax'], [2., 2., 1.])
            self.assertEqual(cj['forcing']['frequency'], [0., -.5*cj['v_A']])
            self.assertEqual(cj['forcing']['amplitude'], chi*(cj['h']+cj['B0']**2)/cj['T_A'])
        w, s = [copy.deepcopy(self.P.namelist(self.controls[label])) for label in ('weak', 'strong')]
        for nml in (w, s):
            for field in ('amplitudes(1)', 'amplitudes(2)'):
                del nml['forced_fields'][field]
        self.assertEqual(w, s)

    def test_every_raw_a_b_and_rng_event_matches_after_fixed_amplitude_normalization(self):
        for build in T.FLAGS:
            w, s = [self.run_component(build, label) for label in ('weak', 'strong')]
            comparison = compare_raw_pair(w['raw_path'], s['raw_path'])
            self.assertLessEqual(comparison['maximum_normalized_absolute_difference'], NORMALIZED_ATOL)
            self.assertEqual(w['raw']['seed_state_sha256'], s['raw']['seed_state_sha256'])
            self.evidence['builds'][build]['raw_pair'] = dict(comparison, pass_=True,
                weak_trace_sha256=w['raw']['trace_sha256'], strong_trace_sha256=s['raw']['trace_sha256'])

    def test_projected_samples_preserve_amplitude_scaling_and_actual_cache_checks(self):
        for build in T.FLAGS:
            w, s = [self.run_component(build, label) for label in ('weak', 'strong')]
            aw, ass = [self.controls[label]['forcing']['amplitude'] for label in ('weak', 'strong')]
            differences = []
            for a, b, expected in zip(w['sample']['samples'], s['sample']['samples'], T.EVENTS):
                self.assertEqual(a['event'], expected)
                self.assertEqual(b['event'], expected)
                va = [x for row in a['coefficients_ReIm_fx_fy_fz'] for x in row]
                vb = [x for row in b['coefficients_ReIm_fx_fy_fz'] for x in row]
                error = normalized_difference(va, vb, aw, ass)
                self.assertLessEqual(error, NORMALIZED_ATOL)
                differences.append(dict(event=expected, normalized_absolute_difference=error))
            self.evidence['builds'][build]['projected_pair'] = dict(pass_=True, events=differences,
                validations=w['sample']['validations'], weak_sha256=w['sample']['sha256'], strong_sha256=s['sample']['sha256'])

    def test_coherent_startup_zero_projector_and_unused_b_draws_remain(self):
        for build in T.FLAGS:
            records = {}
            for label in CHI:
                r = self.run_component(build, label)
                h, startup, _ = first_two_records(r['raw_path'])
                self.assertTrue(r['raw']['zero_projector_raw_mode_nonzero'])
                self.assertTrue(r['raw']['all_updated_b_zero'])
                self.assertTrue(all(x/h['amplitude'][0] == .5 for x in startup))
                self.assertNotEqual(r['raw']['startup_sha256'], r['raw']['first_update_sha256'])
                records[label] = dict(initial_a_equals_b=True, normalized_startup_Re_Im=.5,
                                      zero_projector_raw_mode_retained=True, updated_b_zero_but_unused_draws_retained=True)
            self.evidence['builds'][build]['startup'] = records

    def test_changed_seed_breaks_normalized_first_update_and_rng_correspondence(self):
        for build in T.FLAGS:
            a, b = [self.run_component(build, 'weak', variant) for variant in ('canonical', 'seed')]
            ha, sa, ua = first_two_records(a['raw_path'])
            hb, sb, ub = first_two_records(b['raw_path'])
            self.assertEqual(sa, sb)
            self.assertNotEqual(a['raw']['seed_state_sha256'], b['raw']['seed_state_sha256'])
            error = normalized_difference(ua, ub, ha['amplitude'][0], hb['amplitude'][0])
            self.assertGreater(error, NORMALIZED_ATOL)
            self.assertNotEqual(a['raw']['coefficient_sha256'], b['raw']['coefficient_sha256'])
            self.evidence['builds'][build]['negative_seed'] = dict(first_update_rejects_allowance=True,
                normalized_first_update_difference=error, rng_states_differ=True)

    def test_changed_dt_breaks_normalized_first_update_with_identical_draws(self):
        for build in T.FLAGS:
            a, b = [self.run_component(build, 'weak', variant) for variant in ('canonical', 'dt')]
            ha, sa, ua = first_two_records(a['raw_path'])
            hb, sb, ub = first_two_records(b['raw_path'])
            self.assertEqual(sa, sb)
            self.assertEqual(a['raw']['seed_state_sha256'], b['raw']['seed_state_sha256'])
            error = normalized_difference(ua, ub, ha['amplitude'][0], hb['amplitude'][0])
            self.assertGreater(error, NORMALIZED_ATOL)
            self.assertNotEqual(a['raw']['coefficient_sha256'], b['raw']['coefficient_sha256'])
            self.evidence['builds'][build]['negative_dt'] = dict(first_update_rejects_allowance=True,
                normalized_first_update_difference=error, rng_states_bit_equal=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--report', type=Path)
    parser.add_argument('-v', '--verbose', action='store_true')
    args = parser.parse_args(argv)
    if args.report is not None and (args.report.exists() or args.report.is_symlink() or not args.report.parent.is_dir()
            or any(p.is_symlink() for p in args.report.absolute().parents)):
        raise ValueError('report must be a new non-aliased file in an existing directory')
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(ForcingAmplitudeTests)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    evidence = copy.deepcopy(getattr(ForcingAmplitudeTests, 'evidence', dict(schema=SCHEMA)))
    builds = evidence.get('builds', {})
    complete = set(builds) == set(T.FLAGS) and all(
        b['raw_pair'].get('pass_') and b['projected_pair'].get('pass_') and set(b['startup']) == set(CHI)
        and b['negative_seed'].get('first_update_rejects_allowance')
        and b['negative_dt'].get('first_update_rejects_allowance') for b in builds.values())
    sources = getattr(ForcingAmplitudeTests, 'sources', {})
    unchanged = bool(sources) and all(T.sha256(T.ROOT/name) == pin for name, pin in sources.items())
    passed = bool(result.wasSuccessful() and not result.skipped and result.testsRun == 6 and complete and unchanged)
    evidence.update(pass_=passed, coverage_complete=bool(complete), tests_run=result.testsRun,
                    skips=len(result.skipped), failures=len(result.failures), errors=len(result.errors), sources_unchanged=unchanged,
                    scientific_verdict='not_assessed',
                    comparison_scope='normalized absolute amplitude linearity within each build; no cross-build equality or MHD response proportionality')
    if args.report is not None:
        with args.report.open('x') as f:
            f.write(json.dumps(evidence, indent=2, allow_nan=False)+'\n')
    return 0 if passed else 1


if __name__ == '__main__':
    raise SystemExit(main())
