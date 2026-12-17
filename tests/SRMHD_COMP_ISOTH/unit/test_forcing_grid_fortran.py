#!/usr/bin/env python3
"""Actual forcing component traces on dynamic N32/N64 grids (TSUBAME only).

Importing this module never compiles or runs a driver. The standalone Fortran
uses the unchanged production force/common source with serial ownership stubs;
there is no FFT, MPI launcher, MHD integration or qsub. --report writes a new
receipt only after the complete suite, with successful and failed status kept
distinct. Exact comparisons are within each compiler build, not across flags.
"""
import argparse
import copy
import filecmp
import hashlib
import importlib
import json
import math
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
STAGES = HERE.parent/'stages'
MODULE = ROOT/'src/model/SRMHD_COMP_ISOTH/force.F90'
COMMON = ROOT/'src/force_common.F90'
ADVANCE = MODULE.parent/'advance.F90'
DRIVER = HERE/'forcing_grid_driver.F90'
COMPILER = shutil.which('gfortran')
FLAGS = {'debug': ['-O0', '-g', '-fcheck=all', '-Wall', '-Wextra'],
         'fast': ['-O3', '-ffast-math']}
TRAPS = ['-ffpe-trap=invalid,zero,overflow']
ENDIAN = '<' if sys.byteorder == 'little' else '>'
EVENTS = [0, 1, 2, 3327, 3328, 6655, 6656]
EXPECTED_MODES = [[kx, ky, kz] for ky, kz in ((0, 1), (1, 1), (1, -1), (2, 1), (2, -1))
                  for kx in (0, 1, 2, -2, -1)]


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024*1024), b''):
            digest.update(block)
    return digest.hexdigest()


def exact_bytes(handle, count):
    data = handle.read(count)
    if len(data) != count:
        raise ValueError('truncated component trace')
    return data


def read_header(handle, magic):
    if exact_bytes(handle, 8) != magic:
        raise ValueError('component trace magic differs')
    nf, nk, ns, nstep, records = struct.unpack(ENDIAN+'5i', exact_bytes(handle, 20))
    if (nf, nk, nstep) != (2, 25, 3328) or not 0 < ns < 1000:
        raise ValueError('unexpected component trace dimensions')
    dt, lz, seed = struct.unpack(ENDIAN+'ddi', exact_bytes(handle, 20))
    amplitude = list(struct.unpack(ENDIAN+str(nf)+'d', exact_bytes(handle, 8*nf)))
    flat = struct.unpack(ENDIAN+str(2*nf)+'d', exact_bytes(handle, 16*nf))
    frequency = [list(flat[2*i:2*i+2]) for i in range(nf)]
    names = [exact_bytes(handle, 100).decode('ascii').rstrip() for _ in range(nf)]
    axes = [struct.unpack(ENDIAN+str(nf*nk)+'i', exact_bytes(handle, 4*nf*nk)) for _ in range(3)]
    modes = [[axes[d][nf*m] for d in range(3)] for m in range(nk)]
    if modes != EXPECTED_MODES or any(axes[d][nf*m] != axes[d][nf*m+1] for d in range(3) for m in range(nk)):
        raise ValueError('ordered raw modes or field correspondence differs')
    if names != ['mx', 'my'] or not all(math.isfinite(x) for x in (dt, lz, *amplitude, *flat)):
        raise ValueError('invalid component controls')
    return dict(nfields=nf, raw_modes=nk, nseed=ns, nstep=nstep, records=records,
                dt=dt, Lz=lz, stir_seed=seed, amplitude=amplitude, frequency=frequency,
                field_names=names, ordered_modes=modes)


def inspect_raw(path):
    """Inspect every actual coefficient and RNG-state record without NumPy."""
    coefficients, seeds = hashlib.sha256(), hashlib.sha256()
    with Path(path).open('rb') as f:
        header = read_header(f, b'FORCOU01')
        if header['records'] != 6657:
            raise ValueError('raw update record count differs')
        values_count = 4*header['nfields']*header['raw_modes']
        record_coeff_bytes = 8*values_count
        first_update, startup, zero_mode_nonzero = None, None, False
        for event in range(header['records']):
            index = struct.unpack(ENDIAN+'q', exact_bytes(f, 8))[0]
            if index != event:
                raise ValueError('raw event ordering differs')
            raw = exact_bytes(f, record_coeff_bytes)
            values = struct.unpack(ENDIAN+str(values_count)+'d', raw)
            if not all(math.isfinite(x) for x in values):
                raise ValueError('nonfinite raw OU coefficient')
            split = values_count//2
            if event == 0:
                if values[:split] != values[split:]:
                    raise ValueError('initial a/b differ from inherited coherent startup')
                startup = raw
                zero_mode_nonzero = any(x != 0 for x in values[:4])
            elif any(x != 0 for x in values[split:]):
                raise ValueError('actual common b was not zero after update')
            if event == 1:
                first_update = raw
            coefficients.update(raw)
            seeds.update(exact_bytes(f, 4*header['nseed']))
        if f.read(1):
            raise ValueError('extra raw records')
    return dict(header=header, trace_sha256=sha256(path), coefficient_sha256=coefficients.hexdigest(),
                seed_state_sha256=seeds.hexdigest(), startup_sha256=hashlib.sha256(startup).hexdigest(),
                first_update_sha256=hashlib.sha256(first_update).hexdigest(),
                zero_projector_raw_mode_nonzero=zero_mode_nonzero, all_updated_b_zero=True)


def inspect_samples(path):
    with Path(path).open('rb') as f:
        header = read_header(f, b'FORSMP01')
        if header['records'] != 7:
            raise ValueError('selected sample count differs')
        samples = []
        for expected in EVENTS:
            event = struct.unpack(ENDIAN+'q', exact_bytes(f, 8))[0]
            if event != expected:
                raise ValueError('selected sample event ordering differs')
            coefficients = []
            for mode in EXPECTED_MODES:
                values = struct.unpack(ENDIAN+'6d', exact_bytes(f, 48))
                if not all(math.isfinite(x) for x in values) or values[4:] != (0., 0.):
                    raise ValueError('projected coefficients nonfinite or guide component nonzero')
                if mode[:2] == [0, 0] and any(x != 0 for x in values):
                    raise ValueError('zero-projector sample is not zero')
                coefficients.append(list(values))
            if not any(value != 0 for row in coefficients for value in row):
                raise ValueError('selected projected sample is zero')
            samples.append(dict(event=event, coefficients_ReIm_fx_fy_fz=coefficients))
        if f.read(1):
            raise ValueError('extra selected samples')
    return dict(header=header, sha256=sha256(path), samples=samples,
                validations='actual driver checks analytic P, Hermitian partners, divergence, guide/unused zero and stage2/3 cache')


@unittest.skipIf(COMPILER is None, 'gfortran unavailable; load the TSUBAME GNU compiler')
class ForcingGridTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(STAGES))
        cls.P = importlib.import_module('gen_driven_perf')
        cls.controls = {state: cls.P.expected_case(state+'_N64_n110') for state in ('cold', 'hot')}
        cls.sources = {p.relative_to(ROOT).as_posix(): sha256(p) for p in
                       (MODULE, COMMON, ADVANCE, DRIVER, Path(__file__), Path(cls.P.__file__))}
        cls.tmp = tempfile.TemporaryDirectory(prefix='forcing_grid_component_')
        cls.addClassCleanup(cls.tmp.cleanup)
        cls.top, cls.executables, cls.results = Path(cls.tmp.name), {}, {}
        version = subprocess.run([COMPILER, '--version'], text=True, capture_output=True, check=True, timeout=15)
        cls.evidence = dict(schema='srmhd-forcing-grid-component-v1',
                            compiler=Path(COMPILER).name, compiler_version=version.stdout.splitlines()[0],
                            sources_sha256=cls.sources, controls={state: dict(dt=c['dt'], forcing=c['forcing'],
                            T_A=c['T_A'], theta=c['theta'], h=c['h'], B0=c['B0']) for state, c in cls.controls.items()},
                            nstep=3328, raw_records=6657, native_stage_count_reference=9984,
                            byte_order=sys.byteorder, builds={},
                            interpretation='unchanged actual forcing component and controls; no production force dump or FFT/MPI/MHD execution')
        for build, flags in FLAGS.items():
            work = cls.top/build
            work.mkdir()
            options = [*flags, *TRAPS, '-J', str(work), '-I', str(work), '-I', str(MODULE.parent)]
            commands = [[COMPILER, *options, '-DFORCING_GRID_STUBS', '-c', str(DRIVER), '-o', str(work/'stubs.o')],
                        [COMPILER, *options, '-c', str(MODULE), '-o', str(work/'actual.o')],
                        [COMPILER, *options, str(DRIVER), str(work/'stubs.o'), str(work/'actual.o'), '-o', str(work/'driver')]]
            for command in commands:
                result = subprocess.run(command, cwd=work, text=True, capture_output=True, timeout=90)
                if result.returncode:
                    raise RuntimeError(build+' actual forcing compile/link failed:\n'+result.stdout+result.stderr)
            cls.executables[build] = work/'driver'
            cls.evidence['builds'][build] = dict(flags=[*flags, *TRAPS],
                                                isolated_modules=True, production_source_sha256=cls.sources,
                                                pairs={}, samples={}, negative_seed={}, negative_dt={})

    def run_component(self, build, state, N, variant='canonical'):
        key = (build, state, N, variant)
        if key in self.results:
            return self.results[key]
        cj = self.controls[state]
        force = self.P.namelist(cj)
        nml = {k: copy.deepcopy(force[k]) for k in ('force', 'forced_fields')}
        dt = cj['dt']
        if variant == 'seed':
            nml['force']['stir_seed'] += 1
        elif variant == 'dt':
            dt *= .5
        elif variant != 'canonical':
            raise ValueError('unknown negative fixture')
        work = self.top/build/('%s_N%d_%s' % (state, N, variant))
        work.mkdir()
        input_path, trace_path, sample_path = work/'force.in', work/'raw.bin', work/'samples.bin'
        input_path.write_text(self.P.C.render(nml))
        # Common's existing filename dummy is length 100. Work-relative names
        # keep the real input reader independent of a long TMPDIR prefix.
        result = subprocess.run([str(self.executables[build]), str(N), input_path.name, repr(dt), '3328',
                                 trace_path.name, sample_path.name], cwd=work, text=True, capture_output=True, timeout=90)
        self.assertEqual(result.returncode, 0, build+'/'+state+'/'+str(N)+' '+result.stdout+result.stderr)
        self.assertNotIn('ASSERT', result.stdout)
        self.assertNotIn('ABORT', result.stdout)
        grids = re.findall(r'^GRID\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s*$', result.stdout, re.M)
        self.assertEqual(grids, [tuple(str(x) for x in (N, N, N, N, N//2+1, N))])
        counts = re.findall(r'^COUNTS\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s*$', result.stdout, re.M)
        self.assertEqual(counts, [('6657', '6656', '9984', '7')])
        raw, sample = inspect_raw(trace_path), inspect_samples(sample_path)
        for h in (raw['header'], sample['header']):
            self.assertEqual(h['dt'], dt)
            self.assertEqual(h['Lz'], 2*math.pi)
            self.assertEqual(h['amplitude'], [cj['forcing']['amplitude']]*2)
            self.assertEqual(h['frequency'], [cj['forcing']['frequency']]*2)
            self.assertEqual(h['stir_seed'], nml['force']['stir_seed'])
        record = dict(raw=raw, sample=sample, N=N, trace_path=trace_path, sample_path=sample_path,
                      forcing_input_sha256=sha256(input_path))
        self.results[key] = record
        return record

    def test_canonical_controls_match_the_frozen_common_dt_contract(self):
        for state, theta in (('cold', .01), ('hot', 1.)):
            cj = self.controls[state]
            self.assertEqual(cj['theta'], theta)
            self.assertEqual(cj['forcing']['fields'], ['mx', 'my'])
            self.assertEqual(cj['forcing']['chi'], .03)
            self.assertEqual(cj['forcing']['kmin'], [0., 0., 1.])
            self.assertEqual(cj['forcing']['kmax'], [2., 2., 1.])
            self.assertEqual(cj['forcing']['stir_seed'], 314159)
            self.assertEqual(cj['dt'], cj['T_A']/832)
            self.assertEqual(cj['forcing']['frequency'], [0., -.5*cj['v_A']])
            self.assertEqual(cj['forcing']['amplitude'], .03*(cj['h']+cj['B0']**2)/cj['T_A'])

    def test_every_raw_update_is_bit_equal_between_dynamic_grids(self):
        for build in FLAGS:
            for state in ('cold', 'hot'):
                a, b = [self.run_component(build, state, N) for N in (32, 64)]
                self.assertTrue(filecmp.cmp(a['trace_path'], b['trace_path'], shallow=False))
                self.assertEqual(a['raw'], b['raw'])
                self.evidence['builds'][build]['pairs'][state] = dict(
                    raw_bit_equal=True, records=6657, ordered_modes=EXPECTED_MODES,
                    actual_header=a['raw']['header'],
                    forcing_input_sha256_N32=a['forcing_input_sha256'], forcing_input_sha256_N64=b['forcing_input_sha256'],
                    raw_trace_sha256_N32=a['raw']['trace_sha256'], raw_trace_sha256_N64=b['raw']['trace_sha256'],
                    coefficient_sha256=a['raw']['coefficient_sha256'], seed_state_sha256=a['raw']['seed_state_sha256'],
                    raw_zero_mode_retained=a['raw']['zero_projector_raw_mode_nonzero'])

    def test_projected_samples_and_unchanged_cache_match_between_grids(self):
        for build in FLAGS:
            for state in ('cold', 'hot'):
                a, b = [self.run_component(build, state, N) for N in (32, 64)]
                self.assertTrue(filecmp.cmp(a['sample_path'], b['sample_path'], shallow=False))
                self.assertEqual(a['sample'], b['sample'])
                self.evidence['builds'][build]['samples'][state] = dict(
                    sample_bit_equal=True, sample_sha256_N32=a['sample']['sha256'],
                    sample_sha256_N64=b['sample']['sha256'], events=EVENTS,
                    selected_samples=a['sample']['samples'], validations=a['sample']['validations'])

    def test_coherent_startup_and_projected_zero_mode_keep_raw_rng_state(self):
        for build in FLAGS:
            for state in ('cold', 'hot'):
                record = self.run_component(build, state, 32)
                self.assertTrue(record['raw']['zero_projector_raw_mode_nonzero'])
                self.assertTrue(record['raw']['all_updated_b_zero'])
                self.assertNotEqual(record['raw']['startup_sha256'], record['raw']['first_update_sha256'])
                self.assertEqual(record['sample']['header']['ordered_modes'][0], [0, 0, 1])

    def test_changed_seed_changes_actual_first_update_not_just_header(self):
        for build in FLAGS:
            a, b = [self.run_component(build, 'cold', 32, v) for v in ('canonical', 'seed')]
            self.assertEqual(a['raw']['startup_sha256'], b['raw']['startup_sha256'])
            self.assertNotEqual(a['raw']['first_update_sha256'], b['raw']['first_update_sha256'])
            self.assertNotEqual(a['raw']['coefficient_sha256'], b['raw']['coefficient_sha256'])
            self.evidence['builds'][build]['negative_seed'] = dict(
                first_update_coefficients_differ=True, coefficient_sha256=b['raw']['coefficient_sha256'],
                trace_sha256=b['raw']['trace_sha256'], seed_state_sha256=b['raw']['seed_state_sha256'])

    def test_changed_dt_changes_actual_coefficients_with_same_random_draws(self):
        for build in FLAGS:
            a, b = [self.run_component(build, 'cold', 32, v) for v in ('canonical', 'dt')]
            self.assertEqual(a['raw']['startup_sha256'], b['raw']['startup_sha256'])
            self.assertEqual(a['raw']['seed_state_sha256'], b['raw']['seed_state_sha256'])
            self.assertNotEqual(a['raw']['first_update_sha256'], b['raw']['first_update_sha256'])
            self.assertNotEqual(a['raw']['coefficient_sha256'], b['raw']['coefficient_sha256'])
            self.evidence['builds'][build]['negative_dt'] = dict(
                first_update_coefficients_differ=True, rng_states_identical=True,
                coefficient_sha256=b['raw']['coefficient_sha256'], trace_sha256=b['raw']['trace_sha256'])


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    p.add_argument('--report', type=Path)
    p.add_argument('-v', '--verbose', action='store_true')
    a = p.parse_args(argv)
    if a.report is not None and (a.report.exists() or a.report.is_symlink() or not a.report.parent.is_dir()
                                or any(q.is_symlink() for q in a.report.absolute().parents)):
        raise ValueError('report must be a new non-aliased file in an existing directory')
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(ForcingGridTests)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    evidence = copy.deepcopy(getattr(ForcingGridTests, 'evidence', dict(schema='srmhd-forcing-grid-component-v1')))
    builds = evidence.get('builds', {})
    complete = set(builds) == set(FLAGS) and all(
        set(v['pairs']) == {'cold', 'hot'} and set(v['samples']) == {'cold', 'hot'}
        and v['negative_seed'].get('first_update_coefficients_differ')
        and v['negative_dt'].get('first_update_coefficients_differ') for v in builds.values())
    sources = getattr(ForcingGridTests, 'sources', {})
    unchanged = bool(sources) and all(sha256(ROOT/name) == digest for name, digest in sources.items())
    passed = bool(result.wasSuccessful() and not result.skipped and result.testsRun == 6 and complete and unchanged)
    evidence.update(pass_=passed, coverage_complete=bool(complete), tests_run=result.testsRun,
                    skips=len(result.skipped), failures=len(result.failures), errors=len(result.errors),
                    sources_unchanged=unchanged, scientific_verdict='not_assessed',
                    comparison_scope='bit equality within a build only; no cross-debug/fast equality claim')
    if a.report is not None:
        payload = json.dumps(evidence, indent=2, allow_nan=False)+'\n'
        with a.report.open('x') as f:
            f.write(payload)
    return 0 if passed else 1


if __name__ == '__main__':
    raise SystemExit(main())
