#!/usr/bin/env python3
"""Pinned, portable canonical arrays for existing 2b inputs; TSUBAME only.

build_reference(runs,out,input_manifest,input_manifest_sha256) returns
(out/manifest.json, its SHA256). The input manifest is the original plain
dict of 194 relative paths to MD5 hashes. It must be externally SHA-pinned.
No input is generated or changed. Only the builder calls Q.setup; it proves
the saved IC and independently regenerated state have identical shape,
dtype and C-order bytes before writing deduplicated allow_pickle=False NPY.

read_reference_manifest(path,sha256) returns a verified manifest dict.
verify_input_snapshot(runs,manifest) checks all 194 original files.
load_reference(run,canonical,path,sha256) returns (u,frozen_initial,detail).
The loader checks the case's original input files and the two batch files;
it does not construct a Grid, recover primitives, or call Q.setup. Integer
dimensions suffice for the existing restart reader. It preserves NPY dtype
and bytes and compares the actual IC bytewise with zero tolerance.

Schema: protocol/protocol_sha256,actual_grids/test_only,generator_source_md5,
input_manifest {sha256,hash_algorithm,file_count}, input_snapshot (all 194),
and cases[name] {canonical,input_files,initial,reference}. input_files are
case-relative names. reference has filename,shape,dtype (numpy dtype.str),
file_sha256,array_byte_sha256. The manifest hash is supplied externally,
never trusted from case metadata. Numeric initial diagnostics are frozen
generation provenance, not a demand for identical runtime recovery counts.

diagnose records actual/reference/regenerated value/bit hashes, per-field
differences and signed-zero differences. Only reference/snapshot/actual-bit
validation governs its exit; regeneration differences are report-only.
It writes a new diagnostic even on failure. Safe runtime facts exclude
environment values, host/user identifiers, paths, serials and command lines.
"""
import argparse
import copy
import hashlib
import json
import platform
import re
import sys
from pathlib import Path, PurePosixPath
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gen_ot2d_2b as Q  # noqa: E402

SCHEMA = 'ot2d-2b-canonical-reference-v1'
MANIFEST_NAME = 'manifest.json'
HEX64, HEX32 = re.compile(r'[0-9a-f]{64}'), re.compile(r'[0-9a-f]{32}')
FIELDS = dict(sr=('lnD', 'sx', 'sy', 'sz', 'bx', 'by', 'bz'),
              parent=('lnrho', 'mx', 'my', 'mz', 'bx', 'by', 'bz'))


def sha256_file(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def array_sha256(u):
    return hashlib.sha256(u.tobytes(order='C')).hexdigest()


def _pin(sha):
    if not isinstance(sha, str) or HEX64.fullmatch(sha) is None:
        raise ValueError('an external lowercase SHA256 pin is required')


def _regular(path):
    path = Path(path)
    if path.is_symlink() or not path.is_file():
        raise ValueError('missing, nonregular or symlinked file')
    return path


def _relative(value):
    if not isinstance(value, str) or not value or '\\' in value:
        raise ValueError('unsafe relative path')
    p = PurePosixPath(value)
    if p.is_absolute() or p.as_posix() != value or any(s in ('.', '..') for s in p.parts):
        raise ValueError('unsafe relative path')
    return p.parts


def _safe(root, relative):
    root = Path(root)
    if root.is_symlink() or not root.is_dir():
        raise ValueError('missing or symlinked input directory')
    p = root
    for part in _relative(relative):
        p = p/part
        if p.is_symlink():
            raise ValueError('symlink in input/reference path')
    return _regular(p)


def _pinned_json(path, sha):
    _pin(sha)
    path = _regular(path)
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != sha:
        raise ValueError('externally pinned manifest SHA256 differs')
    try:
        return json.loads(raw)
    except (ValueError, UnicodeError) as err:
        raise ValueError('manifest is not valid JSON') from err


def _input_names(canonical):
    return {'case.json', 'calliope.in', 'nproc', 'exe', 'ic/time.dat'} | {
        'ic/'+name+'.dat' for name in FIELDS[canonical['code']]}


def _snapshot_names(grids):
    names = {'cases_2b.txt', 'gates_2b.json'}
    for N in sorted(grids, reverse=True):
        for eps in Q.EPS:
            for code in Q.CODES:
                for refinement in Q.REFINEMENTS:
                    name = Q.case_name(code, N, eps, refinement)
                    names.update(name+'/'+p for p in _input_names(dict(code=code)))
    return names


def _snapshot_shape(snapshot, grids):
    if not isinstance(snapshot, dict) or len(snapshot) != 194 or set(snapshot) != _snapshot_names(grids):
        raise ValueError('input snapshot must contain the canonical 194 files')
    for path, digest in snapshot.items():
        _relative(path)
        if not isinstance(digest, str) or HEX32.fullmatch(digest) is None:
            raise ValueError('input snapshot contains an invalid MD5')


def _verify_files(root, snapshot):
    for relative, digest in snapshot.items():
        if Q.md5(_safe(root, relative)) != digest:
            raise ValueError('original input snapshot hash differs')


def _same(a, b):
    # JSON scalars/containers only; no tolerance or numeric regeneration.
    return json.dumps(a, sort_keys=True, separators=(',', ':'), allow_nan=False) == \
        json.dumps(b, sort_keys=True, separators=(',', ':'), allow_nan=False)


def _array_shape(canonical):
    N = canonical['N']
    if isinstance(N, bool) or not isinstance(N, int) or N < 16 or N & (N-1):
        raise ValueError('invalid canonical grid')
    if canonical['grid'] != [N, N, 2] or canonical['code'] not in Q.CODES:
        raise ValueError('canonical state shape differs')
    return (7, N, 2, N//2+1)


def _array_valid(u, canonical, descriptor=None):
    if not isinstance(u, np.ndarray) or u.shape != _array_shape(canonical) or u.dtype != np.dtype('complex128'):
        raise ValueError('canonical array shape or dtype differs')
    if not np.isfinite(u).all():
        raise ValueError('canonical array contains nonfinite coefficients')
    if descriptor is not None:
        if list(u.shape) != descriptor.get('shape') or u.dtype.str != descriptor.get('dtype'):
            raise ValueError('NPY shape/dtype differs from reference descriptor')
        if array_sha256(u) != descriptor.get('array_byte_sha256'):
            raise ValueError('reference array byte SHA256 differs')


def _actual_ic(run, canonical):
    code, N = canonical['code'], canonical['N']
    reader = Q.G if code == 'sr' else Q.PG
    size = N*2*(N//2+1)*np.dtype('<c16').itemsize
    for name in reader.NAMES:
        if _safe(run, 'ic/'+name+'.dat').stat().st_size != size:
            raise ValueError('IC field does not contain one complete record')
    _safe(run, 'ic/time.dat')
    if {p.name for p in (Path(run)/'ic').iterdir()} != {n+'.dat' for n in reader.NAMES}|{'time.dat'}:
        raise ValueError('IC file set differs')
    times = np.atleast_1d(np.loadtxt(Path(run)/'ic/time.dat', skiprows=1))
    if times.shape != (2,) or not np.all(times == 0):
        raise ValueError('IC times are not both zero')
    # The readers only need these integer dimensions; do not build FFT grids.
    dims = SimpleNamespace(nkx=N, nkz=2, nky=N//2+1)
    lk, sk, bk, tt = reader.read_restart(str(Path(run)/'ic'), dims)
    u = np.array([lk]+list(sk)+list(bk))
    _array_valid(u, canonical)
    return u


def _manifest_valid(manifest):
    if not isinstance(manifest, dict) or manifest.get('schema') != SCHEMA:
        raise ValueError('wrong fixed-reference schema')
    grids = manifest['actual_grids']
    if manifest.get('protocol') != Q.protocol_definition(grids) or \
            manifest.get('protocol_sha256') != Q.protocol_sha256(grids) or \
            type(manifest.get('test_only')) is not bool or manifest['test_only'] != (tuple(grids) != Q.GRIDS):
        raise ValueError('fixed-reference protocol differs')
    if manifest.get('generator_source_md5') != Q.md5(Path(Q.__file__)):
        raise ValueError('generator source MD5 differs from the frozen reference')
    pin = manifest['input_manifest']
    _pin(pin.get('sha256'))
    if pin.get('hash_algorithm') != 'md5' or pin.get('file_count') != 194:
        raise ValueError('original input manifest binding differs')
    _snapshot_shape(manifest['input_snapshot'], grids)
    if set(manifest['cases']) != set(Q.case_names(grids)):
        raise ValueError('fixed-reference case matrix differs')
    for name, entry in manifest['cases'].items():
        canonical = entry['canonical']
        if name != Q.case_name(canonical['code'], canonical['N'], canonical['eps'], canonical['refinement']):
            raise ValueError('fixed-reference case identity differs')
        _array_shape(canonical)
        expected = {p: manifest['input_snapshot'][name+'/'+p] for p in _input_names(canonical)}
        if entry.get('input_files') != expected or not isinstance(entry.get('initial'), dict):
            raise ValueError('case input/frozen metadata binding differs')
        ref = entry['reference']
        for key in ('file_sha256', 'array_byte_sha256'):
            _pin(ref.get(key))
        if ref.get('filename') != 'array_'+ref['array_byte_sha256']+'.npy':
            raise ValueError('reference filename is not a safe canonical basename')
        if ref.get('shape') != list(_array_shape(canonical)) or ref.get('dtype') != np.dtype('complex128').str:
            raise ValueError('reference array descriptor shape/dtype differs')
    return manifest


def read_reference_manifest(path, sha256):
    path = Path(path)
    if path.parent.is_symlink():
        raise ValueError('reference directory may not be symlinked')
    return _manifest_valid(_pinned_json(path, sha256))


def verify_input_snapshot(runs, manifest):
    _manifest_valid(manifest)
    _verify_files(runs, manifest['input_snapshot'])
    return dict(pass_=True, file_count=194, input_manifest_sha256=manifest['input_manifest']['sha256'])


def _reference_array(path, entry):
    ref = entry['reference']
    file = _safe(Path(path).parent, ref['filename'])
    if sha256_file(file) != ref['file_sha256']:
        raise ValueError('reference NPY file SHA256 differs')
    try:
        u = np.load(file, allow_pickle=False)
    except (OSError, ValueError, TypeError) as err:
        raise ValueError('cannot load reference NPY safely') from err
    _array_valid(u, entry['canonical'], ref)
    return u


def _case_snapshot(run, manifest):
    run = Path(run)
    if run.is_symlink() or run.name not in manifest['cases']:
        raise ValueError('run is not a canonical nonsymlinked reference case')
    entry = manifest['cases'][run.name]
    _verify_files(run, entry['input_files'])
    _verify_files(run.parent, {p: manifest['input_snapshot'][p] for p in ('cases_2b.txt', 'gates_2b.json')})
    cj = json.loads(_safe(run, 'case.json').read_text())
    if not _same(cj.get('initial'), entry['initial']) or any(not _same(cj.get(k), v) for k, v in entry['canonical'].items()):
        raise ValueError('case metadata differs from frozen canonical scalars/initial')
    if cj.get('protocol_sha256') != manifest['protocol_sha256']:
        raise ValueError('case protocol binding differs')
    return entry


def load_reference(run, canonical, path, sha256):
    manifest = read_reference_manifest(path, sha256)
    entry = _case_snapshot(run, manifest)
    if not _same(canonical, entry['canonical']):
        raise ValueError('requested canonical case differs from the fixed reference')
    wanted = _reference_array(path, entry)
    actual = _actual_ic(run, entry['canonical'])
    if actual.dtype != wanted.dtype or actual.shape != wanted.shape or actual.tobytes() != wanted.tobytes():
        raise ValueError('actual IC differs bytewise from fixed canonical reference')
    detail = dict(mode='fixed_reference', manifest_sha256=sha256,
                  input_manifest_sha256=manifest['input_manifest']['sha256'], protocol_sha256=manifest['protocol_sha256'],
                  generator_source_md5=manifest['generator_source_md5'], case=Path(run).name,
                  reference=copy.deepcopy(entry['reference']), actual_ic_array_byte_sha256=array_sha256(actual),
                  bit_equal=True, initial_origin='frozen_generation_metadata')
    return wanted, copy.deepcopy(entry['initial']), detail


def build_reference(runs, out, input_manifest, input_manifest_sha256):
    snapshot = _pinned_json(input_manifest, input_manifest_sha256)
    runs, out = Path(runs), Path(out)
    if runs.is_symlink() or out.is_symlink() or out.exists():
        raise ValueError('input root must be nonsymlinked and reference output must be new')
    rr, oo = runs.resolve(), out.resolve()
    if oo == rr or rr in oo.parents or oo in rr.parents:
        raise ValueError('reference output must lie outside the input tree')
    gates = json.loads(_safe(runs, 'gates_2b.json').read_text())
    grids = gates['actual_grids']
    protocol = Q.protocol_definition(grids)
    if gates.get('protocol') != protocol or gates.get('protocol_sha256') != Q.protocol_sha256(grids) or gates.get('pass_') is not True:
        raise ValueError('input batch protocol/static gates differ')
    _snapshot_shape(snapshot, grids)
    _verify_files(runs, snapshot)
    prepared, arrays, paired = {}, {}, {}
    for N in sorted(grids, reverse=True):
        for eps in Q.EPS:
            for code in Q.CODES:
                for refinement in Q.REFINEMENTS:
                    canonical = Q.expected_case(code, N, eps, refinement)
                    name = canonical['case']
                    cj = json.loads(_safe(runs, name+'/case.json').read_text())
                    if any(not _same(cj.get(k), v) for k, v in canonical.items()) or cj.get('gates', {}).get('pass_') is not True:
                        raise ValueError('input metadata differs from regenerated canonical specification')
                    g, m, regenerated, initial = Q.setup(code, N, eps, refinement)
                    _array_valid(regenerated, canonical)
                    actual = _actual_ic(runs/name, canonical)
                    if regenerated.dtype != actual.dtype or regenerated.shape != actual.shape or regenerated.tobytes() != actual.tobytes():
                        raise ValueError('generation-side regenerated state differs bytewise from actual IC')
                    if initial.get('pass_') is not True:
                        raise ValueError('generation-side static gates did not pass')
                    digest = array_sha256(regenerated)
                    pair = (code, N, eps)
                    if pair in paired and paired[pair] != digest:
                        raise ValueError('coarse/half canonical IC arrays differ')
                    paired.setdefault(pair, digest)
                    if digest in arrays and (arrays[digest].shape != regenerated.shape or arrays[digest].dtype != regenerated.dtype):
                        raise ValueError('deduplicated byte digest has conflicting shape/dtype')
                    arrays.setdefault(digest, regenerated)
                    prepared[name] = dict(canonical=canonical, initial=copy.deepcopy(cj['initial']),
                                          input_files={p: snapshot[name+'/'+p] for p in sorted(_input_names(canonical))},
                                          reference=dict(filename='array_'+digest+'.npy', shape=list(regenerated.shape),
                                                         dtype=regenerated.dtype.str, array_byte_sha256=digest))
    # Freeze only after every actual IC agrees; no partial output on validation failure.
    _verify_files(runs, snapshot)
    out.mkdir(parents=True, exist_ok=False)
    files = {}
    for digest, u in arrays.items():
        file = out/('array_'+digest+'.npy')
        with file.open('xb') as handle:
            np.save(handle, u, allow_pickle=False)
        files[digest] = sha256_file(file)
    for entry in prepared.values():
        entry['reference']['file_sha256'] = files[entry['reference']['array_byte_sha256']]
    manifest = dict(schema=SCHEMA, protocol=protocol, protocol_sha256=Q.protocol_sha256(grids),
                    actual_grids=list(grids), test_only=protocol['test_only'], generator_source_md5=Q.md5(Path(Q.__file__)),
                    input_manifest=dict(sha256=input_manifest_sha256, hash_algorithm='md5', file_count=194),
                    input_snapshot=snapshot, cases=prepared)
    _manifest_valid(manifest)
    file = out/MANIFEST_NAME
    with file.open('x') as handle:
        json.dump(manifest, handle, indent=1, allow_nan=False)
        handle.write('\n')
    return file, sha256_file(file)


def _value_sha(u):
    bits = np.ascontiguousarray(u).view(np.uint64).copy()
    magnitude = bits & np.uint64(0x7fffffffffffffff)
    bits[magnitude == 0] = 0
    return hashlib.sha256(bits.tobytes()).hexdigest()


def _comparison(a, b, code):
    result = dict(bit_equal=a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes(),
                  value_equal=bool(np.array_equal(a, b)), fields={})
    for i, name in enumerate(FIELDS[code]):
        aa, bb = np.ascontiguousarray(a[i]), np.ascontiguousarray(b[i])
        ua, ub = aa.view(np.uint64), bb.view(np.uint64)
        changes = (ua != ub).reshape(aa.shape+(2,)).any(axis=-1)
        zeros = ((ua & np.uint64(0x7fffffffffffffff)) == 0) & ((ub & np.uint64(0x7fffffffffffffff)) == 0)
        with np.errstate(over='ignore', invalid='ignore'):
            largest = float(np.abs(aa-bb).max())
        result['fields'][name] = dict(a_bit_sha256=array_sha256(aa), b_bit_sha256=array_sha256(bb),
            a_value_sha256=_value_sha(aa), b_value_sha256=_value_sha(bb),
            coefficient_bit_differences=int(np.count_nonzero(changes)), value_differences=int(np.count_nonzero(aa != bb)),
            signed_zero_differences=int(np.count_nonzero(zeros & (ua != ub))),
            max_abs_difference=largest if np.isfinite(largest) else None)
    return result


def _runtime_info():
    info = dict(python=platform.python_version(), numpy=np.__version__, architecture=platform.machine(),
                operating_system=platform.system(), cpu_model=None, numpy_cpu_features=[])
    try:
        for line in Path('/proc/cpuinfo').read_text().splitlines():
            if line.startswith('model name'):
                info['cpu_model'] = line.split(':', 1)[1].strip()
                break
    except OSError:
        pass
    core = getattr(np, '_core', getattr(np, 'core', None))
    module = getattr(core, '_multiarray_umath', None)
    features = getattr(module, '__cpu_features__', {})
    info['numpy_cpu_features'] = sorted(k for k, enabled in features.items() if enabled is True)
    return info


def diagnose(run, manifest, sha256, out):
    out = Path(out)
    if out.exists() or out.is_symlink():
        raise FileExistsError('diagnostic output must be a new file')
    result = dict(schema='ot2d-2b-reference-diagnostic-v1', diagnostic_only=True,
                  mandatory_reference_match=False, regenerated_is_report_only=True,
                  runtime=_runtime_info(), errors=[], comparisons={})
    try:
        definition = read_reference_manifest(manifest, sha256)
        entry = definition['cases'][Path(run).name]
        canonical = entry['canonical']
        reference = _reference_array(manifest, entry)
        actual = _actual_ic(run, canonical)
        result['comparisons']['actual_reference'] = _comparison(actual, reference, canonical['code'])
        _case_snapshot(run, definition)
        result['mandatory_reference_match'] = result['comparisons']['actual_reference']['bit_equal']
    except (OSError, ValueError, KeyError, TypeError) as err:
        result['errors'].append(dict(stage='mandatory_reference', error_type=type(err).__name__,
                                     reason=str(err) if type(err) is ValueError else type(err).__name__))
    if 'reference' in locals() and 'canonical' in locals():
        try:
            regenerated = Q.setup(canonical['code'], canonical['N'], canonical['eps'], canonical['refinement'])[2]
            _array_valid(regenerated, canonical)
            result['comparisons']['reference_regenerated'] = _comparison(reference, regenerated, canonical['code'])
            if 'actual' in locals():
                result['comparisons']['actual_regenerated'] = _comparison(actual, regenerated, canonical['code'])
        except (OSError, ValueError, KeyError, TypeError, FloatingPointError) as err:
            result['errors'].append(dict(stage='report_only_regeneration', error_type=type(err).__name__,
                                         reason=str(err) if type(err) is ValueError else type(err).__name__))
    if result['comparisons'].get('actual_reference', {}).get('bit_equal') is False:
        result['errors'].append(dict(stage='mandatory_reference', error_type='ActualReferenceByteMismatch'))
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open('x') as handle:
        json.dump(result, handle, indent=1, allow_nan=False)
        handle.write('\n')
    return result


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = ap.add_subparsers(dest='command', required=True)
    build = sub.add_parser('build')
    build.add_argument('--runs', type=Path, default=Q.DEFAULT_OUT)
    build.add_argument('--out', type=Path, required=True)
    build.add_argument('--input-manifest', type=Path, required=True)
    build.add_argument('--input-manifest-sha256', required=True)
    diag = sub.add_parser('diagnose')
    diag.add_argument('run', type=Path)
    diag.add_argument('--manifest', type=Path, required=True)
    diag.add_argument('--sha256', required=True)
    diag.add_argument('--out', type=Path, required=True)
    args = ap.parse_args(argv)
    if args.command == 'build':
        path, pin = build_reference(args.runs, args.out, args.input_manifest, args.input_manifest_sha256)
        print('fixed canonical reference SHA256:', pin)
        return 0
    result = diagnose(args.run, args.manifest, args.sha256, args.out)
    print('fixed canonical reference match:', result['mandatory_reference_match'])
    return 0 if result['mandatory_reference_match'] else 1


if __name__ == '__main__':
    sys.exit(main())
