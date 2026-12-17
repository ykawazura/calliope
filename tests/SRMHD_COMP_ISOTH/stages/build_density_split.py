#!/usr/bin/env python3
"""Build the pinned density-split candidate once in its approved CPU allocation.

Only externally bound committed files enter a fresh build directory. Installed
dependencies may use normal symlinks; their resolved bytes have fixed hashes.
The original source pool, dependencies and old binaries are never modified.
This driver neither submits a job nor runs the resulting solver.

The external source map binds the new committed blobs (including this driver,
params and advance); an old registry may supply path names, never old hashes.
No fixed historical source count or old executable authority is accepted in
place of that map. Existing build_monitor_bmean.py is unchanged.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import shlex
import shutil
import signal
import subprocess
import sys
import time

ROOT_NAME = 'calliope_srmhd_density_split_native_20261213'
ARCH_SHA256 = '71b2d5b999dbfd29c5c3afa8aaaf76fbe70da04dabdcbc7269658e09cb6db6e4'
ARCH_MD5 = '7f936b01e2532d60e6b1411d4f5d69f9'
LIBRARY_PINS = {
    'lib/libp3dfft.a': '9d7fa30869174b7f2c6a64ae23b1fab2498413e89b66165d61389799256595fd',
    'include/p3dfft.h': '8acb6f2faa296e853881ed92ac6851cbae550c112e8a79c8073c537a24263a77',
    'include/p3dfft.mod': '66785b2790bd662d3cbd9d5d21558a77cd1e465aea42e05a12b00832b902eb05',
}
LIBRARY_MD5 = 'e32c3d354b70e1ca6210e72ff740be17'
MPIF90 = '/apps/t4/rhel9/free/openmpi/5.0.2-gcc/bin/mpif90'
MAKE = '/usr/bin/make'
EXPECTED_FLAGS = (
    '-DGNU -O3 -march=znver3 -mtune=znver4 -fallow-argument-mismatch '
    '-ffree-line-length-none -DMEASURE -DSTRIDE1 -DFFTW -fopenmp -DOPENMP'
).split()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def plain(path, *, file=False):
    path = Path(os.path.abspath(path))
    require(not any(p.is_symlink() for p in (path, *path.parents)),
            'required source/output path contains an alias')
    require(not file or path.is_file(), 'required regular file is missing')
    return path


def relative(name):
    p = PurePosixPath(name)
    require(bool(name) and not p.is_absolute() and p.as_posix() == name
            and '..' not in p.parts and '\\' not in name, 'unsafe manifest path')
    require(p.suffix.lower() not in ('.o', '.mod', '.a') and p.name != 'calliope',
            'compiled artifacts cannot enter the committed source pool')
    return p


def descriptor(path):
    path = plain(path, file=True)
    sha, md5, size = hashlib.sha256(), hashlib.md5(), 0
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            sha.update(block); md5.update(block); size += len(block)
    return dict(size=size, sha256=sha.hexdigest(), md5=md5.hexdigest())


def external_descriptor(path):
    # Installed-library aliases are intentional; this never relaxes plain()
    # for the committed source pool or build/output destinations.
    reported = Path(os.path.abspath(path))
    resolved = reported.resolve(strict=True)
    return dict(reported_path=str(reported), resolved_path=str(resolved),
                **descriptor(resolved))


def source_manifest(root, path, pin):
    require(re.fullmatch('[0-9a-f]{64}', pin) is not None, 'invalid source SHA256')
    require(descriptor(path)['sha256'] == pin, 'external source manifest pin differs')
    def pairs(items):
        result = {}
        for key, value in items:
            require(key not in result, 'duplicate source manifest key')
            result[key] = value
        return result
    data = json.loads(plain(path, file=True).read_text(), object_pairs_hook=pairs)
    require(isinstance(data, dict) and bool(data), 'plain committed-source map required')
    for name, wanted in data.items():
        relative(name)
        require(isinstance(wanted, str) and re.fullmatch('[0-9a-f]{64}', wanted),
                'invalid source descriptor')
        require(descriptor(root/name)['sha256'] == wanted, 'committed source differs: '+name)
    required = {'Makefile', 'Makefile.in', 'src/Makefile',
                'src/model/SRMHD_COMP_ISOTH/advance.F90',
                'src/model/SRMHD_COMP_ISOTH/params.F90',
                'tests/SRMHD_COMP_ISOTH/stages/build_density_split.py'}
    require(required <= set(data), 'incomplete committed build source authority')
    require('arch/tsubame.in' not in data, 'external architecture must remain separately pinned')
    return data


def dependencies(arch, arch_pin, library):
    require(arch_pin == ARCH_SHA256, 'unreviewed architecture SHA256')
    result = {'arch': external_descriptor(arch)}
    require(result['arch']['sha256'] == arch_pin and result['arch']['md5'] == ARCH_MD5,
            'original architecture bytes differ')
    for name, pin in LIBRARY_PINS.items():
        result[name] = external_descriptor(library/name)
        require(result[name]['sha256'] == pin, 'reviewed P3DFFT dependency differs: '+name)
    require(result['lib/libp3dfft.a']['md5'] == LIBRARY_MD5, 'original ESTIMATE library differs')
    return result


def compute_guard(root):
    require(root.name == ROOT_NAME and Path.cwd() == root,
            'run only from the new isolated density-split source root')
    require(os.environ.get('NSLOTS') == '4' and os.environ.get('NHOSTS') == '1'
            and re.fullmatch('[1-9][0-9]*', os.environ.get('JOB_ID', '')) is not None,
            'an approved four-slot single-host compute allocation is required')
    require(sys.flags.isolated == 1 and sys.dont_write_bytecode,
            'invoke the build driver with Python -I -B')


def command(argv, cwd, env, timeout, output=None):
    """Kill the whole compiler/make process group on timeout, never retry."""
    started = time.monotonic()
    process, pending = None, None

    def stop_group():
        try:
            os.killpg(process.pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
        try:
            return process.communicate(timeout=2)
        except subprocess.TimeoutExpired:
            try:
                os.killpg(process.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            return process.communicate()

    def cancel(signum, frame):
        nonlocal pending
        # A signal can arrive during Popen before its return value is assigned.
        if process is None:
            pending = signum
            return
        stop_group()
        raise SystemExit(128+signum)

    old_term = signal.signal(signal.SIGTERM, cancel)
    try:
        process = subprocess.Popen(argv, cwd=cwd, env=env, start_new_session=True,
                                   stdout=output if output is not None else subprocess.PIPE,
                                   stderr=subprocess.STDOUT, text=True)
        if pending is not None:
            cancel(pending, None)
        timed_out = False
        try:
            stdout, _ = process.communicate(timeout=timeout)
        except subprocess.TimeoutExpired:
            timed_out = True
            stdout, _ = stop_group()
    finally:
        signal.signal(signal.SIGTERM, old_term)
    return dict(argv=list(argv), cwd=str(cwd), timeout_s=timeout,
                returncode=process.returncode, timed_out=timed_out,
                elapsed_s=time.monotonic()-started, stdout=stdout)


def clean_environment():
    env = dict(os.environ)
    # Do not print environment values. Drop inherited make/compiler overrides.
    for name in ('MAKEFLAGS', 'MFLAGS', 'MAKEOVERRIDES', 'GNUMAKEFLAGS',
                 'MAKEFILES', 'GCC_EXEC_PREFIX', 'COMPILER_PATH', 'LIBRARY_PATH',
                 'CPATH', 'C_INCLUDE_PATH', 'CPLUS_INCLUDE_PATH'):
        env.pop(name, None)
    for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        env[name] = '1'
    env['LC_ALL'] = 'C'
    return env


def effective_variables(stdout, library):
    values = dict(line.split(' = ', 1) for line in stdout.splitlines() if ' = ' in line)
    require(shlex.split(values.get('F90FLAGS', '')) == EXPECTED_FLAGS,
            'production flags differ; reassociation/fast-math is not permitted')
    require('-L'+str(library)+'/lib/' in shlex.split(values.get('LIBS', '')),
            'ESTIMATE library override did not reach the link recipe')
    return values


def build(args):
    root = plain(Path(__file__).absolute().parents[3])
    compute_guard(root)
    require(re.fullmatch('[0-9a-f]{40}', args.commit) is not None, 'full source commit required')
    work = plain(args.work)
    require(work == root/('build_density_split_'+args.commit[:12]) and not work.exists(),
            'fresh dedicated build directory required')
    receipt = plain(args.out_build_receipt)
    require(receipt.parent == root/'audit' and receipt.parent.is_dir()
            and re.fullmatch(r'[A-Za-z0-9_.-]+\.json', receipt.name), 'new audit receipt required')
    log = receipt.with_suffix('.log'); attempt = receipt.with_suffix('.attempt.json')
    binary = plain(root/'bin'/('calliope_srmhd_density_split_'+args.commit[:12]))
    for path in (receipt, log, attempt, binary):
        require(not path.exists() and not path.is_symlink(), 'preserve previous build artifacts')
    manifest_path = plain(args.source_manifest, file=True)
    require(manifest_path == root/'audit/source_sha256.json', 'canonical external source manifest required')
    sources = source_manifest(root, manifest_path, args.source_sha256)
    library = Path(os.path.abspath(args.library_root))
    require(re.fullmatch(r'/[A-Za-z0-9_./-]+', str(library)) is not None,
            'library path cannot contain make expansion or shell syntax')
    before = dependencies(args.arch_source, args.arch_sha256, library)
    with attempt.open('x') as stream:
        json.dump(dict(commit=args.commit, source_manifest_sha256=args.source_sha256,
                       native_solver_runs=0, retries=0, job_id=int(os.environ['JOB_ID'])), stream, indent=2)
        stream.write('\n')
    work.mkdir()
    for name, pin in sources.items():
        target = work/relative(name); target.parent.mkdir(parents=True, exist_ok=True)
        with plain(root/name, file=True).open('rb') as source, target.open('xb') as output:
            shutil.copyfileobj(source, output)
        require(descriptor(target)['sha256'] == pin, 'committed copy differs')
    (work/'arch').mkdir(exist_ok=True)
    arch = work/'arch/tsubame.in'
    with Path(before['arch']['resolved_path']).open('rb') as source, arch.open('xb') as output:
        shutil.copyfileobj(source, output)
    require(descriptor(arch)['sha256'] == args.arch_sha256, 'architecture copy differs')
    env = clean_environment()
    variables = ['arch=tsubame', 'MODEL=SRMHD_COMP_ISOTH', 'USE_OPENMP=yes', 'DEBG=no',
                 'P3DFFT_HOME='+str(library)]
    result = dict(schema='srmhd-density-split-build-v1', pass_=False,
                  commit=args.commit, source_manifest_sha256=args.source_sha256,
                  source_files=len(sources), work=str(work), binary_path=str(binary),
                  dependencies=before, serial=True, native_solver_runs=0, retries=0,
                  scope='Commit identity is supplied by the externally approved archive authority. '
                        'Pinned arch and P3DFFT files only; system dynamic-library closure is not fingerprinted.')
    try:
        info = [command([MPIF90, option], work, env, 15)
                for option in ('--version', '--showme', '--showme:command')]
        result['compiler'] = info
        require(all(x['returncode'] == 0 and not x['timed_out'] for x in info),
                'compiler identity observation failed')
        shown = command([MAKE, '-s', '--no-print-directory', '-C', 'src', *variables, 'print'], work, env, 15)
        result['effective_make_variables'] = shown
        require(shown['returncode'] == 0 and not shown['timed_out'], 'make variable inspection failed')
        values = effective_variables(shown['stdout'], library)
        result['compile_flags'] = shlex.split(values['F90FLAGS'])
        with log.open('x') as stream:
            compiled = command([MAKE, '-j1', *variables], work, env, 180, stream)
        result['build_command'] = compiled; result['compile_wall_s'] = compiled['elapsed_s']
        result['build_log'] = dict(path=str(log), **descriptor(log))
        require(compiled['returncode'] == 0 and not compiled['timed_out'], 'serial build failed or timed out')
        product = plain(work/'calliope', file=True)
        binary.parent.mkdir(exist_ok=True)
        with product.open('rb') as source, binary.open('xb') as output:
            shutil.copyfileobj(source, output)
        binary.chmod(0o700)
        binary_info = descriptor(binary)
        require(binary_info == descriptor(product), 'published candidate binary differs')
        result['binary'] = dict(path=binary.relative_to(root).as_posix(), **binary_info)
        result['pass_'] = True
    except Exception as error:
        result['error'] = dict(type=type(error).__name__, message=str(error))
    result['source_unchanged'] = source_manifest(root, manifest_path, args.source_sha256) == sources
    result['dependencies_unchanged'] = dependencies(args.arch_source, args.arch_sha256, library) == before
    require(result['source_unchanged'] and result['dependencies_unchanged'], 'source/dependencies changed during build')
    with receipt.open('x') as stream:
        json.dump(result, stream, indent=2, allow_nan=False); stream.write('\n')
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('source-manifest', 'out-build-receipt', 'work'):
        parser.add_argument('--'+name, type=Path, required=True)
    parser.add_argument('--arch-source', '--arch', dest='arch_source', type=Path, required=True)
    parser.add_argument('--library-root', '--p3dfft-home', dest='library_root', type=Path, required=True)
    for name in ('source-sha256', 'commit', 'arch-sha256'):
        parser.add_argument('--'+name, required=True)
    args = parser.parse_args(argv)
    result = build(args)
    print(json.dumps(dict(pass_=result['pass_'], receipt=str(args.out_build_receipt),
                          binary=result.get('binary'), native_solver_runs=0)))
    return 0 if result['pass_'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
