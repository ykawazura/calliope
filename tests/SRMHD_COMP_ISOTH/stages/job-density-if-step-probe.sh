#!/bin/bash
# One fixed compute allocation. The authenticated driver owns all build/native timeouts.
set -euo pipefail
set -C
die() { echo "density-if-step-probe: $*" >&2; exit 1; }
[[ "${JOB_ID:-}" =~ ^[1-9][0-9]*$ ]] && [ "${NSLOTS:-0}" = 4 ] && [ "${NHOSTS:-0}" = 1 ] || die 'allocated4slots/1host required'
[ "$#" = 0 ] || die 'no arguments accepted'
[ "$(pwd -P)" = /gs/bs/tgh-26IDS/ua07691/calliope_srmhd_if_step_probe_20261216 ] || die 'dedicated compute root required'
for pin in DIFS_SOURCE_SHA256 DIFS_AUTH_SHA256 DIFS_POLICY_SHA256; do
    [[ "${!pin:-}" =~ ^[0-9a-f]{64}$ ]] || die 'external control pins required'
done
[[ "${DIFS_COMMIT:-}" =~ ^[0-9a-f]{40}$ ]] || die 'approved runtime commit required'
for override in DRYRUN MPIRUN CASES CASEFILE ORIGIN EXE RESOURCE PAR H_RT BUDGET PY \
    MAKEFLAGS MFLAGS MAKEOVERRIDES GNUMAKEFLAGS MAKEFILES FC F90 F90FLAGS FFLAGS \
    LDFLAGS CPPFLAGS P3DFFT_HOME BASH_ENV ENV; do
    [ -z "${!override:-}" ] || die 'inherited workflow/compiler overrides forbidden'
done
PY="${HOME}/work/venv-srmhd/bin/python"
[ -x "$PY" ] || die 'scientific interpreter unavailable'
. /etc/profile.d/modules.sh
module purge
module load cuda/12.3.2 openmpi/5.0.2-gcc fftw/3.3.10-gcc hdf5-parallel/1.14.3/gcc11.4.1 netcdf-parallel/4.9.2/gcc11.4.1
ulimit -s unlimited
export OMP_NUM_THREADS=1 OMP_STACKSIZE=512M OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export NUMPY_MADVISE_HUGEPAGE=0

exec "$PY" -I -B - "$DIFS_SOURCE_SHA256" "$DIFS_AUTH_SHA256" "$DIFS_POLICY_SHA256" "$DIFS_COMMIT" <<'BOOTSTRAP'
import time
started = time.monotonic()
deadline = started + 540

from pathlib import Path, PurePosixPath
import hashlib
import json
import math
import os
import platform
import re
import sys


def need(ok, message):
    if not ok:
        raise ValueError(message)


def plain(path):
    p = Path(os.path.abspath(path))
    need(not any(q.is_symlink() for q in (p, *p.parents)), 'aliased authority/source path')
    return p


def sha(path):
    p = plain(path)
    need(p.is_file(), 'regular authority/source file required')
    digest = hashlib.sha256()
    with p.open('rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            digest.update(block)
    return digest.hexdigest()


def read_json(path):
    def pairs(items):
        result = {}
        for key, value in items:
            need(key not in result, 'duplicate JSON key')
            result[key] = value
        return result
    return json.loads(plain(path).read_text(), object_pairs_hook=pairs,
        parse_constant=lambda value: (_ for _ in ()).throw(ValueError('nonfinite JSON')))


root = plain(Path.cwd())
need(platform.system() == 'Linux' and root == Path(
    '/gs/bs/tgh-26IDS/ua07691/calliope_srmhd_if_step_probe_20261216'),
    'exact dedicated Linux compute root required')
need(sys.flags.isolated == 1 and sys.dont_write_bytecode, 'isolated -I -B interpreter required')
need(os.environ.get('NSLOTS') == '4' and os.environ.get('NHOSTS') == '1'
     and re.fullmatch('[1-9][0-9]*', os.environ.get('JOB_ID', '')), 'allocated4slots/1host required')
need(len(sys.argv) == 5, 'four external authority arguments required')
source_pin, auth_pin, policy_pin, commit = sys.argv[1:]
need(all(re.fullmatch('[0-9a-f]{64}', pin) for pin in (source_pin, auth_pin, policy_pin))
     and re.fullmatch('[0-9a-f]{40}', commit), 'invalid external authority shape')
audit = plain(root/'audit')
need(audit.is_dir(), 'dedicated audit directory required')
source_path, auth_path, policy_path = (
    audit/'source_sha256.json', audit/'authorization.json', audit/'official_policy.json')
for path, pin in ((source_path, source_pin), (auth_path, auth_pin), (policy_path, policy_pin)):
    need(sha(path) == pin, 'external authority pin differs')

sources = read_json(source_path)
need(type(sources) is dict and len(sources) == 396, 'exact396 runtime sources required')
for name, digest in sources.items():
    n = PurePosixPath(name)
    need(n.parts and n.as_posix() == name and not n.is_absolute()
         and '..' not in n.parts and '\\' not in name, 'unsafe runtime source path')
    need(n.suffix.lower() not in ('.o', '.mod', '.a') and n.name != 'calliope',
         'compiled artifacts cannot enter runtime source authority')
    need(type(digest) is str and re.fullmatch('[0-9a-f]{64}', digest)
         and sha(root/name) == digest, 'committed runtime source changed')
stage = root/'tests/SRMHD_COMP_ISOTH/stages'
new_names = ('density_if_step_probe.py', 'density_if_step_probe_spec.json',
             'test_density_if_step_probe.py', 'job-density-if-step-probe.sh')
need(all('tests/SRMHD_COMP_ISOTH/stages/'+name in sources for name in new_names),
     'all new4 must be authenticated before driver/spec loading')

required = dict(approved=True, mode='density_if_step_probe', max_jobs=1,
    resource='cpu_4', slots=4, hosts=1, h_rt_s=600, workflow_timeout_s=540,
    points_upper=.002, core_h_upper='2/3', build_attempts_max=1,
    native_solver_runs_max=9, native_advanced_steps_max=132,
    component_rhs_budget_evaluations_max=12, nondefault_advanced_steps_max=2,
    hard_file_count=1280, hard_payload_bytes=536870912,
    retry=False, resume=False, resource_increase=False,
    source_commit=commit, source_manifest_sha256=source_pin)
authorization = read_json(auth_path)
need(type(authorization) is dict and set(authorization) == set(required),
     'exact authorization key set required')
need(all(type(authorization[key]) is type(value) and authorization[key] == value
         for key, value in required.items()), 'explicit matching authorization required')
policy = read_json(policy_path)
need(type(policy) is dict and policy.get('pass_') is True
     and policy.get('single_actor') is True and policy.get('serialized_scheduler') is True
     and policy.get('source_manifest_sha256') == source_pin, 'matching serialized policy required')
policy_scope = dict(resource='cpu_4', slots=4, hosts=1, h_rt_s=600,
                    core_h_upper='2/3', points_upper=.002)
need(all(type(policy.get(key)) is type(value) and policy[key] == value
         for key, value in policy_scope.items()), 'policy resource/charge scope differs')
stamp = policy.get('checked_unix')
need(type(stamp) in (int, float) and math.isfinite(stamp)
     and 0 <= time.time()-stamp < 86400, 'official policy must be within24h')
need(not (audit/'job_started.json').exists() and not (audit/'workflow_exit.json').exists(),
     'preserve existing workflow attempts/results')
need(time.monotonic() < deadline, 'shared workflow deadline exhausted during authentication')

# No project import or spec read precedes full runtime authentication. The driver
# revalidates saved Q and original-source authorities, builds one isolated candidate
# only with >470s left, then gates default A11, four components and four one-step
# native/checker pairs. All phase caps share this deadline; no retries/overrides.
argv = [sys.executable, '-I', '-B', str(stage/'density_if_step_probe.py'), 'workflow',
        '--source-manifest', str(source_path), '--source-sha256', source_pin,
        '--approval', str(auth_path), '--approval-sha256', auth_pin,
        '--policy', str(policy_path), '--policy-sha256', policy_pin, '--commit', commit,
        '--started-monotonic', repr(started), '--deadline-monotonic', repr(deadline)]
os.execv(sys.executable, argv)
BOOTSTRAP
