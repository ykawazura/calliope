#!/bin/bash
# Run inside one separately approved cpu_4 allocation. Never submits a job.
set -euo pipefail
set -C
die() { echo "density-diffusion-probe: $*" >&2; exit 1; }
[[ "${JOB_ID:-}" =~ ^[1-9][0-9]*$ ]] && [ "${NSLOTS:-0}" = 4 ] && [ "${NHOSTS:-0}" = 1 ] || die 'allocated4slots/1host required'
[ "$#" = 0 ] || die 'no arguments accepted'
[ "$(basename "$(pwd -P)")" = calliope_srmhd_density_probe_20261213 ] || die 'dedicated fresh root required'
[[ "${PROBE_SOURCE_SHA256:-}" =~ ^[0-9a-f]{64}$ ]] || die 'external source manifest pin required'
[ -z "${DRYRUN:-}${MPIRUN:-}${CASES:-}${CASEFILE:-}${ORIGIN:-}${EXE:-}${RESOURCE:-}${PAR:-}${H_RT:-}${BUDGET:-}" ] || die 'inherited workflow overrides forbidden'
PY=${PY:-${HOME}/work/venv-srmhd/bin/python}
[ -x "$PY" ] || die 'scientific interpreter unavailable'
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export NUMPY_MADVISE_HUGEPAGE=0

exec "$PY" -I -B - "$PROBE_SOURCE_SHA256" <<'WORKFLOW'
from pathlib import Path
import hashlib
import json
import os
import re
import signal
import subprocess
import sys
import time

def need(ok, message):
    if not ok:
        raise ValueError(message)

root = Path.cwd()
audit = root/'audit'
stage = root/'tests/SRMHD_COMP_ISOTH/stages'
manifest = audit/'probe_sources.json'
authorization = audit/'authorization.json'
policy = audit/'official_policy.json'
out = root/'tests/SRMHD_COMP_ISOTH/runs/density_diffusion_probe_20261213'
pin = sys.argv[1]
need(root.name == 'calliope_srmhd_density_probe_20261213', 'dedicated root required')
need(audit.is_dir(), 'audit directory required')
for p in (root, audit, manifest, authorization, policy):
    need(not any(q.is_symlink() for q in (p, *p.parents)), 'aliased control path')
need(not out.exists(), 'preserve existing scientific output')
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
need(sha(manifest) == pin, 'source manifest pin differs')
expected = {'tests/SRMHD_COMP_ISOTH/stages/'+n for n in (
    'density_diffusion_probe.py', 'test_density_diffusion_probe.py',
    'density_diffusion_probe_spec.json', 'job-density-diffusion-probe.sh')}
source = json.loads(manifest.read_text())
need(isinstance(source, dict) and set(source) == expected, 'exact four-source authority required')
for name, digest in source.items():
    need(isinstance(digest, str) and re.fullmatch('[0-9a-f]{64}', digest), 'invalid source digest')
    p = root/name
    need(p.is_file() and not any(q.is_symlink() for q in (p, *p.parents)), 'plain source required')
    need(sha(p) == digest, 'source changed')
auth = json.loads(authorization.read_text())
required = dict(approved=True, mode='density_diffusion_probe', max_jobs=1,
    resource='cpu_4', slots=4, hosts=1, h_rt_s=900, workflow_timeout_s=720,
    scientific_timeout_s=600, points_upper=0.003, core_h_upper=1.0,
    native_solver_runs_max=0, retry=False, resume=False, resource_increase=False,
    source_manifest_sha256=pin)
need(all(auth.get(k) == v for k, v in required.items()), 'explicit matching authorization required')
rules = json.loads(policy.read_text())
need(rules.get('single_actor') is True and rules.get('serialized_scheduler') is True,
     'single scheduler actor receipt required')
checked = rules.get('checked_unix')
need(type(checked) in (int, float) and 0 <= time.time()-checked < 86400,
     'official policy must have been checked within24h')
need(rules.get('source_manifest_sha256') == pin, 'policy receipt source differs')
with (audit/'job_started.json').open('x') as f:
    json.dump(dict(job_id=int(os.environ['JOB_ID']), source_manifest_sha256=pin,
        native_solver_runs_max=0, workflow_timeout_s=720, scientific_timeout_s=600,
        resource='cpu_4', slots=4, h_rt_s=900), f, indent=2)
    f.write('\n')
deadline = time.monotonic()+720

def timed(command, log, maximum):
    remaining = min(maximum, deadline-time.monotonic()-10)
    need(remaining > 0, 'shared workflow deadline exhausted')
    with log.open('x') as handle:
        child = subprocess.Popen(command, stdout=handle, stderr=subprocess.STDOUT,
                                 start_new_session=True)
        try:
            return child.wait(timeout=remaining)
        except subprocess.TimeoutExpired:
            try:
                os.killpg(child.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass
            try:
                child.wait(timeout=5)
            except subprocess.TimeoutExpired:
                try:
                    os.killpg(child.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                child.wait()
            return 124

spec = stage/'density_diffusion_probe_spec.json'
meta_report = audit/'stdlib_tests.json'
meta = [sys.executable, '-I', '-B', str(stage/'test_density_diffusion_probe.py'),
        '--stdlib-only', '--spec', str(spec), '--report', str(meta_report)]
status = timed(meta, audit/'stdlib_tests.log', 45)
if status == 0:
    m = json.loads(meta_report.read_text())
    need(m.get('pass_') is True and m.get('skips') == m.get('errors') == m.get('failures') == 0,
         'stdlib tests did not pass without skips')
    need(m.get('tests', 0) > 0, 'empty stdlib test suite')
    command = [sys.executable, '-I', '-B', str(stage/'density_diffusion_probe.py'), 'run',
               '--spec', str(spec), '--manifest', str(manifest), '--manifest-sha256', pin,
               '--out-dir', str(out)]
    status = timed(command, audit/'science.log', 600)
    if status == 0:
        summary = json.loads((out/'summary.json').read_text())
        need(summary.get('pass_') is True and summary.get('probe_integrity_pass') is True
             and summary.get('benign_eligibility') is True, 'scientific probe gates did not pass')
        need(summary.get('candidate_adoption') is False and summary.get('native_solver_runs') == 0,
             'scalar probe must not claim production adoption')
unchanged = all(sha(root/name) == digest for name, digest in source.items())
need(unchanged, 'source changed during execution')
with (audit/'workflow_exit.json').open('x') as f:
    json.dump(dict(status=status, sources_unchanged=unchanged,
        source_manifest_sha256=pin, scientific_result=(out/'summary.json').is_file(),
        native_solver_runs=0, qsub_calls=0, retry=False), f, indent=2)
    f.write('\n')
print('density-diffusion-probe workflow exit', status)
raise SystemExit(status)
WORKFLOW
