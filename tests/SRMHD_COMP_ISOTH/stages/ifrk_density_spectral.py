#!/usr/bin/env python3
"""Compute-only spectral log-density diagnostic with verbatim production kernels.

Local callers may use byte extraction, prescribed input metadata and strict parsers.
The direct DFT adapter is not a test of P3DFFT packing or MPI transposes.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path, PurePosixPath
import platform
import re
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SPEC = HERE / 'ifrk_density_spectral_spec.json'
SPEC_SHA256 = 'edcad48ef8d4f376215f4842a06a6f59ecb2cc3e1439e3374a12010595471eef'
SCHEMA = 'srmhd-ifrk-density-spectral-context-v1'
ANALYSIS_SCHEMA = 'srmhd-ifrk-density-spectral-analysis-v1'
METHODS = ('eSSPIFRK1', 'eSSPIFRK2', 'eSSPIFRK3')
DENSITY_METHODS = ('add_density_diffusion_correction', 'get_imp_terms_tintg')
CONTEXT, ANALYSIS = 'spectral_context.json', 'analysis.json'


def need(condition, message):
    if not condition:
        raise ValueError(message)


def plain(path):
    p = Path(path)
    need(p.is_absolute() and '..' not in p.parts and not any(q.is_symlink() for q in (p, *p.parents)), 'plain absolute path required')
    return p


def relative(name):
    p = PurePosixPath(name)
    need(bool(p.parts) and p.as_posix() == name and not p.is_absolute() and '..' not in p.parts and '\\' not in name, 'unsafe relative path')
    return name


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read_json(path):
    def pairs(items):
        d = {}
        for k, v in items:
            need(k not in d, 'duplicate JSON key')
            d[k] = v
        return d
    return json.loads(plain(path).read_text(), object_pairs_hook=pairs,
                      parse_constant=lambda x: (_ for _ in ()).throw(ValueError('nonfinite JSON')))


def pinned(path, pin):
    need(type(pin) is str and re.fullmatch('[0-9a-f]{64}', pin), 'SHA256 pin required')
    need(sha(plain(path).read_bytes()) == pin, 'artifact SHA256 differs')
    return read_json(path)


def write_json(path, value):
    text = json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + '\n'
    with plain(path).open('x') as f:
        f.write(text)


def write_bytes(path, data):
    with plain(path).open('xb') as f:
        f.write(data)


def read_spec():
    return pinned(SPEC, SPEC_SHA256)


def compute_guard(environ=None, system=None, isolated=None, no_bytecode=None, root=None, cwd=None):
    s = read_spec()
    r = plain(ROOT if root is None else root)
    e = os.environ if environ is None else environ
    need((sys.flags.isolated if isolated is None else isolated) == 1 and bool(sys.dont_write_bytecode if no_bytecode is None else no_bytecode), 'compute requires -I -B')
    need((platform.system() if system is None else system) == 'Linux' and str(r) == s['remote_root'] and plain(Path.cwd() if cwd is None else cwd) == r, 'dedicated Linux compute root/cwd required')
    need(e.get('NSLOTS') == '4' and e.get('NHOSTS') == '1' and re.fullmatch('[1-9][0-9]*', e.get('JOB_ID', '')), 'allocated4slots/1host required')


def locations(out_dir=None, context=None):
    out = plain(ROOT / read_spec()['output'])
    if out_dir is not None:
        need(plain(out_dir) == out, 'noncanonical output root')
    if context is not None:
        need(plain(context) == out / CONTEXT, 'noncanonical context')
    return out


def extract_methods(raw, names=METHODS):
    parts = []
    for name in names:
        pattern = rb'^  subroutine ' + name.encode() + rb'\([^\n]*\n.*?^  end subroutine ' + name.encode() + rb'\n'
        found = re.findall(pattern, raw, re.M | re.S)
        need(len(found) == 1, 'source routine missing or duplicated')
        parts.append(found[0])
    return b'\n'.join(parts)


def case_rows():
    """Prescribed metadata only; never evaluate an oracle here."""
    d = read_spec()['design']
    rows = []
    for method in (0, 1):
        for profile in d['profiles']:
            for rate in d['rates']:
                for n in ([d['log_baseline_nstep']] if method==0 else d['nsteps']):
                    rows.append(dict(id=len(rows)+1, method=method, profile=profile['id'], nstep=n, rate=rate, T=d['T']))
    for c in d['controls']:
        rows.append(dict(id=len(rows)+1, T=d['T'], **c))
    need(len(rows) == d['case_count'] and sum(r['nstep'] for r in rows) == d['planned_steps'], 'matrix differs')
    need(len({tuple(r[k] for k in ('method','profile','nstep','rate','T')) for r in rows}) == len(rows), 'duplicate case')
    return rows


def case_bytes():
    rows = case_rows()
    return ('\n'.join([str(len(rows))] + ['%d %d %d %d %.17g %.17g' % tuple(r[k] for k in ('id','method','profile','nstep','rate','T')) for r in rows])+'\n').encode()


def source_authority(path, pin):
    s = read_spec()
    need(plain(path) == ROOT/'audit/source_sha256.json', 'noncanonical source manifest')
    m = pinned(path, pin)
    need(type(m) is dict and set(m) == set(s['runtime_source_paths']) and len(m) == 7, 'exact seven-source pool required')
    for n,h in m.items():
        relative(n)
        need(type(h) is str and re.fullmatch('[0-9a-f]{64}', h) and sha(plain(ROOT/n).read_bytes()) == h, 'runtime source differs')
    for key,names in (('old_source',METHODS), ('density_source',DENSITY_METHODS)):
        raw = plain(ROOT/s[key]).read_bytes()
        need(sha(raw) == s[key+'_sha256'] and sha(extract_methods(raw,names)) == s[key+'_include_sha256'], 'production kernel source differs')
    need(m[s['native_source']] == s['native_source_sha256'], 'native harness differs')
    return m


def inputs():
    s = read_spec()
    return {'spectral_cases.dat':case_bytes(),
            'ifrk_source_methods.inc':extract_methods((ROOT/s['old_source']).read_bytes()),
            'density_source_methods.inc':extract_methods((ROOT/s['density_source']).read_bytes(),DENSITY_METHODS),
            'ifrk_density_spectral.F90':(ROOT/s['native_source']).read_bytes()}


def prepare(source_manifest, source_sha256, out_dir):
    compute_guard(); out = locations(out_dir=out_dir)
    manifest = source_authority(source_manifest,source_sha256)
    need(not out.exists() and not out.is_symlink() and out.parent.is_dir(), 'fresh output required')
    out.mkdir()
    try:
        data = inputs()
        for n,b in data.items(): write_bytes(out/n,b)
        ctx = dict(schema=SCHEMA,spec_sha256=SPEC_SHA256,source_manifest=str(source_manifest),source_manifest_sha256=source_sha256,
                   source_sha256=manifest,files={n:dict(size_bytes=len(b),sha256=sha(b)) for n,b in data.items()},
                   case_count=len(case_rows()),planned_toy_steps=read_spec()['design']['planned_steps'],
                   native_programs_max=1,new_MHD_solver_runs=0,candidate_adoption=False)
        write_json(out/CONTEXT,ctx)
        return ctx
    except Exception as e:
        write_json(out/'prepare_failure.json',dict(pass_=False,error_type=type(e).__name__,partial_outputs_preserved=True))
        raise


def verify(context,pin):
    compute_guard(); out = locations(context=context); ctx = pinned(context,pin); d = read_spec()['design']
    need(set(ctx) == {'schema','spec_sha256','source_manifest','source_manifest_sha256','source_sha256','files','case_count','planned_toy_steps','native_programs_max','new_MHD_solver_runs','candidate_adoption'}, 'context keys differ')
    need(ctx['schema']==SCHEMA and ctx['spec_sha256']==SPEC_SHA256 and ctx['case_count']==d['case_count'] and ctx['planned_toy_steps']==d['planned_steps'] and ctx['native_programs_max']==1 and ctx['new_MHD_solver_runs']==0 and ctx['candidate_adoption'] is False,'context scope differs')
    need(source_authority(ctx['source_manifest'],ctx['source_manifest_sha256'])==ctx['source_sha256'],'source authority differs')
    expected = inputs(); need(set(ctx['files'])==set(expected),'input set differs')
    for n,b in expected.items():need(ctx['files'][n]==dict(size_bytes=len(b),sha256=sha(b)) and plain(out/n).read_bytes()==b,'native input differs')
    need(all(plain(p).is_file() for p in out.iterdir()),'output aliases/subdirectories forbidden')
    return ctx


def parse_output(path):
    lines = plain(path).read_text().splitlines(); rows = case_rows()
    need(len(lines)==2+5*len(rows) and lines[0]=='# ifrk_density_spectral_v1','native row/header count differs')
    m = re.fullmatch(r'# real_bits\s+([0-9]+)\s+precision\s+([0-9]+)\s+epsilon\s+(\S+)',lines[1]); need(m is not None,'precision header missing')
    number = lambda x:float(x.lower().replace('d','e'))
    eps = number(m[3]); need(int(m[1])==64 and int(m[2])==15 and eps==sys.float_info.epsilon,'binary64 precision required')
    result=[]
    for i,expected in enumerate(rows):
        cols=lines[2+5*i].split();need(len(cols)==17 and cols[0]=='CASE','native case columns differ')
        ints=(1,2,3,4,8,9)
        need(all(re.fullmatch('[0-9]+',cols[j]) for j in ints),'integer native fields required')
        values={j:int(cols[j]) if j in ints else number(cols[j]) for j in range(1,17)}
        need(all(math.isfinite(v) for v in values.values()),'nonfinite native values')
        need([values[j] for j in (1,2,3,4)]==[expected[k] for k in ('id','method','profile','nstep')] and values[5]==expected['rate'],'case order/identity differs')
        vectors={}
        for j,label in enumerate(('S0','S','D','N0'),1):
            v=lines[2+5*i+j].split();need(len(v)==17 and v[0]==label,'endpoint vector schema differs')
            vectors[label]=[number(x) for x in v[1:]];need(all(math.isfinite(x) for x in vectors[label]),'nonfinite vector')
        result.append(dict(case=expected,dt=values[6],t=values[7],rhs_calls=values[8],steps_completed=values[9],
                           min_D=values[10],max_abs_s=values[11],semimass_scaled=values[12],M0=values[13],Mfinal=values[14],
                           dft_roundtrip=values[15],selfconjugate_imag=values[16],**vectors))
    return eps,result


def profile(profile_id):
    matches=[p for p in read_spec()['design']['profiles']+read_spec()['design']['control_profiles'] if p['id']==profile_id]
    need(len(matches)==1,'profile missing/duplicate');return matches[0]


def linear_action(values,rate):
    """Independent full-complex DFT oracle, compute-only; native uses half spectrum."""
    compute_guard()
    n=len(values); out=[0.]*n
    for k in range(n):
        signed=k if k<=n//2 else k-n
        lam=rate*(abs(signed)/8.)**8
        real=sum(v*math.cos(2*math.pi*k*j/n) for j,v in enumerate(values))/n
        imag=-sum(v*math.sin(2*math.pi*k*j/n) for j,v in enumerate(values))/n
        for j in range(n):out[j]-=lam*(real*math.cos(2*math.pi*k*j/n)-imag*math.sin(2*math.pi*k*j/n))
    return out


def exact_density(c,t):
    compute_guard(); p=profile(c['profile'])
    return [p['mean_D']*(1+sum(a*math.exp(-c['rate']*(k/8.)**8*t)*math.cos(2*math.pi*k*j/16) for k,a in p['modes'])) for j in range(16)]


def receipt_checks(out,ctx):
    comp,attempt,proc,build=(read_json(out/n) for n in ('compile.json','attempt.json','process_exit.json','build_attempt.json'))
    exe=plain(out/'ifrk_density_spectral');need(exe.is_file() and os.access(exe,os.X_OK),'native executable required');h=sha(exe.read_bytes())
    for d in (comp,proc):need(d['status']==0 and d['timed_out'] is False and type(d['elapsed_s']) in (int,float) and math.isfinite(d['elapsed_s']) and d['elapsed_s']>=0 and d['exe_sha256']==h,'compile/native receipt failed')
    s=read_spec();argv=comp['argv'];need(type(argv) is list and argv and Path(argv[0]).is_absolute() and Path(argv[0]).name==s['compiler']['command'] and argv[1:]==s['compiler']['flags'],'compiler command differs')
    for key,name in (('source_sha256','ifrk_density_spectral.F90'),('include_sha256','ifrk_source_methods.inc'),('density_include_sha256','density_source_methods.inc')):
        need(comp[key]==ctx['files'][name]['sha256'] and build[key]==comp[key],'compile input differs')
    need(build['ordinal']==1 and build['compile_attempts']==1 and build['retry'] is False and build['argv']==argv,'single build differs')
    ip=ctx['files']['spectral_cases.dat']['sha256']
    need(attempt['compile_attempts']==1 and attempt['native_runs']==1 and attempt['planned_toy_steps']==s['design']['planned_steps'] and attempt['retry'] is False and attempt['input_sha256']==proc['input_sha256']==ip and attempt['exe_sha256']==h,'single native/input differs')
    need((out/'native.log').read_text().splitlines().count('SPECTRAL_COMPLETE '+str(len(case_rows())))==1,'native sentinel missing/duplicated')
    return dict(exe_sha256=h,compile_attempts=1,native_programs=1,new_MHD_solver_runs=0)


def analyze(context,pin):
    compute_guard();out=locations(context=context);ctx=verify(context,pin)
    need(not (out/ANALYSIS).exists(),'existing analysis protected')
    result=dict(schema=ANALYSIS_SCHEMA,pass_=False,notes=[],rows=[],reported_convergence=[],context_sha256=pin,
                candidate_adoption=False,production_adoption=False,new_MHD_solver_runs=0,scientific_verdict='not_assessed',limitations=read_spec()['design']['limitations'])
    try:
        result['execution']=receipt_checks(out,ctx);eps,rows=parse_output(out/'spectral_output.dat');all_ok=True
        for row in rows:
            c=row['case'];n=c['nstep'];rate=c['rate'];D0=exact_density(c,0.);s0=[math.log(x) for x in D0];LD0=linear_action(D0,rate);Ls0=linear_action(s0,rate)
            own_exact=[math.log(x) for x in exact_density(c,c['T'])] if c['method'] else None
            if own_exact is None:
                # Exact exponential of the finite periodic s operator, independently full-complex.
                own_exact=[]
                for j in range(16):
                    value=0.
                    for k in range(16):
                        signed=k if k<=8 else k-16;factor=math.exp(-rate*(abs(signed)/8.)**8*c['T'])
                        ar=sum(v*math.cos(2*math.pi*k*l/16) for l,v in enumerate(s0))/16
                        ai=-sum(v*math.sin(2*math.pi*k*l/16) for l,v in enumerate(s0))/16
                        value+=factor*(ar*math.cos(2*math.pi*k*j/16)-ai*math.sin(2*math.pi*k*j/16))
                    own_exact.append(value)
            N0=[ld/d-ls for ld,d,ls in zip(LD0,D0,Ls0)] if c['method'] else [0.]*16
            scale=max(1.,*map(abs,s0),*map(abs,own_exact));bound=read_spec()['design']['resolution_factor']*eps*n*(1+rate*c['T'])*scale
            tol=read_spec()['design']['integrity_factor']*eps*max(1.,rate)*scale
            err=math.sqrt(sum((a-b)**2 for a,b in zip(row['S'],own_exact))/16)
            control=not profile(c['profile'])['modes'] or rate==0
            gates=dict(clock_counts=row['dt']==c['T']/n and row['t']==c['T'] and row['rhs_calls']==3*n and row['steps_completed']==n,
                       finite_positive=row['min_D']>0 and all(x>0 for x in row['D']) and all(row[k]>=0 for k in ('max_abs_s','semimass_scaled','dft_roundtrip','selfconjugate_imag')),
                       initial=max(abs(a-b) for a,b in zip(row['S0'],s0))<=tol,
                       initial_RHS=max(abs(a-b) for a,b in zip(row['N0'],N0))<=tol,
                       mass_diagnostics=abs(row['M0']-sum(D0)/16)<=tol and abs(row['Mfinal']-sum(row['D'])/16)<=tol*max(1.,*row['D']),
                       endpoint_density=max(abs(d-math.exp(v)) for d,v in zip(row['D'],row['S']))<=tol*max(1.,*row['D']),
                       DFT_contract=row['dft_roundtrip']<=read_spec()['design']['integrity_factor']*eps*scale and row['selfconjugate_imag']<=tol,
                       split_semimass=not c['method'] or row['semimass_scaled']<=read_spec()['design']['integrity_factor']*eps,
                       log_or_control_accuracy=bool(c['method'] and not control) or err<=bound)
            good=all(gates.values());all_ok=all_ok and good
            result['rows'].append(dict(**c,method_name='split' if c['method'] else 'log',pass_=good,gates=gates,error_log_RMS=err,
                                       pragmatic_resolution_screen=bound,error_resolved=err>bound,mass_change=row['Mfinal']-row['M0'],
                                       mass_initial=row['M0'],mass_final=row['Mfinal'],mass_convention='discrete mean D; not domain integral',min_D_all=row['min_D'],max_abs_s_all=row['max_abs_s'],
                                       max_semimass_scaled_stages=row['semimass_scaled'],DFT_roundtrip=row['dft_roundtrip'],selfconjugate_imag=row['selfconjugate_imag'],
                                       final_s=row['S'],exact_own_s=own_exact,classification='reported_only_accuracy_and_order'))
        for method in (0,1):
            for p in read_spec()['design']['profiles']:
                for rate in read_spec()['design']['rates']:
                    family=[r for r in result['rows'] if r['method']==method and r['profile']==p['id'] and r['rate']==rate]
                    pairs=[]
                    for a,b in zip(family,family[1:]):
                        ratio=a['error_log_RMS']/b['error_log_RMS'] if b['error_log_RMS'] else None
                        need(ratio is None or math.isfinite(ratio),'nonfinite ratio')
                        pairs.append(dict(n_coarse=a['nstep'],n_fine=b['nstep'],ratio=ratio,observed_order=math.log2(ratio) if ratio is not None and ratio>0 else None,
                                          both_errors_resolved=a['error_resolved'] and b['error_resolved']))
                    result['reported_convergence'].append(dict(method=method,profile=p['id'],rate=rate,pairs=pairs,classification='reported_only_no_order_gate'))
        result['pass_']=all_ok
        result['observed_sha256']={n:sha(plain(out/n).read_bytes()) for n in ('spectral_output.dat','native.log','compile.json','build_attempt.json','attempt.json','process_exit.json')}
        json.dumps(result,allow_nan=False)
    except Exception as e:
        result['pass_']=False;result['notes'].append(dict(error_type=type(e).__name__,message=str(e)))
        try:json.dumps(result,allow_nan=False)
        except ValueError:result=dict(schema=ANALYSIS_SCHEMA,pass_=False,partial_outputs_preserved=True,notes=['nonfinite analysis rejected'],production_adoption=False)
    write_json(out/ANALYSIS,result);return result


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__);sub=parser.add_subparsers(dest='command',required=True)
    p=sub.add_parser('prepare');p.add_argument('--source-manifest',type=Path,required=True);p.add_argument('--source-sha256',required=True);p.add_argument('--out-dir',type=Path,required=True)
    for name in ('verify','analyze'):
        p=sub.add_parser(name);p.add_argument('--context',type=Path,required=True);p.add_argument('--sha256',required=True)
    a=parser.parse_args(argv);compute_guard()
    if a.command=='prepare':prepare(a.source_manifest,a.source_sha256,a.out_dir);result=dict(pass_=True,case_count=len(case_rows()),planned_toy_steps=read_spec()['design']['planned_steps'],native_programs=0)
    elif a.command=='verify':verify(a.context,a.sha256);result=dict(pass_=True,verified=True,native_programs=0)
    else:result=analyze(a.context,a.sha256)
    print(json.dumps(result,allow_nan=False));return 0 if result['pass_'] else 1


if __name__=='__main__':raise SystemExit(main())

