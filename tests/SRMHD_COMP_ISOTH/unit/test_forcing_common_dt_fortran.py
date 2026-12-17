#!/usr/bin/env python3
"""Actual common-dt N64/N128 OU trace evidence, without old-contract mutation.

Metadata fixtures are stdlib only. Every scientific import, field input check,
compile and component process requires the separately approved compute job.
All OU/RNG updates are recorded. Full-grid force sampling is checked at seven
selected events, including cache preservation before the even-event diagnostic
sample. This is not an MPI/native per-stage force dump or a solver execution.
"""
import argparse
import ast
import copy
import filecmp
import hashlib
import importlib
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import struct
import subprocess
import sys
import tempfile
import unittest

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
STAGES=HERE.parent/'stages'
MODULE=ROOT/'src/model/SRMHD_COMP_ISOTH/force.F90'
COMMON=ROOT/'src/force_common.F90'
ADVANCE=MODULE.parent/'advance.F90'
DRIVER=HERE/'forcing_common_dt_driver.F90'
NSTEPS=13312
RAW_RECORDS=2*NSTEPS+1
EVENTS=[0,1,2,13311,13312,26623,26624]
NAMES=('cold_N64_chi0p01_8TA','cold_N128_chi0p01_8TA')
EXPECTED_MODES=[[kx,ky,kz] for ky,kz in ((0,1),(1,1),(1,-1),(2,1),(2,-1)) for kx in (0,1,2,-2,-1)]
ENDIAN='<' if sys.byteorder=='little' else '>'
BUILD_PIN='e1b6378b5726a9b10f8ca2e8122fa7f5c036f62ba8f1673d6838f9059d839fd2'
BINARY_SHA='a5673f2d3306611662d007411c636c6895e026e5ef5577495f1188bad64b994c'
OLD_SOURCE_PIN='198491a8d174fb8ce3cd48bb003abfc5ad8df3638d145732b0d19c43612f883d'
COMPILED_SOURCES={
    'src/model/SRMHD_COMP_ISOTH/force.F90':'ceaeef1ef4e79fd25141761a503c394e701fca928c0a3a8657462939364065c3',
    'src/force_common.F90':'c13fa22507996af48189ab47c80eb2e6fd8f89933a8f6aea2be904abe15869e0',
    'src/model/SRMHD_COMP_ISOTH/advance.F90':'aa142ba939eb055491dd880488cfae56248d7f5b018ef04c6a9315373ba4eeda'}
MPIF90='/apps/t4/rhel9/free/openmpi/5.0.2-gcc/bin/mpif90'
PRODUCTION_FLAGS=('-DGNU -O3 -march=znver3 -mtune=znver4 -fallow-argument-mismatch '
                  '-ffree-line-length-none -DMEASURE -DSTRIDE1 -DFFTW -fopenmp -DOPENMP').split()
FLAGS={'debug':['-O0','-g','-fcheck=all','-Wall','-Wextra','-fopenmp'],'production':PRODUCTION_FLAGS}
TRAPS=['-ffpe-trap=invalid,zero,overflow']
SCHEMA='srmhd-forcing-common-dt-component-v2'
CONFIG=None
WORK=None


def need(ok,message):
    if not ok:raise ValueError(message)


def plain(path):
    p=Path(os.path.abspath(path))
    need(p.is_file() and not any(q.is_symlink() for q in (p,*p.parents)),'missing/aliased regular artifact')
    return p


def safe(root,name):
    p=Path(name)
    need(isinstance(name,str) and bool(name) and not p.is_absolute() and p.as_posix()==name and '..' not in p.parts and '\\' not in name,'unsafe relative artifact')
    return plain(Path(root)/name)


def sha256(path):
    h=hashlib.sha256()
    with plain(path).open('rb') as f:
        for block in iter(lambda:f.read(1<<20),b''):h.update(block)
    return h.hexdigest()


def pinned(path,pin):
    need(isinstance(pin,str) and re.fullmatch('[0-9a-f]{64}',pin) is not None and sha256(path)==pin,'external SHA256 differs')
    return json.loads(plain(path).read_text())


def new_output(path):
    p=Path(os.path.abspath(path))
    need(not p.exists() and p.parent.is_dir() and not any(q.is_symlink() for q in (p,*p.parents)),'new nonaliased output required')
    return p


def write_json(path,data):
    payload=json.dumps(data,indent=2,sort_keys=True,allow_nan=False)+'\n'
    with new_output(path).open('x') as f:f.write(payload)


def compute_guard():
    need(os.environ.get('NSLOTS')=='4' and os.environ.get('NHOSTS')=='1'
         and re.fullmatch('[1-9][0-9]*',os.environ.get('JOB_ID','')) is not None,'four-slot single-host compute allocation required')
    need(sys.flags.isolated==1 and sys.dont_write_bytecode,'Python -I -B required')
    for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'


def forcing_sections(text):
    """Exact rendered force blocks, not a permissive namelist interpreter."""
    blocks=[]
    for group in ('force','forced_fields'):
        found=list(re.finditer(r'^&'+group+r'\s*\n.*?^/\s*\n',text,re.M|re.S))
        need(len(found)==1,'unique rendered forcing group required: '+group)
        blocks.append(found[0].group(0))
    return ''.join(blocks)


def compiler_authority(build):
    need(build.get('schema')=='srmhd-monitor-bmean-build-v1' and build.get('pass_') is True
         and build.get('source_files')==327 and build.get('source_manifest_sha256')==OLD_SOURCE_PIN
         and build.get('compile_flags')==PRODUCTION_FLAGS and build.get('source_unchanged') is True
         and build.get('dependencies_unchanged') is True and build.get('binary',{}).get('sha256')==BINARY_SHA,
         'fixed original3f compiler/build authority differs')
    info=build.get('compiler',[])
    need(len(info)==3 and all(r.get('argv')==[MPIF90,option] and r.get('returncode')==0
         and r.get('timed_out') is False and isinstance(r.get('stdout'),str) and r['stdout'].strip()
         for r,option in zip(info,('--version','--showme','--showme:command'))),'compiler identity record differs')
    words=shlex.split(info[2]['stdout'])
    need(len(words)==1 and re.fullmatch(r'gfortran(?:-[0-9.]+)?',Path(words[0]).name) is not None,'single GNU backend required')
    return words[0]


def exact_bytes(handle, count):
    data = handle.read(count)
    if len(data) != count:
        raise ValueError('truncated component trace')
    return data


def read_header(handle, magic):
    if exact_bytes(handle, 8) != magic:
        raise ValueError('component trace magic differs')
    nf, nk, ns, nstep, records = struct.unpack(ENDIAN+'5i', exact_bytes(handle, 20))
    if (nf, nk, nstep) != (2, 25, NSTEPS) or not 0 < ns < 1000:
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
        header = read_header(f, b'FORCOU02')
        if header['records'] != RAW_RECORDS:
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
        header = read_header(f, b'FORSMP02')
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


def fixture_header(*,nstep=NSTEPS,dt=.001):
    """Small binary-format fixture, never an OU/physics implementation."""
    axes=b''.join(struct.pack(ENDIAN+'50i',*[mode[d] for mode in EXPECTED_MODES for _ in range(2)]) for d in range(3))
    return (b'FORCOU02'+struct.pack(ENDIAN+'5i',2,25,8,nstep,2*nstep+1)+
            struct.pack(ENDIAN+'ddi',dt,6.,314159)+struct.pack(ENDIAN+'2d',.01,.01)+
            struct.pack(ENDIAN+'4d',0.,-.5,0.,-.5)+b'mx'.ljust(100)+b'my'.ljust(100)+axes)


class MetadataTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(dir=WORK);self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name).resolve()

    def test_actual_driver_8TA_scope_and_native_update_order(self):
        text=plain(DRIVER).read_text()
        for token in ('n==64.or.n==128','nstep==13312','event==26624.and.sample_count==7',
                      'selected=index==1.or.index==6656.or.index==13312','sampling leaves actual OU coefficients and RNG state unchanged'):
            self.assertIn(token,text)
        self.assertLess(text.index('call update_force(2.d0/3.d0*delta)'),text.index('call update_force(1.d0/3.d0*delta)'))
        self.assertIn('cached stage2/3 sample',text)
        self.assertEqual(EVENTS,[0,1,2,13311,13312,26623,26624]);self.assertEqual(RAW_RECORDS,26625)
        for rel,pin in COMPILED_SOURCES.items():self.assertEqual(sha256(ROOT/rel),pin)
        text='&box_parameters\n  nlx=64\n/\n&force\n  driven=T\n/\n&forced_fields\n  amplitudes(1)=0.01\n/\n'
        wanted='&force\n  driven=T\n/\n&forced_fields\n  amplitudes(1)=0.01\n/\n'
        self.assertEqual(forcing_sections(text),wanted)
        self.assertNotEqual(forcing_sections(text.replace('0.01','0.02')),wanted)
        workflow=ast.parse((STAGES/'driven_common_dt.py').read_text())
        clock=next(n for n in workflow.body if isinstance(n,ast.FunctionDef) and n.name=='clock_plan')
        first=clock.body[1]  # docstring, then guard before floating-point work
        self.assertIsInstance(first,ast.Expr);self.assertIsInstance(first.value,ast.Call)
        self.assertEqual(first.value.func.id,'guard')
        self.assertEqual(SCHEMA,'srmhd-forcing-common-dt-component-v2')
        for bad in (text+'&force\n/\n',text.replace('&forced_fields','&wrong')):
            with self.assertRaises(ValueError):forcing_sections(bad)

    def test_actual_reader_header_truncation_and_old_contract_rejection(self):
        import io
        h=read_header(io.BytesIO(fixture_header()),b'FORCOU02')
        self.assertEqual((h['nstep'],h['records'],h['ordered_modes']),(NSTEPS,RAW_RECORDS,EXPECTED_MODES))
        for data in (fixture_header(nstep=3328),fixture_header(dt=float('nan')),fixture_header()[:-1]):
            with self.assertRaises(ValueError):read_header(io.BytesIO(data),b'FORCOU02')
        path=self.root/'truncated.bin';path.write_bytes(fixture_header()+struct.pack(ENDIAN+'q',0))
        with self.assertRaises(ValueError):inspect_raw(path)

    def test_fixed_compiled327_authority_is_separate_from_runtime334(self):
        info=[dict(argv=[MPIF90,option],returncode=0,timed_out=False,stdout='gfortran\n')
              for option in ('--version','--showme','--showme:command')]
        d=dict(schema='srmhd-monitor-bmean-build-v1',pass_=True,source_files=327,source_manifest_sha256=OLD_SOURCE_PIN,
               compile_flags=list(PRODUCTION_FLAGS),source_unchanged=True,dependencies_unchanged=True,
               binary=dict(sha256=BINARY_SHA),compiler=info)
        self.assertEqual(compiler_authority(d),'gfortran')
        for bad in (dict(d,source_files=334),dict(d,compile_flags=['-O3']),dict(d,binary=dict(sha256='0'*64))):
            with self.assertRaises(ValueError):compiler_authority(bad)
        path=self.root/'report.json';write_json(path,dict(pass_=True));before=path.read_bytes()
        with self.assertRaises(ValueError):write_json(path,dict(pass_=False))
        self.assertEqual(path.read_bytes(),before)
        bad=self.root/'nonfinite.json'
        with self.assertRaises(ValueError):write_json(bad,dict(x=float('nan')))
        self.assertFalse(bad.exists());alias=self.root/'alias';alias.symlink_to(self.root,target_is_directory=True)
        with self.assertRaises(ValueError):new_output(alias/'bad.json')
        with self.assertRaises(ValueError):safe(self.root,'../report.json')

    def test_real_main_resource_guard_precedes_work_creation(self):
        tree=ast.parse(Path(__file__).read_text())
        self.assertFalse(any(isinstance(n,(ast.Import,ast.ImportFrom)) and 'numpy' in ast.dump(n) for n in tree.body))
        method=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='main')
        def reject():raise RuntimeError('resource guard reached')
        ns=dict(argparse=argparse,Path=Path,new_output=new_output,compute_guard=reject,__doc__='guard fixture')
        exec(compile(ast.Module(body=[method],type_ignores=[]),'<actual-main-guard>','exec'),ns)
        report=self.root/'not_written.json';work=self.root/'not_created'
        with self.assertRaisesRegex(RuntimeError,'resource guard reached'):
            ns['main'](['--science-only','--work-dir',str(work),'--report',str(report)])
        self.assertFalse(work.exists());self.assertFalse(report.exists())


def initialize_science(args):
    """No old fixed-binary verifier/global is patched or reinterpreted."""
    source_map=pinned(args.source_manifest,args.source_sha256)
    need(isinstance(source_map,dict) and len(source_map)==334,'complete334 runtime source authority required')
    tracked={plain(args.source_manifest):sha256(args.source_manifest)}
    for rel,pin in source_map.items():
        p=safe(ROOT,rel);need(sha256(p)==pin,'runtime source changed: '+rel);tracked[p]=pin
    for p in (MODULE,COMMON,ADVANCE,DRIVER,Path(__file__),STAGES/'driven_common_dt.py'):
        need(p.relative_to(ROOT).as_posix() in source_map,'component authority absent from runtime source pool')
    for rel,pin in COMPILED_SOURCES.items():need(source_map[rel]==pin,'compiled3f native forcing/schedule source differs')
    sys.path.insert(0,str(STAGES));C=importlib.import_module('driven_common_dt')
    need(plain(C.__file__)==STAGES/'driven_common_dt.py' and C.ROOT==ROOT and C.NSTEPS==NSTEPS and C.SOURCE_COUNT==334 and tuple(C.NAMES)==NAMES,'workflow module scope differs')
    C.guard();d=C.verify_inputs(args.manifest,args.sha256,args.source_manifest,args.source_sha256,fresh=True)
    np,P,K,G,W=C.science()
    need(set(d['cases'])==set(NAMES) and d['binary']['sha256']==BINARY_SHA,'canonical pair/binary authority differs')
    need(d['compiled_build_receipt_sha256']==BUILD_PIN,'fixed original build receipt pin differs')
    build_path=C.safe(ROOT,d['compiled_build_receipt']);build=C.pinned(build_path,BUILD_PIN)
    backend=compiler_authority(build)
    need(C.digest(C.safe(ROOT,d['binary']['path']))==BINARY_SHA,'copied fixed binary differs')
    tracked[plain(args.manifest)]=sha256(args.manifest);tracked[build_path]=sha256(build_path)
    tracked[C.safe(ROOT,d['binary']['path'])]=BINARY_SHA
    cases={};sections={}
    for N,name in zip((64,128),NAMES):
        cj=d['cases'][name]
        need((cj['N'],cj['nstep'],cj['nproc'],cj['theta'],cj['sigma0'],cj['A'],cj['forcing']['chi'])==(N,NSTEPS,4,.01,10.,.1,.01),'fixed component physical controls differ')
        plan=C.clock_plan(cj['T_A']/C.PER_TA)
        need(cj['clock_plan']==plan and cj['dt']==plan['dt'] and cj['nominal_dt']==plan['nominal_dt'],'common dyadic dt/proof differs')
        actual=C.safe(C.RUNS,name+'/calliope.in');rendered=P.C.render(P.namelist(cj))
        need(actual.read_text()==rendered,'actual full case namelist differs')
        section=forcing_sections(actual.read_text());nml=P.namelist(cj)
        need(section==P.C.render({k:copy.deepcopy(nml[k]) for k in ('force','forced_fields')}),'actual forcing groups differ')
        cases[N]=copy.deepcopy(cj);sections[N]=section;tracked[actual]=sha256(actual)
    need(cases[64]['dt']==cases[128]['dt'] and sections[64]==sections[128],'cross-grid actual forcing controls differ')
    return dict(C=C,P=P,data=d,cases=cases,sections=sections,tracked=tracked,backend=backend,build=build)


class ForcingCommonDtTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c=CONFIG;cls.P=cls.c['P'];cls.top=Path(WORK);cls.results={};cls.executables={}
        cls.evidence=dict(schema=SCHEMA,nstep=NSTEPS,raw_records=RAW_RECORDS,sample_events=EVENTS,
            grids=[64,128],case_order=list(NAMES),byte_order=sys.byteorder,builds={},
            dt=cls.c['cases'][64]['dt'],dt_definition='floor dyadic(T_A/1664) at39significantbits',
            clock_plan=copy.deepcopy(cls.c['cases'][64]['clock_plan']),nominal_dt=cls.c['cases'][64]['nominal_dt'],
            actual_end_TA=cls.c['cases'][64]['actual_t_end_TA'],T_A=cls.c['cases'][64]['T_A'],
            interpretation='actual full OU/RNG update trace and selected full-grid projected/cache samples; no native force dump, MPI implementation or solver evolution')
        env=dict(os.environ)
        for name in ('MAKEFLAGS','MFLAGS','MAKEOVERRIDES','GNUMAKEFLAGS','MAKEFILES','GCC_EXEC_PREFIX',
                     'COMPILER_PATH','LIBRARY_PATH','CPATH','C_INCLUDE_PATH','CPLUS_INCLUDE_PATH'):
            env.pop(name,None)
        env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',LC_ALL='C')
        cls.env=env
        observed=subprocess.run([MPIF90,'--showme:command'],env=env,capture_output=True,text=True,check=True,timeout=15)
        need(shlex.split(observed.stdout)==[cls.c['backend']],'current MPI backend differs from fixed build receipt')
        found=shutil.which(cls.c['backend'],path=env.get('PATH'));need(found is not None,'recorded GNU backend missing; no skipped science')
        compiler=str(Path(found).resolve(strict=True))
        version=subprocess.run([compiler,'--version'],env=env,capture_output=True,text=True,check=True,timeout=15).stdout.splitlines()[0]
        need(version==cls.c['build']['compiler'][0]['stdout'].splitlines()[0],'current compiler version differs from fixed production build')
        cls.evidence['compiler']=dict(resolved_backend=compiler,backend_sha256=sha256(compiler),version=version,
            mpif90=MPIF90,showme_command=observed.stdout.strip(),compiled_build_receipt_sha256=BUILD_PIN)
        for build,flags in FLAGS.items():
            work=cls.top/build;work.mkdir();options=[*flags,*TRAPS,'-J',str(work),'-I',str(work),'-I',str(MODULE.parent)]
            commands=[
                [compiler,*options,'-DFORCING_COMMON_DT_STUBS','-c',str(DRIVER),'-o',str(work/'stubs.o')],
                [compiler,*options,'-c',str(MODULE),'-o',str(work/'actual.o')],
                [compiler,*options,str(DRIVER),str(work/'stubs.o'),str(work/'actual.o'),'-o',str(work/'driver')]]
            for index,command in enumerate(commands):
                result=subprocess.run(command,cwd=work,env=env,capture_output=True,text=True,timeout=90)
                (work/('build%d.log'%index)).write_text(result.stdout+result.stderr)
                need(result.returncode==0,build+' actual force/common compile failed: '+result.stdout+result.stderr)
            cls.executables[build]=work/'driver'
            cls.evidence['builds'][build]=dict(flags=list(flags),instrumentation_flags=list(TRAPS),
                executable_sha256=sha256(work/'driver'),pairs={},samples={},negative_seed={},negative_dt={},runs={})

    def run_component(self,build,N,variant='canonical'):
        key=build,N,variant
        if key in self.results:return self.results[key]
        cj=self.c['cases'][N];force=self.P.namelist(cj)
        nml={k:copy.deepcopy(force[k]) for k in ('force','forced_fields')};dt=cj['dt']
        if variant=='seed':nml['force']['stir_seed']+=1
        elif variant=='dt':dt*=.5
        elif variant!='canonical':raise ValueError('unknown negative component fixture')
        work=self.top/build/('N%d_%s'%(N,variant));work.mkdir()
        input_path,trace_path,sample_path=work/'force.in',work/'raw.bin',work/'samples.bin'
        text=self.P.C.render(nml)
        if variant=='canonical':self.assertEqual(text,self.c['sections'][N])
        with input_path.open('x') as f:f.write(text)
        result=subprocess.run([str(self.executables[build]),str(N),input_path.name,repr(dt),str(NSTEPS),
            trace_path.name,sample_path.name],cwd=work,env=self.env,capture_output=True,text=True,timeout=180)
        (work/'driver.log').write_text(result.stdout+result.stderr)
        self.assertEqual(result.returncode,0,result.stdout+result.stderr)
        self.assertNotIn('ASSERT',result.stdout);self.assertNotIn('ABORT',result.stdout)
        grid=re.findall(r'^GRID\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s*$',result.stdout,re.M)
        self.assertEqual(grid,[tuple(str(x) for x in (N,N,N,N,N//2+1,N))])
        counts=re.findall(r'^COUNTS\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s*$',result.stdout,re.M)
        self.assertEqual(counts,[(str(RAW_RECORDS),str(2*NSTEPS),str(3*NSTEPS),'7')])
        raw,sample=inspect_raw(trace_path),inspect_samples(sample_path)
        for h in (raw['header'],sample['header']):
            self.assertEqual(h['dt'],dt);self.assertEqual(h['Lz'],2*math.pi)
            self.assertEqual(h['amplitude'],[cj['forcing']['amplitude']]*2)
            self.assertEqual(h['frequency'],[cj['forcing']['frequency']]*2)
            self.assertEqual(h['stir_seed'],nml['force']['stir_seed'])
        record=dict(raw=raw,sample=sample,N=N,trace_path=trace_path,sample_path=sample_path,
                    forcing_input_sha256=sha256(input_path),canonical=variant=='canonical')
        self.results[key]=record
        self.evidence['builds'][build]['runs']['N%d_%s'%(N,variant)]=dict(N=N,canonical=record['canonical'],
            forcing_input_sha256=record['forcing_input_sha256'],raw_sha256=raw['trace_sha256'],sample_sha256=sample['sha256'])
        return record

    def test_common_controls_match_both_actual_case_namelists(self):
        a,b=self.c['cases'][64],self.c['cases'][128]
        self.assertEqual(a['dt'],b['dt']);self.assertEqual(a['clock_plan'],b['clock_plan'])
        self.assertEqual(a['clock_plan'],self.c['C'].clock_plan(a['T_A']/self.c['C'].PER_TA))
        self.assertEqual(a['dt'],a['clock_plan']['dt'])
        self.assertLessEqual(a['dt'],a['nominal_dt'])
        for key in ('theta','sigma0','A','h','B0','T_A','forcing','seed','grid0'):
            self.assertEqual(a[key],b[key])
        self.assertEqual(a['forcing']['chi'],.01);self.assertEqual(a['forcing']['stir_seed'],314159)
        self.assertEqual(a['forcing']['fields'],['mx','my']);self.assertFalse(a['forcing']['fix_power'])
        self.assertFalse(a['forcing']['elsasser']);self.assertEqual(self.c['sections'][64],self.c['sections'][128])

    def test_every_actual_raw_update_and_RNG_state_matches_across_grids(self):
        for build in FLAGS:
            a,b=[self.run_component(build,N) for N in (64,128)]
            self.assertTrue(filecmp.cmp(a['trace_path'],b['trace_path'],shallow=False))
            self.assertEqual(a['raw'],b['raw'])
            self.evidence['builds'][build]['pairs']['cold']=dict(raw_bit_equal=True,records=RAW_RECORDS,
                header=a['raw']['header'],coefficient_sha256=a['raw']['coefficient_sha256'],
                seed_state_sha256=a['raw']['seed_state_sha256'],trace_sha256=a['raw']['trace_sha256'])

    def test_selected_projected_samples_and_stage23_cache_match(self):
        for build in FLAGS:
            a,b=[self.run_component(build,N) for N in (64,128)]
            self.assertTrue(filecmp.cmp(a['sample_path'],b['sample_path'],shallow=False))
            self.assertEqual(a['sample'],b['sample'])
            self.evidence['builds'][build]['samples']['cold']=dict(sample_bit_equal=True,events=EVENTS,
                sha256=a['sample']['sha256'],samples=a['sample']['samples'],
                scope='odd events are stage2/3 cache; even events are diagnostic resampling after cache preservation check; startup is event0')

    def test_coherent_startup_projected_zero_and_unused_draws_preserved(self):
        for build in FLAGS:
            a=self.run_component(build,64)
            self.assertTrue(a['raw']['zero_projector_raw_mode_nonzero']);self.assertTrue(a['raw']['all_updated_b_zero'])
            self.assertNotEqual(a['raw']['startup_sha256'],a['raw']['first_update_sha256'])
            self.assertEqual(a['sample']['header']['ordered_modes'][0],[0,0,1])

    def test_changed_seed_changes_coefficients_not_only_header(self):
        for build in FLAGS:
            a,b=[self.run_component(build,64,v) for v in ('canonical','seed')]
            self.assertEqual(a['raw']['startup_sha256'],b['raw']['startup_sha256'])
            self.assertNotEqual(a['raw']['first_update_sha256'],b['raw']['first_update_sha256'])
            self.assertNotEqual(a['raw']['coefficient_sha256'],b['raw']['coefficient_sha256'])
            self.evidence['builds'][build]['negative_seed']=dict(first_update_coefficients_differ=True,
                coefficient_sha256=b['raw']['coefficient_sha256'],seed_state_sha256=b['raw']['seed_state_sha256'])

    def test_changed_dt_keeps_RNG_states_but_changes_coefficients(self):
        for build in FLAGS:
            a,b=[self.run_component(build,64,v) for v in ('canonical','dt')]
            self.assertEqual(a['raw']['startup_sha256'],b['raw']['startup_sha256'])
            self.assertEqual(a['raw']['seed_state_sha256'],b['raw']['seed_state_sha256'])
            self.assertNotEqual(a['raw']['first_update_sha256'],b['raw']['first_update_sha256'])
            self.assertNotEqual(a['raw']['coefficient_sha256'],b['raw']['coefficient_sha256'])
            self.evidence['builds'][build]['negative_dt']=dict(first_update_coefficients_differ=True,rng_states_identical=True,
                coefficient_sha256=b['raw']['coefficient_sha256'],seed_state_sha256=b['raw']['seed_state_sha256'])


def main(argv=None):
    global CONFIG,WORK
    parser=argparse.ArgumentParser(description=__doc__);phase=parser.add_mutually_exclusive_group(required=True)
    phase.add_argument('--stdlib-only',action='store_true');phase.add_argument('--science-only',action='store_true')
    parser.add_argument('--work-dir',type=Path,required=True);parser.add_argument('--report',type=Path,required=True)
    parser.add_argument('--manifest',type=Path);parser.add_argument('--sha256')
    parser.add_argument('--source-manifest',type=Path);parser.add_argument('--source-sha256')
    args=parser.parse_args(argv);report=new_output(args.report)
    if args.science_only:
        compute_guard()
        need(all(getattr(args,k) is not None for k in ('manifest','sha256','source_manifest','source_sha256')),'all fixed workflow/source pins required')
    work=new_output(args.work_dir);work.mkdir();WORK=str(work)
    local_sources={p:sha256(p) for p in (MODULE,COMMON,ADVANCE,DRIVER,Path(__file__))}
    if args.science_only:CONFIG=initialize_science(args)
    cls=ForcingCommonDtTests if args.science_only else MetadataTests
    result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(cls))
    unchanged=all(sha256(p)==h for p,h in local_sources.items())
    complete=True
    if CONFIG is not None:
        unchanged=unchanged and all(sha256(p)==h for p,h in CONFIG['tracked'].items())
        current=CONFIG['C'].verify_inputs(args.manifest,args.sha256,args.source_manifest,args.source_sha256,fresh=True)
        unchanged=unchanged and current==CONFIG['data']
        evidence=copy.deepcopy(getattr(ForcingCommonDtTests,'evidence',dict(schema=SCHEMA)))
        builds=evidence.get('builds',{})
        complete=set(builds)==set(FLAGS) and all(set(v['pairs'])=={'cold'} and set(v['samples'])=={'cold'}
            and v['negative_seed'].get('first_update_coefficients_differ') and v['negative_dt'].get('rng_states_identical') for v in builds.values())
    else:evidence=dict(schema=SCHEMA)
    expected=6 if args.science_only else 4
    passed=bool(result.wasSuccessful() and result.testsRun==expected and not result.skipped and unchanged and complete)
    evidence.update(phase='science' if args.science_only else 'stdlib',pass_=passed,tests=result.testsRun,expected_tests=expected,
        skips=len(result.skipped),failures=len(result.failures),errors=len(result.errors),coverage_complete=bool(complete),source_unchanged=bool(unchanged),
        sources_sha256={p.relative_to(ROOT).as_posix():h for p,h in local_sources.items()},scientific_verdict='not_assessed',
        native_solver_runs=0,solver_executions=0,qsub_calls=0,comparison_scope='same-build N64/N128 only; no cross-debug/production bit-equality claim')
    if CONFIG is not None:evidence.update(manifest_sha256=args.sha256,source_manifest_sha256=args.source_sha256,
        compiled_build_receipt_sha256=BUILD_PIN,binary_sha256=BINARY_SHA,case_order=list(NAMES),protocol_sha256=CONFIG['C'].protocol_sha(),
        case_forcing_namelist_sha256={str(N):hashlib.sha256(t.encode()).hexdigest() for N,t in CONFIG['sections'].items()})
    write_json(report,evidence);return 0 if passed else 1


if __name__=='__main__':raise SystemExit(main())
