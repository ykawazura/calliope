#!/usr/bin/env python3
"""N128 fixed-dt16TA scalar-clock and actual forcing components.

Only four metadata tests run locally. Five scientific tests require a guarded
compute allocation, the new derived-input verifier and immutable old helpers.
No old module globals, production source, RNG algorithm or OU update is changed.
"""
import argparse
import copy
import hashlib
import importlib.util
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
import unittest
from unittest import mock

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
CLOCK_DRIVER=HERE/'clock_extend16_n128_driver.F90'
FORCE_DRIVER=HERE/'forcing_extend16_n128_driver.F90'
NSTEPS,OLD_STEPS,RAW_RECORDS=26624,13312,53249
EVENTS=[0,1,2,26623,26624,53247,53248]
DT=0.003960252611094006
SCHEMA='srmhd-driven-extend16-n128-component-v1'
OLD_HELPER_PINS={'test_clock_fortran.py':'a89d9c076bf7993101ef0d75bdacabf5d8e00044b9436f7abe45631dc85d1adf',
 'test_forcing_common_dt_fortran.py':'c1b905c287f95a588935cadb8a159ef4d0f76dc10e0868a07058a534352c34cd'}
BUILD_PIN='e1b6378b5726a9b10f8ca2e8122fa7f5c036f62ba8f1673d6838f9059d839fd2'
ENDIAN='<' if sys.byteorder=='little' else '>'
MODES=[[x,y,z] for y,z in ((0,1),(1,1),(1,-1),(2,1),(2,-1)) for x in (0,1,2,-2,-1)]
ARGS=None
CONFIG=None
EVIDENCE={}


def need(ok,message):
    if not ok:raise ValueError(message)


def plain(path):
    p=Path(os.path.abspath(path))
    need(p.is_file() and not any(q.is_symlink() for q in (p,*p.parents)),'plain regular artifact required')
    return p


def sha(path):
    h=hashlib.sha256()
    with plain(path).open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()


def descriptor(path):
    p=plain(path);return dict(size=p.stat().st_size,sha256=sha(p),md5=hashlib.md5(p.read_bytes()).hexdigest())


def new_output(path):
    p=Path(os.path.abspath(path));need(not p.exists() and p.parent.is_dir() and not any(q.is_symlink() for q in (p,*p.parents)),'fresh plain output required');return p


def load_module(path,pin,name):
    p=plain(path);need(sha(p)==pin,'pinned module bytes differ')
    spec=importlib.util.spec_from_file_location(name,p);module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);return module


def metadata_origin():
    # The new runtime is thin; metadata may read only explicitly pinned old sources.
    local=HERE/'test_clock_fortran.py'
    origin=ROOT if local.exists() else ROOT.parent/'calliope_srmhd_driven_dyadic_dt_native_20261210'
    helper=origin/'tests/SRMHD_COMP_ISOTH/unit/test_clock_fortran.py'
    need(sha(helper)==OLD_HELPER_PINS['test_clock_fortran.py'],'metadata old clock helper differs')
    need(sha(origin/'src/model/SRMHD_COMP_ISOTH/advance.F90')=='aa142ba939eb055491dd880488cfae56248d7f5b018ef04c6a9315373ba4eeda','metadata actual clock source differs')
    return origin


def clock_wrapper(helper,block):
    """Reuse the pinned old wrapper, changing only the new module identifier."""
    wrapped=helper.wrapper(block)
    need(wrapped.count('native_clock_component')==2 and wrapped.count(block)==1,'unique actual old clock wrapper required')
    return wrapped.replace('native_clock_component','native_clock_component_extend16_n128')


def compute_guard():
    need(os.environ.get('NSLOTS')=='4' and os.environ.get('NHOSTS')=='1'
         and re.fullmatch('[1-9][0-9]*',os.environ.get('JOB_ID','')) is not None,'four-slot single-host compute allocation required')
    need(sys.flags.isolated==1 and sys.dont_write_bytecode,'Python -I -B required')
    for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'


def exact(handle,n):
    b=handle.read(n);need(len(b)==n,'truncated trace');return b


def read_header(handle,magic,nstep):
    """Explicit new/old scopes; old readers/globals are never patched."""
    need(nstep in (OLD_STEPS,NSTEPS),'explicit8TAor16TAtrace scope required')
    need(exact(handle,8)==magic,'trace magic differs')
    nf,nk,ns,n,records=struct.unpack(ENDIAN+'5i',exact(handle,20))
    need((nf,nk,n)==(2,25,nstep) and 0<ns<1000,'trace dimensions differ')
    delta,lz,seed=struct.unpack(ENDIAN+'ddi',exact(handle,20))
    amp=list(struct.unpack(ENDIAN+'2d',exact(handle,16)));flat=struct.unpack(ENDIAN+'4d',exact(handle,32))
    names=[exact(handle,100).decode('ascii').rstrip() for _ in range(2)]
    axes=[struct.unpack(ENDIAN+'50i',exact(handle,200)) for _ in range(3)]
    modes=[[axes[d][2*m] for d in range(3)] for m in range(25)]
    need(modes==MODES and all(axes[d][2*m]==axes[d][2*m+1] for d in range(3) for m in range(25)),'ordered modes/field correspondence differ')
    need(names==['mx','my'] and all(math.isfinite(x) for x in (delta,lz,*amp,*flat)),'finite canonical controls required')
    return dict(nfields=nf,raw_modes=nk,nseed=ns,nstep=n,records=records,dt=delta,Lz=lz,stir_seed=seed,
                amplitude=amp,frequency=[list(flat[:2]),list(flat[2:])],field_names=names,ordered_modes=modes)


def inspect_raw(path):
    coefficients,seeds=hashlib.sha256(),hashlib.sha256();startup=first=None;zero=False
    with plain(path).open('rb') as f:
        header=read_header(f,b'FORCOU02',NSTEPS);need(header['records']==RAW_RECORDS,'all53249rawrecords required')
        for event in range(RAW_RECORDS):
            need(struct.unpack(ENDIAN+'q',exact(f,8))[0]==event,'raw event order differs')
            raw=exact(f,1600);values=struct.unpack(ENDIAN+'200d',raw)
            need(all(math.isfinite(x) for x in values),'nonfinite raw OU coefficient')
            if event==0:
                need(values[:100]==values[100:],'coherent inherited a=b startup differs');startup=raw;zero=any(x!=0 for x in values[:4])
            else:need(all(x==0 for x in values[100:]),'updated b is not zero')
            if event==1:first=raw
            coefficients.update(raw);seeds.update(exact(f,4*header['nseed']))
        need(not f.read(1),'extra raw records')
    return dict(header=header,trace_sha256=sha(path),trace_size=plain(path).stat().st_size,
        coefficient_sha256=coefficients.hexdigest(),seed_state_sha256=seeds.hexdigest(),
        startup_sha256=hashlib.sha256(startup).hexdigest(),first_update_sha256=hashlib.sha256(first).hexdigest(),
        zero_projector_raw_mode_nonzero=zero,all_updated_b_zero=True)


def inspect_samples(path,nstep,events):
    samples={}
    with plain(path).open('rb') as f:
        header=read_header(f,b'FORSMP02',nstep);need(header['records']==7,'seven selected samples required')
        for event in events:
            need(struct.unpack(ENDIAN+'q',exact(f,8))[0]==event,'sample event order differs')
            payload=exact(f,25*48);values=struct.unpack(ENDIAN+'150d',payload)
            need(all(math.isfinite(x) for x in values),'nonfinite projected sample')
            need(all(values[6*m+4:6*m+6]==(0.,0.) for m in range(25)),'guide component nonzero')
            need(values[:6]==(0.,)*6 and any(x!=0 for x in values),'zero projector or nontrivial forcing sample differs')
            samples[event]=payload
        need(not f.read(1),'extra sample records')
    return dict(header=header,sha256=sha(path),size=plain(path).stat().st_size,
        events=list(events),payload_sha256_by_event={str(k):hashlib.sha256(v).hexdigest() for k,v in samples.items()}),samples


def payload_prefix(new,old):
    with plain(new).open('rb') as a,plain(old).open('rb') as b:
        hn,ho=read_header(a,b'FORCOU02',NSTEPS),read_header(b,b'FORCOU02',OLD_STEPS)
        need(hn['records']==RAW_RECORDS and ho['records']==26625,'trace horizons differ')
        need({k:v for k,v in hn.items() if k not in ('nstep','records')}=={k:v for k,v in ho.items() if k not in ('nstep','records')},'old/new force controls/modes/RNG dimensions differ')
        count=0;h=hashlib.sha256()
        while True:
            chunk=b.read(1<<20)
            if not chunk:break
            need(a.read(len(chunk))==chunk,'old8TAraw record payload prefix differs');h.update(chunk);count+=len(chunk)
        need(count==26625*(8+1600+4*ho['nseed']),'old payload byte count differs')
    return dict(pass_=True,records=26625,payload_bytes=count,payload_sha256=h.hexdigest(),
                comparison='all coefficient/event/RNG payload bytes; header controls identical except nstep/records')


def clock_result(path,delta):
    maximum=0.;first=None;last=None;count=0
    with plain(path).open() as f:
        for step,line in enumerate(f):
            row=[float(x) for x in line.split()]
            need(len(row)==4 and row[0]==step and all(math.isfinite(x) for x in row),'clock row shape/order/finite differs')
            need(row[1]==delta and row[2]==row[3],'dt scalar roundtrip/paired clock differs')
            target=step*delta;error=abs(row[2]-target);maximum=max(maximum,error)
            if error>1.e-9*delta and first is None:first=step
            if step==0:need(row[2]==row[3]==0.,'zero clock origin required')
            last=error;count+=1
    need(count==NSTEPS+1,'all26625scalarclock rows required')
    return dict(rows=count,steps=NSTEPS,dt=delta,dt_hex=delta.hex(),max_abs_error=maximum,final_abs_error=last,
        allowance=1.e-9*delta,first_exceed_step=first,within_original_gate=first is None,threshold_changed=False,
        raw_sha256=sha(path),raw_size=plain(path).stat().st_size)


def initialize_science(args):
    compute_guard()
    extension=json.loads(plain(args.extension_manifest).read_text());need(sha(args.extension_manifest)==args.extension_sha256,'new extension pin differs')
    workflow=ROOT/'tests/SRMHD_COMP_ISOTH/stages/driven_extend16_n128.py'
    Q=load_module(workflow,extension[workflow.relative_to(ROOT).as_posix()],'new_extend16_n128_component_workflow')
    ctx=Q.pinned(args.context,args.context_sha256)
    d=Q.verify_inputs(args.extension_manifest,args.extension_sha256,context=args.context,context_sha256=args.context_sha256,fresh=True)
    old=Q.old_modules(ctx);origin=Path(old['origin']);sources=old['old_sources'];old_context=old['old_context']
    modules={name:load_module(origin/'tests/SRMHD_COMP_ISOTH/unit'/name,pin,'pinned_old_'+name[:-3]) for name,pin in OLD_HELPER_PINS.items()}
    for name,pin in OLD_HELPER_PINS.items():need(sources['tests/SRMHD_COMP_ISOTH/unit/'+name]==pin,'old helper source authority differs')
    cj=d['case'];need(cj['N']==128 and cj['nstep']==NSTEPS and cj['dt']==DT and cj['forcing']['stir_seed']==314159,'canonical N128fixed-dt16TAcontrols required')
    build_path=plain(old['compiled_build_receipt']);need(sha(build_path)==BUILD_PIN,'compiled build receipt differs')
    build=json.loads(build_path.read_text());F=modules['test_forcing_common_dt_fortran.py'];backend=F.compiler_authority(build)
    transfer=old['old_transfer'];force_path=origin/'audit/preflight_source/forcing_science.json'
    need(descriptor(force_path)==transfer['files']['audit/preflight_source/forcing_science.json'],'old force receipt authority differs')
    force=json.loads(force_path.read_text());need(force['pass_'] is True and force['byte_order']==sys.byteorder,'old actual forcing receipt/endian differs')
    preflight=Path(old_context['preflight_root']);need(preflight.is_absolute() and preflight.name=='calliope_srmhd_driven_dyadic_dt_preflight_20261210','old preflight origin differs')
    old_traces={};tracked={plain(args.extension_manifest):args.extension_sha256,plain(args.context):args.context_sha256,force_path:sha(force_path),build_path:BUILD_PIN}
    for rel,pin in extension.items():p=plain(ROOT/rel);need(sha(p)==pin,'new extension source differs');tracked[p]=pin
    for rel,pin in sources.items():p=plain(origin/rel);need(sha(p)==pin,'old337source differs');tracked[p]=pin
    for path in (Path(__file__),CLOCK_DRIVER,FORCE_DRIVER):need(path.relative_to(ROOT).as_posix() in extension,'new unit source absent from extension authority')
    for build_name in ('debug','production'):
        item=force['builds'][build_name]['runs']['N128_canonical']
        need(item['N']==128 and item['canonical'] is True,'old producer must explicitly identify N128 canonical grid')
        work=preflight/'audit/forcing_science_work'/build_name/'N128_canonical'
        old_traces[build_name]={}
        for file,key in (('raw.bin','raw_sha256'),('samples.bin','sample_sha256')):
            path=plain(work/file);need(sha(path)==item[key],'old persistent forcing trace changed');tracked[path]=item[key];old_traces[build_name][file]=path
    P=old['P'];case_dir=Q.RUNS/Q.CASE;actual=plain(case_dir/'calliope.in');text=actual.read_text()
    need(text==P.C.render(P.namelist(cj)),'new rendered actual input differs');tracked[actual]=sha(actual)
    section=F.forcing_sections(text);nml=P.namelist(cj)
    need(section==P.C.render({k:copy.deepcopy(nml[k]) for k in ('force','forced_fields')}),'actual forcing groups differ')
    old_nominal=old_context['clock_plan']['nominal_dt']
    tokens={}
    for label,value in (('dyadic',DT),('nominal',old_nominal)):
        rendered=P.C.render(P.namelist(dict(cj,dt=value)));found=re.findall(r'^\s+dt = (\S+)\s*$',rendered,re.M)
        need(len(found)==1 and float(found[0].replace('d','e').replace('D','e'))==value,'actual rendered scalar dt token roundtrip differs');tokens[label]=found[0]
    for path in (origin/'src/model/SRMHD_COMP_ISOTH/force.F90',origin/'src/force_common.F90',origin/'src/model/SRMHD_COMP_ISOTH/advance.F90'):
        rel=path.relative_to(origin).as_posix();need(F.COMPILED_SOURCES[rel]==sources[rel],'production forcing/schedule source differs')
    return dict(Q=Q,ctx=ctx,data=d,old=old,origin=origin,P=P,F=F,H=modules['test_clock_fortran.py'],backend=backend,build=build,
        cj=cj,section=section,tracked=tracked,old_traces=old_traces,tokens=tokens,nominal=old_nominal)


class MetadataTests(unittest.TestCase):
    def test_scope_and_unchanged_production_boundary(self):
        clock=CLOCK_DRIVER.read_text();force=FORCE_DRIVER.read_text()
        for token in ('nstep /= 26624',"status='new'",'native_clock_step(tt, tsc, dt)','digits(dt) /= 53','3es30.21e3'):
            self.assertIn(token,clock)
        for token in ("n==128,'only N128 is supported'",'nstep==26624','event==53248.and.sample_count==7',
                      'selected=index==1.or.index==13312.or.index==26624','sampling leaves actual OU coefficients and RNG state unchanged',
                      'second update preserves cached stage2/3 sample'):
            self.assertIn(token,force)
        self.assertNotIn('n==64.or.n==128',force);self.assertNotIn('mpirun',force.lower())
        self.assertEqual((NSTEPS,RAW_RECORDS,3*NSTEPS),(26624,53249,79872))

    def test_compute_guard_before_scientific_initialization(self):
        with mock.patch.dict(os.environ,{},clear=True):
            with self.assertRaises(ValueError):compute_guard()
        self.assertEqual(OLD_HELPER_PINS['test_clock_fortran.py'],'a89d9c076bf7993101ef0d75bdacabf5d8e00044b9436f7abe45631dc85d1adf')

    def test_actual_unique_clock_block_and_pinned_old_helper(self):
        origin=metadata_origin()
        H=load_module(origin/'tests/SRMHD_COMP_ISOTH/unit/test_clock_fortran.py',OLD_HELPER_PINS['test_clock_fortran.py'],'metadata_old_clock_helper')
        text=(origin/'src/model/SRMHD_COMP_ISOTH/advance.F90').read_text();block=H.extract(text)
        self.assertEqual(clock_wrapper(H,block).count(block),1)
        self.assertIn('native_clock_component_extend16_n128',clock_wrapper(H,block))
        for bad in (text+block,text.replace(block,'')):
            with self.assertRaises(ValueError):H.extract(bad)
        self.assertEqual(26624*278678002869,7419523148384256);self.assertLess(26624*278678002869,2**53)

    def test_explicit_header_scope_and_unique_output(self):
        # Metadata format fixture only: no OU or clock evolution.
        header=(b'FORCOU02'+struct.pack(ENDIAN+'5i',2,25,8,NSTEPS,RAW_RECORDS)+struct.pack(ENDIAN+'ddi',DT,6.283185307179586,314159)
            +struct.pack(ENDIAN+'2d',.01,.01)+struct.pack(ENDIAN+'4d',0.,-.5,0.,-.5)
            +b'mx'.ljust(100)+b'my'.ljust(100))
        for axis in range(3):header+=struct.pack(ENDIAN+'50i',*[mode[axis] for mode in MODES for _ in (0,1)])
        import io
        self.assertEqual(read_header(io.BytesIO(header),b'FORCOU02',NSTEPS)['records'],53249)
        with self.assertRaises(ValueError):read_header(io.BytesIO(header),b'FORCOU02',OLD_STEPS)
        self.assertEqual(sha(Path(__file__)),sha(plain(Path(__file__))))
        with self.assertRaises(ValueError):new_output(Path(__file__))


class ScienceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        c=CONFIG;cls.c=c;cls.work=ARGS.work_dir;cls.cache={};cls.exe={};cls.clocks={}
        env=dict(os.environ)
        for key in ('MAKEFLAGS','MFLAGS','MAKEOVERRIDES','GNUMAKEFLAGS','MAKEFILES','GCC_EXEC_PREFIX','COMPILER_PATH','LIBRARY_PATH','CPATH','C_INCLUDE_PATH','CPLUS_INCLUDE_PATH'):
            env.pop(key,None)
        env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',LC_ALL='C');cls.env=env
        F=c['F'];observed=subprocess.run([F.MPIF90,'--showme:command'],env=env,capture_output=True,text=True,check=True,timeout=15)
        need(shlex.split(observed.stdout)==[c['backend']],'current MPI backend differs from production receipt')
        found=shutil.which(c['backend'],path=env.get('PATH'));need(found is not None,'recorded compiler missing; no skipped science')
        compiler=str(Path(found).resolve(strict=True));version=subprocess.run([compiler,'--version'],env=env,capture_output=True,text=True,check=True,timeout=15).stdout.splitlines()[0]
        need(version==c['build']['compiler'][0]['stdout'].splitlines()[0],'current compiler version differs')
        c['tracked'][Path(compiler)]=sha(compiler)
        block=c['H'].extract((c['origin']/'src/model/SRMHD_COMP_ISOTH/advance.F90').read_text());wrapped=clock_wrapper(c['H'],block)
        wrapper=cls.work/'native_clock_component_extend16_n128.F90';wrapper.write_text(wrapped);c['tracked'][wrapper]=sha(wrapper)
        EVIDENCE.update(nstep=NSTEPS,raw_records=RAW_RECORDS,solver_stages=3*NSTEPS,selected_events=EVENTS,N=128,dt=DT,
            context_sha256=ARGS.context_sha256,extension_sha256=ARGS.extension_sha256,clock_plan=c['cj']['clock_plan'],
            source_origin=str(c['origin']),compiled_build_receipt_sha256=BUILD_PIN,old_forcing_scope='N128_canonical from each pinned old build; no N64 prefix substituted',
            actual_clock_block_sha256=hashlib.sha256(block.encode()).hexdigest(),clock_wrapper_sha256=sha(wrapper),
            compiler=dict(resolved_backend=compiler,backend_sha256=sha(compiler),version=version,mpif90=F.MPIF90,showme_command=observed.stdout.strip()),
            input_dt_tokens=c['tokens'],builds={},scope='Actual scalar clock and serial force/common components only; no MHD evolution, MPI collective/FFT or native per-stage force dump')
        module=c['origin']/'src/model/SRMHD_COMP_ISOTH/force.F90'
        for build,flags in F.FLAGS.items():
            work=cls.work/build;work.mkdir();options=[*flags,*F.TRAPS,'-J',str(work),'-I',str(work),'-I',str(module.parent)]
            commands=[
                [compiler,*options,str(wrapper),str(CLOCK_DRIVER),'-o',str(work/'clock')],
                [compiler,*options,'-DFORCING_EXTEND16_N128_STUBS','-c',str(FORCE_DRIVER),'-o',str(work/'stubs.o')],
                [compiler,*options,'-c',str(module),'-o',str(work/'actual.o')],
                [compiler,*options,str(FORCE_DRIVER),str(work/'stubs.o'),str(work/'actual.o'),'-o',str(work/'forcing')]]
            for i,command in enumerate(commands):
                result=subprocess.run(command,cwd=work,env=env,capture_output=True,text=True,timeout=90)
                (work/('build%d.log'%i)).write_text(result.stdout+result.stderr)
                need(result.returncode==0,'component compilation failed: '+build)
            cls.exe[build]=work/'forcing'
            EVIDENCE['builds'][build]=dict(flags=list(flags),instrumentation_flags=list(F.TRAPS),clock_executable_sha256=sha(work/'clock'),
                force_executable_sha256=sha(work/'forcing'),clocks={},runs={})
            for label,value in (('dyadic',DT),('nominal',c['nominal'])):
                raw=work/(label+'.dat');result=subprocess.run([str(work/'clock'),c['tokens'][label],str(NSTEPS),raw.name],cwd=work,env=env,capture_output=True,text=True,timeout=45)
                (work/(label+'.log')).write_text(result.stdout+result.stderr);need(result.returncode==0,'actual scalar clock run failed')
                cls.clocks[build,label]=clock_result(raw,value);EVIDENCE['builds'][build]['clocks'][label]=cls.clocks[build,label];c['tracked'][raw]=sha(raw)

    def component(self,build,variant='canonical'):
        key=build,variant
        if key in self.cache:return self.cache[key]
        cj=self.c['cj'];nml=self.c['P'].namelist(cj);nml={k:copy.deepcopy(nml[k]) for k in ('force','forced_fields')};delta=DT
        if variant=='seed':nml['force']['stir_seed']+=1
        elif variant=='dt':delta*=.5
        elif variant!='canonical':raise ValueError('unknown negative variant')
        work=self.work/build/('N128_'+variant);work.mkdir();input_path=work/'force.in';text=self.c['P'].C.render(nml)
        if variant=='canonical':self.assertEqual(text,self.c['section'])
        input_path.write_text(text);self.c['tracked'][input_path]=sha(input_path);raw_path,sample_path=work/'raw.bin',work/'samples.bin'
        result=subprocess.run([str(self.exe[build]),'128',input_path.name,repr(delta),str(NSTEPS),raw_path.name,sample_path.name],
            cwd=work,env=self.env,capture_output=True,text=True,timeout=240)
        (work/'driver.log').write_text(result.stdout+result.stderr);self.assertEqual(result.returncode,0,result.stdout+result.stderr)
        self.assertEqual(re.findall(r'^GRID\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s*$',result.stdout,re.M),[('128','128','128','128','65','128')])
        self.assertEqual(re.findall(r'^COUNTS\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s*$',result.stdout,re.M),[('53249','53248','79872','7')])
        raw=inspect_raw(raw_path);sample,payloads=inspect_samples(sample_path,NSTEPS,EVENTS)
        self.c['tracked'][raw_path]=raw['trace_sha256'];self.c['tracked'][sample_path]=sample['sha256']
        for h in (raw['header'],sample['header']):
            self.assertEqual(h['dt'],delta);self.assertEqual(h['Lz'],2*math.pi);self.assertEqual(h['stir_seed'],nml['force']['stir_seed'])
            self.assertEqual(h['amplitude'],[cj['forcing']['amplitude']]*2);self.assertEqual(h['frequency'],[cj['forcing']['frequency']]*2)
        answer=dict(raw=raw,sample=sample,payloads=payloads,raw_path=raw_path,sample_path=sample_path)
        self.cache[key]=answer
        EVIDENCE['builds'][build]['runs'][variant]=dict(raw=raw,sample=sample,forcing_input_sha256=sha(input_path))
        return answer

    def test_00_actual_new_clock_full26625rows_both_builds(self):
        for build in self.c['F'].FLAGS:
            r=self.clocks[build,'dyadic'];self.assertTrue(r['within_original_gate']);self.assertEqual(r['max_abs_error'],0.);self.assertEqual(r['final_abs_error'],0.)

    def test_10_original_nominal_remains_expected_negative(self):
        for build in self.c['F'].FLAGS:
            r=self.clocks[build,'nominal'];self.assertFalse(r['within_original_gate']);self.assertEqual(r['first_exceed_step'],7353);self.assertFalse(r['threshold_changed'])
        EVIDENCE['old_failure_reclassified']=False

    def test_20_all_actual_OU_records_and_old8TA_payload_prefix(self):
        for build in self.c['F'].FLAGS:
            a=self.component(build);self.assertTrue(a['raw']['zero_projector_raw_mode_nonzero']);self.assertTrue(a['raw']['all_updated_b_zero'])
            proof=payload_prefix(a['raw_path'],self.c['old_traces'][build]['raw.bin']);EVIDENCE['builds'][build]['old8TA_payload_prefix']=proof

    def test_30_seven_projected_cache_samples_and_old_overlap(self):
        old_events=[0,1,2,13311,13312,26623,26624]
        for build in self.c['F'].FLAGS:
            a=self.component(build);old,old_payloads=inspect_samples(self.c['old_traces'][build]['samples.bin'],OLD_STEPS,old_events)
            self.assertEqual({k:v for k,v in a['sample']['header'].items() if k not in ('nstep','records')},
                             {k:v for k,v in old['header'].items() if k not in ('nstep','records')})
            common=sorted(set(EVENTS)&set(old_events));self.assertEqual(common,[0,1,2,26623,26624])
            for event in common:self.assertEqual(a['payloads'][event],old_payloads[event])
            EVIDENCE['builds'][build]['old8TA_sample_overlap']=dict(events=common,payload_bit_equal=True,old_sample_sha256=old['sha256'])

    def test_40_seed_and_dt_negative_controls(self):
        for build in self.c['F'].FLAGS:
            a,b,c=[self.component(build,v) for v in ('canonical','seed','dt')]
            self.assertEqual(a['raw']['startup_sha256'],b['raw']['startup_sha256']);self.assertEqual(a['raw']['startup_sha256'],c['raw']['startup_sha256'])
            self.assertNotEqual(a['raw']['first_update_sha256'],b['raw']['first_update_sha256']);self.assertNotEqual(a['raw']['first_update_sha256'],c['raw']['first_update_sha256'])
            self.assertNotEqual(a['raw']['seed_state_sha256'],b['raw']['seed_state_sha256']);self.assertEqual(a['raw']['seed_state_sha256'],c['raw']['seed_state_sha256'])
            EVIDENCE['builds'][build]['negative_controls']=dict(changed_seed_coefficients_differ=True,changed_dt_coefficients_differ=True,changed_dt_RNG_states_identical=True)


def main(argv=None):
    global ARGS,CONFIG
    ap=argparse.ArgumentParser(description=__doc__);group=ap.add_mutually_exclusive_group(required=True)
    group.add_argument('--stdlib-only',action='store_true');group.add_argument('--science-only',action='store_true')
    for flag in ('extension-manifest','context'):ap.add_argument('--'+flag,type=Path)
    for flag in ('extension-sha256','context-sha256'):ap.add_argument('--'+flag)
    ap.add_argument('--work-dir',type=Path,required=True);ap.add_argument('--report',type=Path,required=True);ARGS=ap.parse_args(argv)
    if ARGS.science_only:
        compute_guard();need(all(getattr(ARGS,k) is not None for k in ('extension_manifest','extension_sha256','context','context_sha256')),'all four extension/context authorities required')
    work,report=new_output(ARGS.work_dir),new_output(ARGS.report)
    before={p:sha(p) for p in (Path(__file__),CLOCK_DRIVER,FORCE_DRIVER)}
    if ARGS.science_only:CONFIG=initialize_science(ARGS);before.update(CONFIG['tracked'])
    else:
        origin=metadata_origin()
        for path in (origin/'tests/SRMHD_COMP_ISOTH/unit/test_clock_fortran.py',origin/'src/model/SRMHD_COMP_ISOTH/advance.F90'):before[path]=sha(path)
    ARGS.work_dir=work;work.mkdir();expected=5 if ARGS.science_only else 4
    result=unittest.TextTestRunner(verbosity=2,failfast=True).run(unittest.defaultTestLoader.loadTestsFromTestCase(ScienceTests if ARGS.science_only else MetadataTests))
    after_errors=[]
    if ARGS.science_only:before.update(CONFIG['tracked'])
    try:
        unchanged=all(sha(p)==pin for p,pin in before.items())
        if ARGS.science_only:
            Q=CONFIG['Q'];Q.verify_inputs(ARGS.extension_manifest,ARGS.extension_sha256,context=ARGS.context,context_sha256=ARGS.context_sha256,fresh=True)
            need(CONFIG['F'].NSTEPS==13312 and CONFIG['F'].EVENTS==[0,1,2,13311,13312,26623,26624],'old helper globals changed')
    except (OSError,ValueError,TypeError,KeyError) as error:unchanged=False;after_errors.append(type(error).__name__+': '+str(error)[:180])
    passed=result.wasSuccessful() and result.testsRun==expected and not result.skipped and unchanged
    receipt=dict(schema=SCHEMA,phase='science' if ARGS.science_only else 'stdlib',pass_=passed,tests=result.testsRun,expected_tests=expected,
        unexecuted_tests=expected-result.testsRun,skips=len(result.skipped),errors=len(result.errors),failures=len(result.failures),source_unchanged=unchanged,
        extension_sha256=ARGS.extension_sha256,context_sha256=ARGS.context_sha256,native_solver_runs=0,qsub_calls=0,
        scientific_verdict='not_assessed',threshold_changed=False,old_failure_reclassified=False,evidence=EVIDENCE,
        source_sha256_before_and_after={str(p):pin for p,pin in before.items()},after_errors=after_errors)
    with report.open('x') as f:json.dump(receipt,f,indent=2,allow_nan=False);f.write('\n')
    return 0 if passed else 1


if __name__=='__main__':raise SystemExit(main())
