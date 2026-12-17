#!/usr/bin/env python3
"""Bound production monitor component: local stdlib metadata; TS compute science.

--stdlib-only never imports NumPy or compiles Fortran. The scientific phase
extracts the actual routine verbatim and links actual srmhd_recovery.F90.
Four logical pencils use capture/replay reductions, not a real MPI collective.
Original failed data and criteria are never changed or reclassified.
"""
import argparse
import ast
import hashlib
import importlib
import json
import math
import os
import re
import shlex
import shutil
import struct
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
ADVANCE=ROOT/'src/model/SRMHD_COMP_ISOTH/advance.F90'
FIELDS=ADVANCE.parent/'fields.F90'
RECOVERY=ADVANCE.parent/'srmhd_recovery.F90'
DRIVER=HERE/'get_monitor_sums_driver.F90'
BASELINE_SHA256='70ca46abdb78efd7ffb7f0a54915657697659df674f5ece7add00a60fc9d68b6'
FIXTURE_SHA256='df6248f8655f002ea67f338427a7d5a622c03508efdfd81bd7fe3ffee6904c4a'
TRANSFER_SHA256='66318a2af9d6b8bb1f8f00ebc1534d6fa0f83e8f3a018b96bded5349e32668c1'
FLAGS={'debug':['-O0','-g','-fcheck=all','-Wall','-Wextra','-fopenmp'], 'optimized':None}
PRODUCTION_FLAGS=('-DGNU -O3 -march=znver3 -mtune=znver4 -fallow-argument-mismatch '
                  '-ffree-line-length-none -DMEASURE -DSTRIDE1 -DFFTW -fopenmp -DOPENMP').split()
COMMON=['-ffpe-trap=invalid,zero,overflow']
MPIF90='/apps/t4/rhel9/free/openmpi/5.0.2-gcc/bin/mpif90'
PHYSICAL=list(range(23))+[25,26]
MEASURED=list(range(2,23))
RTOL=1e-11
CONFIG=None
WORK=None


def plain(path):
    p=Path(os.path.abspath(path))
    if any(q.is_symlink() for q in (p,*p.parents)) or not p.is_file():
        raise ValueError('missing/aliased regular file: '+p.name)
    return p


def safe(root,name):
    p=Path(name)
    if not isinstance(name,str) or not name or p.is_absolute() or p.as_posix()!=name or '..' in p.parts or '\\' in name:
        raise ValueError('unsafe relative artifact')
    return plain(Path(root)/name)


def digest(path,algorithm='sha256'):
    h=hashlib.new(algorithm)
    with plain(path).open('rb') as f:
        for data in iter(lambda:f.read(1<<20),b''):h.update(data)
    return h.hexdigest()


def pinned_json(path,pin):
    if not isinstance(pin,str) or re.fullmatch('[0-9a-f]{64}',pin) is None or digest(path)!=pin:
        raise ValueError('external SHA256 differs')
    return json.loads(plain(path).read_text())


def extract_text(text):
    starts=list(re.finditer(r'^\s*subroutine\s+get_monitor_sums\s*\(mon,\s*ext\)\s*$',text,re.M|re.I))
    ends=list(re.finditer(r'^\s*end\s+subroutine\s+get_monitor_sums\s*$',text,re.M|re.I))
    if len(starts)!=1 or len(ends)!=1 or starts[0].start()>=ends[0].start():
        raise ValueError('unique exact production monitor routine required')
    body=text[starts[0].start():ends[0].end()]+'\n'
    declarations=[]
    for line in text[:starts[0].start()].splitlines():
        if re.match(r'\s*integer\s*,\s*parameter\s*::',line,re.I) and re.search(r'\b(?:nmon|nexm|imon_\w+)\s*=',line,re.I):
            declarations.append(line)
    names=set(re.findall(r'\b(nmon|nexm|imon_\w+)\s*=', '\n'.join(declarations),re.I))
    expected={'nmon','nexm'}|{'imon_'+x for x in ('M','px','py','pz','E','Efl','EE','EB','EBm','EdB','rho','b2','v2','u2','nit')}
    if names!=expected or '!$omp' not in body or 'call sum_allreduce(sm)' not in body:
        raise ValueError('actual monitor authority declarations/collective/OMP missing')
    return '\n'.join(declarations)+'\n',body


def field_declarations(text):
    lines=[line for line in text.splitlines() if re.match(r'\s*integer\s*,\s*parameter\s*::',line,re.I)
           and re.search(r'\b(?:nfields|ilnD|isx|isy|isz|ibx|iby|ibz)\s*=',line,re.I)]
    names=set(re.findall(r'\b(nfields|ilnD|isx|isy|isz|ibx|iby|ibz)\s*=', '\n'.join(lines),re.I))
    if names!={'nfields','ilnD','isx','isy','isz','ibx','iby','ibz'}:
        raise ValueError('actual field index declarations differ')
    return '\n'.join(lines)+'\n'


def wrapper(source,fields):
    declarations,body=extract_text(source)
    return ('module monitor_component\n  use p3dfft\n  use monitor_test_state\n  implicit none\n'+
            declarations+field_declarations(fields)+'contains\n'+body+'end module monitor_component\n')


def output_guard(path):
    p=Path(os.path.abspath(path))
    if p.exists() or not p.parent.is_dir() or any(q.is_symlink() for q in (p,*p.parents)):
        raise ValueError('receipt must be a new nonaliased file')
    return p


def compute_guard():
    if os.environ.get('NSLOTS')!='4' or os.environ.get('NHOSTS')!='1' or not re.fullmatch('[1-9][0-9]*',os.environ.get('JOB_ID','')):
        raise ValueError('scientific phase requires a separately approved four-slot single-host compute job')
    if sys.flags.isolated!=1 or not sys.dont_write_bytecode:
        raise ValueError('scientific phase requires Python -I -B')
    for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'


def build_authority(data,source_pin,source_count):
    if data.get('schema')!='srmhd-monitor-bmean-build-v1' or data.get('pass_') is not True \
            or data.get('source_manifest_sha256')!=source_pin or data.get('source_files')!=source_count \
            or data.get('source_unchanged') is not True or data.get('dependencies_unchanged') is not True \
            or data.get('compile_flags')!=PRODUCTION_FLAGS or data.get('native_solver_runs')!=0:
        raise ValueError('production compiler/build/source authority differs')
    info=data.get('compiler',[])
    options=('--version','--showme','--showme:command')
    if len(info)!=3 or any(item.get('argv')!=[MPIF90,option] or item.get('returncode')!=0 \
                          or item.get('timed_out') is not False or not isinstance(item.get('stdout'),str) or not item['stdout'].strip()
                          for item,option in zip(info,options)):
        raise ValueError('production MPI compiler observations differ')
    words=shlex.split(info[2]['stdout'])
    if len(words)!=1 or re.fullmatch(r'gfortran(?:-[0-9.]+)?',Path(words[0]).name) is None:
        raise ValueError('a single GNU Fortran backend command is required')
    return words[0]


class MetadataTests(unittest.TestCase):
    def test_actual_extraction_preserves_full_body_and_omp(self):
        text=plain(ADVANCE).read_text();decl,body=extract_text(text)
        self.assertIn(body.rstrip(),text);self.assertIn('!$omp reduction(+:sm)',body)
        self.assertIn('nmon = 15',decl);self.assertIn('nexm = 7',decl)
        self.assertIn(body,wrapper(text,plain(FIELDS).read_text()))
        driver=plain(DRIVER).read_text()
        self.assertIn('ilx_en=64,ily_st=1,ily_en=128',driver)
        self.assertIn('D_r(128,64,64)',driver)
        self.assertIn('do i=1,64',driver);self.assertIn('do j=1,128',driver)

    def test_duplicate_or_missing_routine_or_authority_rejected(self):
        text=plain(ADVANCE).read_text();_,body=extract_text(text)
        for bad in (text+body,text.replace('subroutine get_monitor_sums(mon, ext)','subroutine renamed(mon, ext)',1),
                    text.replace('integer, parameter :: nmon = 15','integer :: nmon = 15',1)):
            with self.assertRaises(ValueError):extract_text(bad)
        with self.assertRaises(ValueError):field_declarations('integer :: nfields=7\n')

    def test_external_binding_and_aliases_are_enforced(self):
        with tempfile.TemporaryDirectory(dir=WORK) as d:
            root=Path(d).resolve();p=root/'bound.json';p.write_text('{}')
            self.assertEqual(pinned_json(p,digest(p)),{})
            pin=digest(p);p.write_text('{"changed":true}')
            with self.assertRaises(ValueError):pinned_json(p,pin)
            alias=root/'alias';alias.symlink_to(p)
            with self.assertRaises(ValueError):plain(alias)
            with self.assertRaises(ValueError):safe(root,'../bound.json')
            with self.assertRaises(ValueError):output_guard(p)
        pin='a'*64
        receipt=dict(schema='srmhd-monitor-bmean-build-v1',pass_=True,source_manifest_sha256=pin,source_files=327,
                     source_unchanged=True,dependencies_unchanged=True,compile_flags=list(PRODUCTION_FLAGS),native_solver_runs=0,
                     compiler=[dict(argv=[MPIF90,option],returncode=0,timed_out=False,stdout='gfortran\n')
                               for option in ('--version','--showme','--showme:command')])
        self.assertEqual(build_authority(receipt,pin,327),'gfortran')
        bad=dict(receipt,compile_flags=['-O3'])
        with self.assertRaises(ValueError):build_authority(bad,pin,327)
        with self.assertRaises(ValueError):build_authority(receipt,'b'*64,327)

    def test_science_guard_precedes_compiler_or_numpy(self):
        tree=ast.parse(Path(__file__).read_text())
        imports=[n for n in tree.body if isinstance(n,(ast.Import,ast.ImportFrom))]
        self.assertFalse(any('numpy' in ast.dump(n) for n in imports))
        body=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='main')
        calls=[n.func.id for n in ast.walk(body) if isinstance(n,ast.Call) and isinstance(n.func,ast.Name)]
        self.assertIn('compute_guard',calls)
        self.assertIn('initialize_science',calls)
        guard=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='compute_guard')
        from types import SimpleNamespace
        fake=SimpleNamespace(environ={'NSLOTS':'4','NHOSTS':'2','JOB_ID':'1'})
        ns=dict(os=fake,re=re,sys=SimpleNamespace(flags=SimpleNamespace(isolated=1),dont_write_bytecode=True))
        exec(compile(ast.Module(body=[guard],type_ignores=[]),'<actual-compute-guard>','exec'),ns)
        with self.assertRaises(ValueError):ns['compute_guard']()
        fake.environ['NHOSTS']='1';ns['compute_guard']()
        fake.environ['NSLOTS']='1'
        with self.assertRaises(ValueError):ns['compute_guard']()
        main=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='main')
        def denied():raise RuntimeError('resource guard reached')
        ns=dict(argparse=argparse,Path=Path,output_guard=output_guard,compute_guard=denied,__doc__='guard fixture')
        exec(compile(ast.Module(body=[main],type_ignores=[]),'<actual-main-write-guard>','exec'),ns)
        with tempfile.TemporaryDirectory(dir=WORK) as d:
            root=Path(d).resolve();out=root/'report.json';work=root/'not_created'
            with self.assertRaisesRegex(RuntimeError,'resource guard reached'):
                ns['main'](['--science-only','--report',str(out),'--work-dir',str(work)])
            self.assertFalse(work.exists());self.assertFalse(out.exists())
            ns['compute_guard']=lambda:None
            with self.assertRaisesRegex(ValueError,'science.*work-dir'):
                ns['main'](['--science-only','--report',str(out)])
            self.assertFalse(out.exists())


def values_to_cons(mon,ext,M0):
    """Only21 monitor-owned physical columns; clock/divB are outside this unit."""
    row=[0.]*27;row[2]=mon[0];row[3]=(mon[0]-M0)/M0
    row[4:17]=mon[1:14]
    row[17:23]=[-ext[1],ext[0],-ext[3],ext[2],ext[4],ext[5]]
    return row


def analytic_reference(mode):
    cells=[];V=(2*math.pi)**3;h=1.04;theta=.01
    for i in range(1,5):
        for j in (1,2):
            for k in (1,2):
                rho=1.;v=[0.,0.,0.];nit=0
                if mode=='guide':B=[0.,0.,2.]
                else:
                    B=[.125+.25*(-1)**i,-.0625+.5*(-1)**j,.25+2*(-1)**k];nit=(i-1)%4
                    if mode=='structured':rho=1.+.125*((i-1)%4);v=[.125*(-1)**i,.0625*(-1)**j,0.]
                v2=math.fsum(x*x for x in v);W=1/math.sqrt(1-v2);D=rho*W
                B2=math.fsum(x*x for x in B);vB=math.fsum(a*b for a,b in zip(v,B))
                S=[(h*rho*W*W+B2)*a-vB*b for a,b in zip(v,B)]
                E=h*rho*W*W-theta*rho+.5*(B2*(1+v2)-vB*vB)
                cells.append([D,*S,E,D*(h*W-1-theta/W),.5*(B2*v2-vB*vB),.5*B2,
                              rho,B2/(W*W)+vB*vB,v2,W*W*v2,*B,float(nit),W,math.sqrt(v2)])
    avg=lambda n:math.fsum(c[n] for c in cells)/len(cells)
    EBm=.5*V*math.fsum(avg(n)**2 for n in (12,13,14));EB=V*avg(7)
    mon=[V*avg(n) for n in range(8)]+[EBm,EB-EBm]+[V*avg(n) for n in range(8,12)]+[avg(15)]
    ext=[max(c[8] for c in cells),-min(c[8] for c in cells),max(c[0] for c in cells),-min(c[0] for c in cells),
         max(c[16] for c in cells),max(c[17] for c in cells),max(c[15] for c in cells)]
    return mon,ext


def initialize_science(args,top):
    """Validate source/fixture authority before NumPy import or compilation."""
    baseline=plain(args.baseline_source)
    if args.baseline_sha256!=BASELINE_SHA256 or digest(baseline)!=BASELINE_SHA256:
        raise ValueError('original externally pinned baseline source required')
    source_map=pinned_json(args.source_manifest,args.source_sha256);tracked={baseline,plain(args.source_manifest)}
    if len(source_map)!=327:raise ValueError('complete327-file committed source pool required')
    for rel,pin in source_map.items():
        p=safe(ROOT,rel)
        if digest(p)!=pin:raise ValueError('committed source pool differs')
        tracked.add(p)
    for p in (ADVANCE,FIELDS,RECOVERY,DRIVER,Path(__file__)):
        if p.relative_to(ROOT).as_posix() not in source_map:raise ValueError('component authority absent from committed pool')
    build_path=plain(args.build_receipt)
    if build_path!=ROOT/'audit/build_monitor_bmean.json':raise ValueError('canonical production build receipt required')
    build=pinned_json(build_path,args.build_sha256)
    backend_command=build_authority(build,args.source_sha256,len(source_map));tracked.add(build_path)
    binary=safe(ROOT,build['binary']['path'])
    if digest(binary)!=build['binary']['sha256']:raise ValueError('production binary differs from build receipt')
    tracked.add(binary)
    manifest=plain(args.fixture_manifest)
    if args.fixture_sha256!=FIXTURE_SHA256:raise ValueError('original N128 fixture external pin required')
    d=pinned_json(manifest,FIXTURE_SHA256);tracked.add(manifest)
    runs=manifest.parent.with_name(manifest.parent.name.removesuffix('_reference'))
    oldroot=manifest.parents[4];transfer=oldroot/'audit/transfer_manifest.json'
    raw=pinned_json(transfer,TRANSFER_SHA256);tracked.add(transfer)
    if raw.get('job_id')!=9741242 or raw.get('operational_pass') is not False:
        raise ValueError('original failed execution must retain its identity and verdict')
    for base,key,algorithm in ((runs,'input_snapshot','md5'),(manifest.parent,'reference_snapshot','sha256')):
        for rel,pin in d[key].items():
            p=safe(base,rel)
            if digest(p,algorithm)!=pin:raise ValueError('original fixture input/reference differs')
            tracked.add(p)
    run=runs/'cold_N128_n100';cj=json.loads(safe(run,'case.json').read_text());cons_path=safe(run,'conservation.dat')
    layout=cj['layout']['real']
    if layout['axes']!=['x','z','y'] or len(layout['subarrays'])!=4 \
            or any(block['starts']!=[(rank%2)*64,(rank//2)*64,0] or block['subsizes']!=[64,64,128]
                   for rank,block in enumerate(layout['subarrays'])):
        raise ValueError('frozen real-pencil grouping must be x64,z64,y128')
    if digest(cons_path)!=raw['files'][cons_path.relative_to(oldroot).as_posix()]['sha256']:
        raise ValueError('original native rows differ')
    tracked.add(cons_path)
    desc=d['reference'];file=safe(manifest.parent,desc['filename'])
    if digest(file)!=desc['file_sha256']:raise ValueError('fixed NPY file digest differs')
    before={str(p):digest(p) for p in tracked}
    sys.path.insert(0,str(HERE.parent/'stages'))
    np=importlib.import_module('numpy');P=importlib.import_module('gen_driven_perf')
    if plain(P.__file__)!=HERE.parent/'stages/gen_driven_perf.py':raise ValueError('helper imported from another source pool')
    u=np.load(file,allow_pickle=False)
    if u.shape!=(7,128,128,65) or list(u.shape)!=desc['shape'] or u.dtype!=np.dtype('complex128') \
            or u.dtype.str!=desc['dtype'] or not np.isfinite(u).all() or hashlib.sha256(u.tobytes()).hexdigest()!=desc['array_sha256']:
        raise ValueError('NPY array shape/dtype/finite/raw digest differs')
    if P.read_state(run,cj).tobytes()!=u.tobytes():raise ValueError('actual IC differs from frozen NPY bytes')
    g=P.G.Grid(128,128,128);num=P.namelist(cj)['numerics_parameters']
    m=P.S3.Map(g,cj['theta'],rec_tol=num['rec_tol'],rec_maxit=num['rec_maxit'])
    with np.errstate(over='raise',invalid='raise',divide='raise'):
        primitive=m.prim(m.filter_state(u))
    mo=m.monitors(primitive);reference=m.cons_row(0.,cj['dt'],mo,mo['M'])
    fixture=top/'original_fields';fixture.mkdir()
    for rank in range(4):
        xs=slice((rank%2)*64,(rank%2+1)*64);zs=slice((rank//2)*64,(rank//2+1)*64)
        with (fixture/('rank%d.bin'%(rank+1))).open('xb') as f:
            for key in ('D','W','rho'):
                f.write(np.asarray(primitive[key][xs,zs,:].transpose(2,1,0),dtype=np.float64).tobytes(order='F'))
            for component in primitive['v']:
                f.write(np.asarray(component[xs,zs,:].transpose(2,1,0),dtype=np.float64).tobytes(order='F'))
            f.write(np.asarray(primitive['w'][:,xs,zs,:].transpose(3,2,1,0),dtype=np.float64).tobytes(order='F'))
            f.write(np.asarray(primitive['nit'][xs,zs,:].transpose(2,1,0),dtype=np.int32).tobytes(order='F'))
    native=np.atleast_2d(np.loadtxt(cons_path))
    if native.shape!=(101,27) or not np.isfinite(native).all():raise ValueError('original native table schema differs')
    before.update({str(p):digest(p) for p in fixture.iterdir()})
    return dict(baseline=baseline,tracked=before,fixture=fixture,reference=reference,mon=mo,native=native[0].tolist(),
                scale=max(abs(mo['M']),abs(mo['E']),1.),source_pin=args.source_sha256,backend_command=backend_command,
                build=build,production_flags=list(build['compile_flags']),build_pin=args.build_sha256)


class ScientificTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c=CONFIG;cls.top=Path(WORK);cls.cache={};cls.evidence={};cls.exe={};cls.ab_evidence={}
        cls.compiler_env=dict(os.environ)
        for name in ('MAKEFLAGS','MFLAGS','MAKEOVERRIDES','GNUMAKEFLAGS','MAKEFILES','GCC_EXEC_PREFIX',
                     'COMPILER_PATH','LIBRARY_PATH','CPATH','C_INCLUDE_PATH','CPLUS_INCLUDE_PATH'):
            cls.compiler_env.pop(name,None)
        cls.compiler_env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',LC_ALL='C')
        shown=subprocess.run([MPIF90,'--showme:command'],env=cls.compiler_env,capture_output=True,text=True,check=True,timeout=15)
        if shlex.split(shown.stdout)!=[cls.c['backend_command']]:raise ValueError('current MPI backend differs from pinned build receipt')
        found=shutil.which(cls.c['backend_command'],path=cls.compiler_env.get('PATH'))
        if found is None:raise RuntimeError('recorded GNU Fortran backend unavailable; no skipped science')
        compiler=str(Path(found).resolve(strict=True))
        cls.version=subprocess.run([compiler,'--version'],env=cls.compiler_env,capture_output=True,text=True,check=True,timeout=15).stdout.splitlines()[0]
        if cls.version!=cls.c['build']['compiler'][0]['stdout'].splitlines()[0]:
            raise ValueError('resolved backend version differs from production build compiler')
        cls.compiler_identity=dict(resolved_backend=compiler,backend_sha256=digest(Path(compiler)),
                                   mpif90=MPIF90,showme_command=shown.stdout.strip(),same_recorded_backend_command=True)
        for label,path in (('baseline',cls.c['baseline']),('candidate',ADVANCE)):
            for build,flags in FLAGS.items():
                flags=list(cls.c['production_flags'] if build=='optimized' else flags)
                work=cls.top/(label+'_'+build);work.mkdir();src=work/'monitor_component.f90'
                src.write_text(wrapper(plain(path).read_text(),plain(FIELDS).read_text()))
                common=[compiler,*flags,*COMMON,'-J',str(work),'-I',str(work)]
                commands=[[*common,'-DMONITOR_STUBS','-c',str(DRIVER),'-o',str(work/'stubs.o')],
                          [*common,'-c',str(RECOVERY),'-o',str(work/'recovery.o')],
                          [*common,'-c',str(src),'-o',str(work/'actual.o')],
                          [*common,str(DRIVER),str(work/'stubs.o'),str(work/'recovery.o'),str(work/'actual.o'),'-o',str(work/'driver')]]
                for index,command in enumerate(commands):
                    p=subprocess.run(command,cwd=work,env=cls.compiler_env,capture_output=True,text=True,timeout=90)
                    (work/('build%d.log'%index)).write_text(p.stdout+p.stderr)
                    if p.returncode:raise RuntimeError(label+'/'+build+' compilation failed: '+p.stdout+p.stderr)
                cls.exe[label,build]=work/'driver'
                cls.evidence[label+'/'+build]=dict(flags=[*flags,*COMMON],wrapper_sha256=digest(src),
                    production_compile_flags=list(cls.c['production_flags']) if build=='optimized' else None,
                    instrumentation_flags=list(COMMON),executable_sha256=digest(work/'driver'),runs={})

    def run_case(self,label,build,mode,threads):
        key=label,build,mode,threads
        if key in self.cache:return self.cache[key]
        env=dict(os.environ);env.update(OMP_NUM_THREADS=str(threads),OMP_DYNAMIC='FALSE')
        p=subprocess.run([str(self.exe[label,build]),mode,str(self.c['fixture']),str(threads)],env=env,
                         capture_output=True,text=True,timeout=120)
        self.assertEqual(p.returncode,0,p.stdout+p.stderr)
        rows={};local=[];ext=[]
        for line in p.stdout.splitlines():
            fields=line.split()
            if not fields:continue
            if fields[0]=='THREADS':self.assertEqual(int(fields[1]),threads)
            elif fields[0] in ('MON','EXT'):rows[fields[0]]=[float(x) for x in fields[1:]]
            elif fields[0]=='LOCAL_SM':local.append([float(x) for x in fields[2:]])
            elif fields[0]=='LOCAL_EXT':ext.append([float(x) for x in fields[2:]])
            else:self.fail('unexpected driver record')
        self.assertEqual((len(rows['MON']),len(rows['EXT']),len(local),len(ext)),(15,7,4,4))
        self.assertTrue(all(math.isfinite(x) for a in [rows['MON'],rows['EXT'],*local,*ext] for x in a))
        rows.update(local_sm=local,local_ext=ext)
        self.cache[key]=rows;self.evidence[label+'/'+build]['runs'][mode+'/OMP'+str(threads)]=rows
        return rows

    def check_allowance(self,actual,expected,scale):
        ratios=[]
        for j in MEASURED:
            allowance=RTOL*scale+RTOL*abs(expected[j]);ratios.append(abs(actual[j]-expected[j])/allowance)
            self.assertLessEqual(ratios[-1],1.,'physical column %d'%(j+1))
        return max(ratios)

    def test_original_baseline_O3_OMP1_reproduces_failed_EdB(self):
        old=self.run_case('baseline','optimized','original',1)
        row=values_to_cons(old['MON'],old['EXT'],self.c['mon']['M']);expected=self.c['reference'];scale=self.c['scale']
        allowance=RTOL*scale+RTOL*abs(expected[12])
        self.assertGreater(abs(row[12]-expected[12]),allowance)
        self.assertLessEqual(abs(row[12]-self.c['native'][12]),allowance)

    def test_candidate_original_all_builds_and_threads_keep_existing_allowance(self):
        for build in FLAGS:
            for threads in (1,2,4):
                with self.subTest(build=build,threads=threads):
                    new=self.run_case('candidate',build,'original',threads)
                    row=values_to_cons(new['MON'],new['EXT'],self.c['mon']['M'])
                    self.check_allowance(row,self.c['reference'],self.c['scale'])

    def test_analytic_guide_signed_components_and_nonuniform_states(self):
        for mode in ('guide','mixed','structured'):
            mon,ext=analytic_reference(mode);expected=values_to_cons(mon,ext,mon[0]);scale=max(abs(mon[0]),abs(mon[4]),1.)
            for build in FLAGS:
                for threads in (1,2,4):
                    with self.subTest(mode=mode,build=build,threads=threads):
                        new=self.run_case('candidate',build,mode,threads)
                        self.check_allowance(values_to_cons(new['MON'],new['EXT'],mon[0]),expected,scale)
                        self.assertEqual(new['MON'][14],mon[14]);self.assertEqual(new['EXT'][6],ext[6])

    def test_report_other_sm_ext_differences_without_bit_gate(self):
        def compare(a,b,index):
            return dict(index_1based=index+1,baseline=a,candidate=b,difference=b-a,
                        bit_exact=struct.pack('=d',a)==struct.pack('=d',b))
        for mode in ('guide','mixed','structured','original'):
            for build in FLAGS:
                for threads in (1,2,4):
                    with self.subTest(mode=mode,build=build,threads=threads):
                        old,new=[self.run_case(label,build,mode,threads) for label in ('baseline','candidate')]
                        self.ab_evidence[mode+'/'+build+'/OMP'+str(threads)]=dict(classification='reported_only',
                            local_sm_excluding_Bsum=[[compare(a[j],b[j],j) for j in list(range(12))+[15]]
                                for a,b in zip(old['local_sm'],new['local_sm'])],
                            local_ext=[[compare(a[j],b[j],j) for j in range(7)]
                                for a,b in zip(old['local_ext'],new['local_ext'])],
                            global_mon=[compare(a,b,j) for j,(a,b) in enumerate(zip(old['MON'],new['MON']))],
                            global_ext=[compare(a,b,j) for j,(a,b) in enumerate(zip(old['EXT'],new['EXT']))],
                            gate='none; candidate frozen physical allowance and unchanged source expressions remain mandatory')

    def test_non_Bmean_sm_ext_and_monitor_expressions_unchanged_in_source(self):
        def expressions(path):
            _,body=extract_text(plain(path).read_text())
            return [re.sub(r'\s+','',line.split('!')[0]) for line in body.splitlines()
                    if re.match(r'\s*(?:sm\(|ext\(|mon\()',line) and '=' in line and not re.match(r'\s*sm\(13:15\)',line)]
        self.assertEqual(expressions(self.c['baseline']),expressions(ADVANCE))


def main(argv=None):
    global CONFIG,WORK
    ap=argparse.ArgumentParser(description=__doc__);mode=ap.add_mutually_exclusive_group()
    mode.add_argument('--stdlib-only',action='store_true');mode.add_argument('--science-only',action='store_true')
    ap.add_argument('--report',type=Path,required=True);ap.add_argument('--work-dir',type=Path)
    for name in ('baseline-source','fixture-manifest','source-manifest','build-receipt'):ap.add_argument('--'+name,type=Path)
    for name in ('baseline-sha256','fixture-sha256','source-sha256','build-sha256'):ap.add_argument('--'+name)
    args=ap.parse_args(argv);report=output_guard(args.report)
    if not args.stdlib_only:
        compute_guard()
        if args.work_dir is None:raise ValueError('science requires explicit --work-dir')
        if any(getattr(args,name) is None for name in ('baseline_source','baseline_sha256','fixture_manifest','fixture_sha256',
                                                      'source_manifest','source_sha256','build_receipt','build_sha256')):
            raise ValueError('all external baseline/fixture/source/build pins are required')
    source_before={p:digest(p) for p in (ADVANCE,FIELDS,RECOVERY,DRIVER,Path(__file__))}
    temp=None
    if args.work_dir:
        work=output_guard(args.work_dir);work.mkdir();WORK=str(work)
    else:temp=tempfile.TemporaryDirectory(prefix='monitor_component_');WORK=str(Path(temp.name).resolve())
    classes=[MetadataTests]
    try:
        if not args.stdlib_only:
            CONFIG=initialize_science(args,Path(WORK));classes=[ScientificTests] if args.science_only else classes+[ScientificTests]
        suite=unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromTestCase(c) for c in classes)
        result=unittest.TextTestRunner(verbosity=2).run(suite)
        unchanged=all(digest(p)==h for p,h in source_before.items())
        if CONFIG is not None:unchanged=unchanged and all(digest(Path(p))==h for p,h in CONFIG['tracked'].items())
        payload=dict(schema='srmhd-monitor-sums-component-tests-v1',phase='stdlib' if args.stdlib_only else 'science',
                     pass_=result.wasSuccessful() and not result.skipped and unchanged,tests=result.testsRun,skips=len(result.skipped),
                     failures=len(result.failures),errors=len(result.errors),source_unchanged=unchanged,
                     sources_sha256={p.relative_to(ROOT).as_posix():digest(p) for p in (ADVANCE,FIELDS,RECOVERY,DRIVER,Path(__file__))},
                     measured_physical_columns_1based=[x+1 for x in MEASURED],outside_component_columns_1based=[1,2,26,27],
                     criterion='existing 1e-11*scale+1e-11*abs(expected); no accuracy/stationarity criterion',
                     scope='actual extracted routine/recovery,4logical-rank capture/replay,not actual MPI/FFT/evolution',
                     solver_executions=0,new_native_jobs=0)
        if CONFIG is not None:payload.update(compiler=getattr(ScientificTests,'version',None),builds=getattr(ScientificTests,'evidence',{}),
            original_decision_changed=False,fixture_sha256=FIXTURE_SHA256,baseline_source_sha256=BASELINE_SHA256,
            source_manifest_sha256=args.source_sha256,production_build_receipt_sha256=args.build_sha256,
            compiler_identity=getattr(ScientificTests,'compiler_identity',None),real_pencil_storage_shape_yzx=[128,64,64],
            old_new_diagnostic_comparison=getattr(ScientificTests,'ab_evidence',{}),
            private_real_fixture_sha256={p.name:digest(p) for p in CONFIG['fixture'].iterdir()})
        encoded=json.dumps(payload,indent=2,sort_keys=True,allow_nan=False)+'\n'
        with report.open('x') as f:f.write(encoded)
        return 0 if payload['pass_'] else 1
    finally:
        if temp is not None:temp.cleanup()


if __name__=='__main__':raise SystemExit(main())
