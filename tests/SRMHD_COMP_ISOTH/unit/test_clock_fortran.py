#!/usr/bin/env python3
"""Actual-source scalar clock: stdlib metadata locally, arithmetic on TS compute.

The old nominal-dt failure is an expected negative control, never reclassified.
New dyadic inputs are a different protocol. No native MHD trajectory is run.
"""
import argparse
import hashlib
import importlib
import json
import math
import os
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys
import unittest

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
ADVANCE=ROOT/'src/model/SRMHD_COMP_ISOTH/advance.F90'
DRIVER=HERE/'clock_driver.F90'
MPIF90='/apps/t4/rhel9/free/openmpi/5.0.2-gcc/bin/mpif90'
PRODUCTION_FLAGS=('-DGNU -O3 -march=znver3 -mtune=znver4 -fallow-argument-mismatch '
                  '-ffree-line-length-none -DMEASURE -DSTRIDE1 -DFFTW -fopenmp -DOPENMP').split()
FLAGS={'debug':['-O0','-g','-fcheck=all','-Wall','-Wextra'],
       'production':PRODUCTION_FLAGS}
ARGS=None
EVIDENCE={}


def need(ok,message):
    if not ok:raise ValueError(message)


def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def plain(path):
    p=Path(os.path.abspath(path))
    need(p.is_file() and not any(q.is_symlink() for q in (p,*p.parents)),'plain regular file required')
    return p


def extract(text):
    pattern=r'^([ \t]*tt[ \t]*=[ \t]*tt[ \t]*\+[ \t]*dt[ \t]*\n[ \t]*tsc[ \t]*=[ \t]*tsc[ \t]*\+[ \t]*dt[ \t]*)$'
    matches=list(re.finditer(pattern,text,re.M|re.I))
    need(len(matches)==1,'unique adjacent actual tt/tsc additions required')
    return matches[0].group(1)+'\n'


def wrapper(block):
    return ('module native_clock_component\n use iso_fortran_env, only: real64\n implicit none\ncontains\n'
            ' subroutine native_clock_step(tt,tsc,dt)\n real(real64), intent(inout) :: tt,tsc\n'
            ' real(real64), intent(in) :: dt\n'+block+
            ' end subroutine native_clock_step\nend module native_clock_component\n')


def compute_guard():
    need(os.environ.get('NSLOTS')=='4' and os.environ.get('NHOSTS')=='1'
         and re.fullmatch('[1-9][0-9]*',os.environ.get('JOB_ID','')) is not None,'four-slot single-host compute allocation required')
    need(sys.flags.isolated==1 and sys.dont_write_bytecode,'Python -I -B required')


def sources():
    path=plain(ARGS.source_manifest);need(digest(path)==ARGS.source_sha256,'external source pin differs')
    data=json.loads(path.read_text());need(isinstance(data,dict) and len(data)==334,'complete334 source map required')
    for rel,pin in data.items():
        q=PurePosixPath(rel)
        need(rel and not q.is_absolute() and '..' not in q.parts and q.as_posix()==rel and '\\' not in rel,'unsafe source name')
        need(digest(plain(ROOT/rel))==pin,'source bytes differ: '+rel)
    for p in (ADVANCE,DRIVER,Path(__file__),HERE.parent/'stages/driven_common_dt.py'):
        need(p.relative_to(ROOT).as_posix() in data,'actual clock dependency not pinned')
    return data


def clock_rows(rows,dt):
    """Called only inside the compute scientific phase."""
    maximum=0.;first=None;exact=True
    need(len(rows)==13313,'all zero-to-terminal clock rows required')
    for step,row in enumerate(rows):
        need(len(row)==4 and row[0]==step and all(math.isfinite(x) for x in row),'clock row schema/finite mismatch')
        need(row[1]==dt and row[2]==row[3],'decimal dt roundtrip or paired clocks differ')
        expected=step*dt;error=max(abs(row[2]-expected),abs(row[3]-expected))
        maximum=max(maximum,error);exact=exact and row[2]==expected and row[3]==expected
        if error>1.e-9*dt and first is None:first=step
    return dict(steps=13312,rows=13313,dt=dt,dt_hex=dt.hex(),max_abs_error=maximum,final_abs_error=abs(rows[-1][2]-13312*dt),
                allowance=1.e-9*dt,first_exceed_step=first,within_original_gate=first is None,bitwise_step_product_equal=exact,
                tt_tsc_equal=True,initial_clocks_zero=rows[0][2:]==[0.,0.],decimal_roundtrip=True,threshold_changed=False)


class StdlibTests(unittest.TestCase):
    def test_actual_source_has_unique_paired_updates(self):
        block=extract(ADVANCE.read_text());self.assertIn('tt',block);self.assertIn('tsc',block)
        self.assertEqual(wrapper(block).count(block),1)

    def test_changed_or_ambiguous_source_is_rejected(self):
        text=ADVANCE.read_text();block=extract(text)
        for bad in (text.replace(block,''),text+'\n'+block,text.replace(block,block.replace('+ dt','- dt'))):
            with self.assertRaises(ValueError):extract(bad)

    def test_driver_scope_and_output_precision(self):
        text=DRIVER.read_text()
        for token in ('nstep /= 13312',"status='new'",'native_clock_step(tt, tsc, dt)',"3es30.21e3",'tsc = 0._real64','digits(dt) /= 53'):
            self.assertIn(token,text)
        self.assertNotIn('mpirun',text);self.assertNotIn('sample_force',text)

    def test_missing_allocation_cannot_start_science(self):
        saved={k:os.environ.get(k) for k in ('NSLOTS','NHOSTS','JOB_ID')}
        try:
            for k in saved:os.environ.pop(k,None)
            with self.assertRaises(ValueError):compute_guard()
        finally:
            for k,v in saved.items():
                if v is not None:os.environ[k]=v


class ScienceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        compute_guard();sources();sys.path.insert(0,str(HERE.parent/'stages'))
        C=importlib.import_module('driven_common_dt');_,P,K,_,_=C.science()
        need(K.CLOCK==1.e-9 and C.NSTEPS==13312 and C.SOURCE_COUNT==334,'unchanged clock criterion and fixed scope required')
        cases=[C.expected_case(N,P) for N in (64,128)]
        need(cases[0]['dt']==cases[1]['dt'],'both grids require the same new dt')
        nominal=cases[0]['T_A']/C.PER_TA;plan=C.clock_plan(nominal)
        need(cases[0]['dt']==plan['dt'] and 0<plan['dt']<=nominal,'new dyadic definition differs')
        cls.dt={'nominal':nominal,'dyadic':plan['dt']};cls.raw={};cls.tokens={};rendered={}
        for label,dt in cls.dt.items():
            tokens=[]
            for case in cases:
                text=P.C.render(P.namelist(dict(case,dt=dt)))
                found=re.findall(r'^\s+dt = (\S+)\s*$',text,re.M)
                need(len(found)==1 and float(found[0].replace('d','e').replace('D','e'))==dt,'rendered input dt token differs')
                tokens.append(found[0]);name=label+'_N'+str(case['N'])+'.in'
                (ARGS.work_dir/name).write_text(text);rendered[name]=hashlib.sha256(text.encode()).hexdigest()
            need(tokens[0]==tokens[1],'cross-grid rendered dt differs');cls.tokens[label]=tokens[0]
        block=extract(ADVANCE.read_text());source=wrapper(block)
        (ARGS.work_dir/'native_clock_component.F90').write_text(source)
        EVIDENCE.update(clock_plan=plan,actual_block_sha256=hashlib.sha256(block.encode()).hexdigest(),
                        wrapper_sha256=hashlib.sha256(source.encode()).hexdigest(),driver_sha256=digest(DRIVER),
                        compiler=MPIF90,builds={},input_dt_tokens=cls.tokens,rendered_inputs_sha256=rendered,
                        decimal_scope='Actual workflow renderer dt token passed to Fortran scalar read; prepared IC/full namelist read not executed',
                        scope='Actual-source scalar tt/tsc only; not an MHD trajectory or full solve path')
        for build,flags in FLAGS.items():
            work=ARGS.work_dir/build;work.mkdir();exe=work/'driver'
            command=[MPIF90,*flags,'-ffpe-trap=invalid,zero,overflow',str(ARGS.work_dir/'native_clock_component.F90'),str(DRIVER),'-o',str(exe)]
            result=subprocess.run(command,cwd=work,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=60)
            (work/'build.log').write_bytes(result.stdout);need(result.returncode==0,'clock component compilation failed: '+build)
            EVIDENCE['builds'][build]=dict(flags=flags,executable_sha256=digest(exe),clocks={})
            for label,dt in cls.dt.items():
                raw=work/(label+'.dat')
                result=subprocess.run([str(exe),cls.tokens[label],'13312',raw.name],cwd=work,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=30)
                (work/(label+'.log')).write_bytes(result.stdout);need(result.returncode==0,'clock component run failed')
                rows=[[float(x) for x in line.split()] for line in raw.read_text().splitlines()]
                cls.raw[build,label]=clock_rows(rows,dt)
                EVIDENCE['builds'][build]['clocks'][label]=dict(cls.raw[build,label],raw_sha256=digest(raw),raw_size=raw.stat().st_size)

    def python_check(self,label):
        dt=self.dt[label];tt=0.;rows=[]
        for step in range(13313):
            rows.append([step,dt,tt,tt])
            if step<13312:tt+=dt
        result=clock_rows(rows,dt);EVIDENCE.setdefault('python',{})[label]=result
        return result

    def check_original(self,result):
        self.assertFalse(result['within_original_gate']);self.assertFalse(result['threshold_changed'])

    def check_dyadic(self,result):
        self.assertTrue(result['within_original_gate']);self.assertTrue(result['bitwise_step_product_equal'])
        self.assertEqual(result['max_abs_error'],0.);self.assertTrue(result['initial_clocks_zero'])

    def test_00_python_original_negative_control(self):self.check_original(self.python_check('nominal'))
    def test_10_python_new_dyadic_clock(self):self.check_dyadic(self.python_check('dyadic'))
    def test_20_debug_original_negative_control(self):self.check_original(self.raw['debug','nominal'])
    def test_30_production_original_negative_control(self):self.check_original(self.raw['production','nominal'])
    def test_40_debug_new_dyadic_clock(self):self.check_dyadic(self.raw['debug','dyadic'])
    def test_50_production_new_dyadic_clock(self):self.check_dyadic(self.raw['production','dyadic'])


def main(argv=None):
    global ARGS
    ap=argparse.ArgumentParser(description=__doc__);group=ap.add_mutually_exclusive_group(required=True)
    group.add_argument('--stdlib-only',action='store_true');group.add_argument('--science-only',action='store_true')
    ap.add_argument('--source-manifest',type=Path);ap.add_argument('--source-sha256')
    ap.add_argument('--work-dir',type=Path,required=True);ap.add_argument('--report',type=Path,required=True)
    ARGS=ap.parse_args(argv)
    for p in (ARGS.work_dir,ARGS.report):
        need(not p.exists() and not p.is_symlink() and p.parent.is_dir() and not any(q.is_symlink() for q in p.parents),'fresh plain output required')
    if ARGS.science_only:
        compute_guard();need(ARGS.source_manifest is not None and ARGS.source_sha256 is not None,'external source authority required');before=sources()
    else:before={p:digest(p) for p in (ADVANCE,DRIVER,Path(__file__))}
    ARGS.work_dir=ARGS.work_dir.resolve();ARGS.work_dir.mkdir()
    phase='stdlib' if ARGS.stdlib_only else 'science';expected=4 if ARGS.stdlib_only else 6
    result=unittest.TextTestRunner(verbosity=2,failfast=True).run(unittest.defaultTestLoader.loadTestsFromTestCase(StdlibTests if ARGS.stdlib_only else ScienceTests))
    unchanged=before==(sources() if ARGS.science_only else {p:digest(p) for p in before})
    passed=result.wasSuccessful() and result.testsRun==expected and not result.skipped and unchanged
    receipt=dict(schema='srmhd-dyadic-clock-component-v1',phase=phase,pass_=passed,tests=result.testsRun,expected_tests=expected,
                 unexecuted_tests=expected-result.testsRun,skips=len(result.skipped),errors=len(result.errors),failures=len(result.failures),source_unchanged=unchanged,
                 source_manifest_sha256=ARGS.source_sha256,source_files=334 if ARGS.science_only else None,
                 native_solver_runs=0,qsub_calls=0,threshold_changed=False,old_failure_reclassified=False,evidence=EVIDENCE)
    with ARGS.report.open('x') as f:json.dump(receipt,f,indent=2,allow_nan=False);f.write('\n')
    return 0 if passed else 1


if __name__=='__main__':raise SystemExit(main())
