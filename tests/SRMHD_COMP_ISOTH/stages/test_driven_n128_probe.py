#!/usr/bin/env python3
"""N128 pilot checks: local stdlib only; scientific phases in one TS batch.

--analytic-only runs metadata/timer/clock/prefix fixtures, never a solver.
--inputs-only requires the actual newly generated pinned N128 context. Missing
context fails instead of skipping. Temp files use the explicit --work-dir.
"""
import argparse
import ast
import copy
import hashlib
import importlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path, PurePosixPath
from types import SimpleNamespace, ModuleType
from unittest.mock import patch

HERE=Path(__file__).resolve().parent
WORK=None
CONTEXT=None
NAMES=('cold_N128_n100','cold_N128_n200')


class TempTests(unittest.TestCase):
    def setUp(self):
        if WORK is None: raise RuntimeError('explicit work directory required')
        self.tmp=tempfile.TemporaryDirectory(dir=str(WORK));self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)


class StdlibTests(TempTests):
    def setUp(self):
        super().setUp()
        old=ast.parse((HERE/'gen_driven_perf.py').read_text())
        self.p=dict(Path=Path,PurePosixPath=PurePosixPath,os=os)
        functions=[n for n in old.body if isinstance(n,ast.FunctionDef) and n.name in ('_no_alias','safe')]
        exec(compile(ast.Module(body=functions,type_ignores=[]),'<actual-path-guards>','exec'),self.p)
        self.tree=ast.parse((HERE/'driven_n128_probe.py').read_text())
        literal=next(ast.literal_eval(n.value) for n in self.tree.body if isinstance(n,ast.Assign)
                     and any(isinstance(t,ast.Name) and t.id=='_PROTOCOL_JSON' for t in n.targets))
        self.ns=dict(Path=Path,ROOT=self.root,json=json,hashlib=hashlib,
                     P=SimpleNamespace(**{k:self.p[k] for k in ('_no_alias','safe')}),
                     _PROTOCOL_JSON=literal,STEPS=(100,200))
        wanted={'protocol_definition','protocol_hash','case_names','_new_tree','_json'}
        functions=[n for n in self.tree.body if isinstance(n,ast.FunctionDef) and n.name in wanted]
        self.assertEqual({n.name for n in functions},wanted)
        exec(compile(ast.Module(body=functions,type_ignores=[]),'<actual-probe-guards>','exec'),self.ns)

    def test_frozen_protocol_scope_and_fresh_copy(self):
        p=self.ns['protocol_definition']()
        self.assertEqual(p['case_order'],list(NAMES));self.assertEqual(p['steps'],[100,200])
        self.assertEqual((p['N'],p['theta'],p['sigma0'],p['A'],p['chi']),(128,.01,10.,.1,.01))
        self.assertEqual(p['prefix'],{'conservation.dat':101,'budget.dat':100,'cfl.dat':100,'reg.dat':100})
        self.assertEqual(p['scientific_verdict'],'not_assessed')
        self.assertIn('unmeasured',p['actual_forcing_evidence'])
        p['case_order'].clear();self.assertEqual(self.ns['protocol_definition']()['case_order'],list(NAMES))
        p=self.ns['protocol_definition']()
        self.assertEqual(self.ns['protocol_hash'](),hashlib.sha256(json.dumps(p,sort_keys=True,separators=(',',':')).encode()).hexdigest())

    def test_protect_old_trees_aliases_and_outside(self):
        new=self.ns['_new_tree']
        for name in ('src','bin','tasks','check_old','tests/MHD_COMP_ISOTH','tests/SRMHD_COMP_ISOTH/runs/old'):
            p=self.root/name;p.mkdir(parents=True,exist_ok=True);(p/'keep').write_text('original')
            with self.assertRaises(ValueError):new(p/'replacement')
            self.assertEqual((p/'keep').read_text(),'original')
        with self.assertRaises(ValueError):new(self.root.parent/(self.root.name+'_outside'))
        alias=self.root/'alias';alias.symlink_to(self.root,target_is_directory=True)
        with self.assertRaises(ValueError):new(alias/'new')
        p=self.root/'tests/SRMHD_COMP_ISOTH/runs/new';self.assertEqual(new(p),p)

    def test_json_exclusive_finite_and_symlink_guards(self):
        write=self.ns['_json'];p=self.root/'result.json';write(p,dict(pass_=True))
        with self.assertRaises((ValueError,FileExistsError)):write(p,dict(pass_=False))
        bad=self.root/'bad.json'
        with self.assertRaises(ValueError):write(bad,dict(x=float('nan')))
        self.assertFalse(bad.exists());alias=self.root/'alias';alias.symlink_to(self.root,target_is_directory=True)
        with self.assertRaises(ValueError):write(alias/'bad.json',dict(x=1))

    def test_source_closure_follows_from_imports_and_constant_only_providers(self):
        # Extract the actual collector without importing NumPy or the workflow.
        stage=self.root/'tests/SRMHD_COMP_ISOTH/stages';stage.mkdir(parents=True)
        paths={'P':stage/'p.py','K':stage/'k.py','hidden_provider':stage/'hidden.py','constant_leaf':stage/'leaf.py'}
        bodies={'P':'# root module\n','K':'from hidden_provider import parse_failure\n',
                'hidden_provider':'from constant_leaf import LIMIT\n','constant_leaf':'LIMIT=1\n'}
        mods={}
        for name,path in paths.items():
            path.write_text(bodies[name]);m=ModuleType(name);m.__file__=str(path);mods[name]=m
        # Match the real failure: the provider leaf was already pinned, but
        # its transitive imports were never visited by the old collector.
        mods['P']._sources=lambda:{paths['hidden_provider'].relative_to(self.root).as_posix():hashlib.md5(paths['hidden_provider'].read_bytes()).hexdigest()}
        mods['P']._no_alias=self.p['_no_alias']
        # These from-import providers are intentionally absent as module-valued
        # attributes; the old collector missed their transitive imports.
        def parse_failure():pass
        mods['K'].parse_failure=parse_failure;mods['hidden_provider'].LIMIT=1
        (stage/'driven_n128_probe.py').write_text('# actual collector fixture\n')
        for name in ('test_driven_n128_probe.py','job-driven-n128-probe.sh'):(stage/name).write_text('fixture\n')
        function=next(n for n in self.tree.body if isinstance(n,ast.FunctionDef) and n.name=='source_hashes')
        # Native authority leaves are file reads only, not compiled or executed.
        for n in ast.walk(function):
            if isinstance(n,ast.Constant) and isinstance(n.value,str) and n.value.startswith('src/'):
                path=self.root/n.value;path.parent.mkdir(parents=True,exist_ok=True);path.write_text('native fixture\n')
        ns=dict(Path=Path,HERE=stage,__file__=str(stage/'driven_n128_probe.py'),P=mods['P'],K=mods['K'],
                ast=ast,types=SimpleNamespace(ModuleType=ModuleType),sys=SimpleNamespace(modules=mods),
                md5=lambda p:hashlib.md5(Path(p).read_bytes()).hexdigest())
        exec(compile(ast.Module(body=[function],type_ignores=[]),'<actual-source-collector>','exec'),ns)
        result=ns['source_hashes']()
        for path in paths.values():self.assertIn(path.relative_to(self.root).as_posix(),result)
        before=self.p['_no_alias'];self.assertIs(mods['P']._no_alias,before)

    def test_no_imported_global_rebinding_or_solver_submission(self):
        for n in ast.walk(self.tree):
            self.assertFalse(isinstance(n,(ast.Global,ast.Nonlocal)))
            if isinstance(n,ast.Attribute) and isinstance(n.ctx,(ast.Store,ast.Del)):
                self.assertFalse(isinstance(n.value,ast.Name) and n.value.id in ('P','K'))
            if isinstance(n,ast.Call) and isinstance(n.func,ast.Attribute) and isinstance(n.func.value,ast.Name):
                self.assertFalse(n.func.value.id in ('subprocess','os') and n.func.attr in ('run','Popen','system'))


class AnalyticTests(TempTests):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0,str(HERE));cls.Q=importlib.import_module('driven_n128_probe')
        cls.np=importlib.import_module('numpy')

    def test_controls_dt_bounds_namelist_and_same_pair(self):
        Q=self.Q;a,b=[Q.expected_case(n) for n in NAMES]
        self.assertEqual(a['dt'],a['T_A']/1664);self.assertEqual(a['nproc'],4);self.assertEqual(a['dims'],[2,2])
        self.assertEqual(a['forcing']['chi'],.01)
        self.assertEqual(a['forcing']['amplitude'],.01*(a['h']+a['B0']**2)/a['T_A'])
        self.assertLess(a['dt'],min(a['dt_adv'],a['dt_reg']))
        self.assertAlmostEqual(a['dt_adv'],.5/(3*128/(2*math.pi)),places=15)
        self.assertAlmostEqual(a['dt_reg'],2/(.5*(2*math.pi/128)*3*63**2),places=15)
        self.assertEqual(a['k_c'],42)
        x,y=copy.deepcopy(Q.namelist(a)),Q.namelist(b);x['time_parameters']['nstep']=200
        self.assertEqual(x,y)
        self.assertFalse(a['forcing']['fix_power']);self.assertFalse(a['forcing']['elsasser'])
        with self.assertRaises(ValueError):Q.expected_case('cold_N128_n201')

    def test_positive_rankmax_difference_is_marginal_cost(self):
        Q=self.Q;t=lambda value:dict(available=True,aggregation='rank_max',solve_s=value)
        r=Q.performance_pair(t(200.),t(500.))
        self.assertTrue(r['available']);self.assertEqual(r['seconds_per_step'],3.)
        self.assertEqual(r['added_steps'],100);self.assertEqual(r['core_h_per_step'],4*3/3600)
        self.assertNotEqual(r['seconds_per_step'],500/200)

    def test_nonpositive_missing_or_nonfinite_timers_unavailable(self):
        t=lambda value:dict(available=True,aggregation='rank_max',solve_s=value)
        for a,b in ((t(2.),t(2.)),(t(2.),t(1.)),(t(2.),t(float('nan'))),
                    (t(2.),t(float('inf'))),(t(True),t(3.)),({},t(3.)),
                    (dict(available=True,aggregation='rank_min',solve_s=2.),t(3.))):
            r=self.Q.performance_pair(a,b);self.assertFalse(r['available']);self.assertNotIn('seconds_per_step',r)

    def test_native_timer_unique_step_count_and_rank_max(self):
        Q=self.Q;text=Q.K.RANK_HEADER+'\n step (solve) 12.0 15.0 30 %\n # of steps advanced 100\n'
        self.assertEqual(Q.timer_check(text,100)['solve_s'],15.)
        for bad in (text+text,text.replace('advanced 100','advanced 200'),text.replace('15.0','NaN'),text.replace('12.0','16.0')):
            self.assertFalse(Q.timer_check(bad,100)['available'])

    def prefix_fixture(self):
        Q=self.Q;runs=[self.root/n for n in NAMES]
        for run in runs:
            (run/'ic').mkdir(parents=True);cj=Q.expected_case(run.name)
            (run/'case.json').write_text(json.dumps(cj))
            for name in Q.P.G.NAMES+('time',):(run/'ic'/ (name+'.dat')).write_bytes(b'fixed-IC-for-prefix-fixture\n')
            for name,width in (('conservation.dat',27),('budget.dat',27),('cfl.dat',7),('reg.dat',6)):
                count=cj['nstep']+(name=='conservation.dat')
                lines=[('# synthetic table, not a native solution\n').encode()]
                lines += [(' '.join(str(i*width+j) for j in range(width))+'\n').encode() for i in range(count)]
                (run/name).write_bytes(b''.join(lines))
        return runs

    def test_all_column_prefix_includes_short_terminal_row(self):
        Q=self.Q;short,long=self.prefix_fixture();r=Q.prefix_pair(short,long)
        self.assertTrue(r['pass_']);self.assertTrue(r['short_terminal_included'])
        for name in ('conservation.dat','budget.dat','cfl.dat','reg.dat'):
            p=short/name;before=p.read_bytes();lines=before.splitlines(keepends=True)
            # Change the final column of the short terminal numerical row only.
            row=lines[-1].split();row[-1]=b'999999';lines[-1]=b' '.join(row)+b'\n';p.write_bytes(b''.join(lines))
            with self.assertRaises(ValueError):Q.prefix_pair(short,long)
            p.write_bytes(before)
        p=short/'ic/time.dat';p.write_bytes(b'different clock\n')
        with self.assertRaises(ValueError):Q.prefix_pair(short,long)

    def test_sequential_clock_and_recovery_count_contract(self):
        Q=self.Q;np=self.np;dt=Q.expected_case(NAMES[0])['dt'];times=np.empty(201);times[0]=0.
        t=0.
        for i in range(1,201):t+=dt;times[i]=t
        self.assertLessEqual(float(np.max(np.abs(times-np.arange(201)*dt))),Q.CLOCK*dt)
        a=np.zeros((2,27));a[:,23]=1.;a[:,24]=1/(128**3);Q.counts(a,128**3)
        a[1,24]=.5/(128**3)
        with self.assertRaises(ValueError):Q.counts(a,128**3)


class InputTests(TempTests):
    @classmethod
    def setUpClass(cls):
        if CONTEXT is None:raise RuntimeError('actual generated N128 context required, no skips')
        sys.path.insert(0,str(HERE));cls.Q=importlib.import_module('driven_n128_probe')

    def test_actual_fresh_input_reference_and_no_regeneration(self):
        Q=self.Q;runs,manifest,pin=CONTEXT
        def forbidden(*args,**kwargs):raise AssertionError('verification must never regenerate/evolve initial arrays')
        with patch.object(Q.P.G6,'setup',forbidden),patch.object(Q.P.G6,'base_field',forbidden):
            d=Q.verify_inputs(runs,manifest,pin,fresh=True)
        self.assertEqual(len(d['input_snapshot']),26)
        files=[p for p in manifest.parent.rglob('*') if p.is_file()];self.assertEqual(len(files),7)
        self.assertEqual(d['protocol_sha256'],Q.protocol_hash())

    def test_changed_physical_metadata_or_external_pin_rejected(self):
        Q=self.Q;runs,manifest,pin=CONTEXT;run=runs/NAMES[0]
        cj=json.loads((run/'case.json').read_text())
        for key,value in (('dt',cj['dt']*2),('N',64),('nstep',200),('theta',1.)):
            bad=copy.deepcopy(cj);bad[key]=value
            with self.assertRaises(ValueError):Q.load_reference(run,bad,manifest,pin)
        with self.assertRaises(ValueError):Q.read_manifest(manifest,'0'*64)

    def test_actual_IC_NPY_shape_and_input_mutation_on_quarantine_copy(self):
        Q=self.Q;runs,manifest,pin=CONTEXT;run=runs/NAMES[0]
        cj=json.loads((run/'case.json').read_text());u=Q.load_reference(run,cj,manifest,pin)
        self.assertEqual(u.shape,(7,128,128,65));self.assertEqual(u.dtype.str,'<c16')
        clone=self.root/NAMES[0];shutil.copytree(run,clone)
        p=clone/'ic'/ (Q.P.G.NAMES[0]+'.dat')
        with p.open('r+b') as f:
            original=f.read(1);f.seek(0);f.write(bytes([original[0]^1]))
        with self.assertRaises(ValueError):Q.load_reference(clone,cj,manifest,pin)
        self.assertEqual(hashlib.md5((run/'ic'/p.name).read_bytes()).hexdigest(),cj['ic_md5'][p.name])

    def test_real_verifier_and_shared_runner_copy_dryrun(self):
        """Real copied verifier, then explicit MPI/checker stubs; no solver."""
        Q=self.Q;runs,manifest,pin=CONTEXT;d=Q.read_manifest(manifest,pin)
        copied=self.root/'workspace';copied.mkdir()
        copiedruns=copied/runs.relative_to(Q.ROOT);copiedref=copied/manifest.parent.relative_to(Q.ROOT)
        shutil.copytree(runs,copiedruns);shutil.copytree(manifest.parent,copiedref)
        original={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for directory in (runs,manifest.parent)
                  for p in directory.rglob('*') if p.is_file()}
        for rel,digest in d['sources'].items():
            src=Q.ROOT/rel;self.assertEqual(Q.md5(src),digest)
            original[str(src)]=hashlib.sha256(src.read_bytes()).hexdigest()
            dest=copied/rel;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(src,dest)
        binary=copied/Q.EXE;binary.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(Q.ROOT/Q.EXE,binary);binary.chmod(0o700)
        verifier=subprocess.run([sys.executable,'-I','-B',str(copied/HERE.relative_to(Q.ROOT)/'driven_n128_probe.py'),
             'verify','--runs',str(copiedruns),'--manifest',str(copiedref/'manifest.json'),'--sha256',pin,'--fresh'],
             cwd=copied,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=300)
        with (WORK/'copy_real_verifier.log').open('xb') as f:f.write(verifier.stdout)
        self.assertEqual(verifier.returncode,0,verifier.stdout.decode(errors='replace'))
        mpi=copied/'mpi-stub';mpi.write_text(r'''#!/bin/bash
set -euo pipefail
[[ " $* " == *" -n 4 "* && " $* " == *" --map-by core --bind-to core "* ]]
[ "${SINGLE_ATTEMPT:-}" = 1 ]; [[ "${JOB_DEADLINE:-}" =~ ^[0-9]+$ ]]
name=$(basename "$PWD");echo "$name" >> "$EVENT_TRACE"
mkdir -p restart
printf '# t\n1 1\n' > restart/time.dat
echo " # of steps advanced ${name##*_n}"
''');mpi.chmod(0o700)
        tripwire=copied/'qsub';tripwire.write_text('#!/bin/bash\necho forbidden >> "$QSUB_TRACE"\nexit 97\n');tripwire.chmod(0o700)
        checker=copied/'checker-stub';checker.write_text('#!/bin/bash\nexit 0\n');checker.chmod(0o700)
        import time
        env=dict(os.environ);env.update(DRYRUN='1',MPIRUN=str(mpi),DRYRUN_CHECKER=str(checker),
             EVENT_TRACE=str(copied/'events'),QSUB_TRACE=str(copied/'qsub.trace'),
             PATH=str(copied)+os.pathsep+env.get('PATH',''),RESOURCE='cpu_4',PAR='4',
             SINGLE_ATTEMPT='1',JOB_DEADLINE=str(int(time.time())+600))
        runner=copied/HERE.relative_to(Q.ROOT)/'job-tsubame-cpu.sh'
        for name in NAMES:
            env.update(CASES=str(copiedruns/name),CASEFILE=str(copiedruns/Q.CASEFILE),EXE=Q.EXE,BUDGET='9')
            result=subprocess.run(['bash',str(runner)],cwd=copied,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=60)
            self.assertEqual(result.returncode,0,result.stdout.decode(errors='replace'))
            self.assertEqual((copiedruns/name/'exit_status').read_text().strip(),'exit 0')
        self.assertEqual((copied/'events').read_text().splitlines(),list(NAMES));self.assertFalse((copied/'qsub.trace').exists())
        for path,digest in original.items():self.assertEqual(hashlib.sha256(Path(path).read_bytes()).hexdigest(),digest)
        with (WORK/'copy_dryrun_receipt.json').open('x') as f:json.dump(dict(pass_=True,real_copied_verifier=True,verifier_exit=verifier.returncode,verifier_log_sha256=hashlib.sha256(verifier.stdout).hexdigest(),runner='unchanged sharedrunner with explicit MPI stub',native_case_order=list(NAMES),original_bytes_unchanged=True,qsub_calls=0,solver_executions=0),f,indent=2)


def main(argv=None):
    global WORK,CONTEXT
    ap=argparse.ArgumentParser(description=__doc__)
    group=ap.add_mutually_exclusive_group(required=True)
    group.add_argument('--stdlib-only',action='store_true');group.add_argument('--analytic-only',action='store_true')
    group.add_argument('--inputs-only',action='store_true')
    ap.add_argument('--work-dir',type=Path,required=True);ap.add_argument('--report',type=Path,required=True)
    ap.add_argument('--runs',type=Path);ap.add_argument('--manifest',type=Path);ap.add_argument('--sha256')
    args=ap.parse_args(argv);WORK=args.work_dir.absolute()
    if any(p.is_symlink() for p in (WORK,*WORK.parents)):raise ValueError('aliased work directory')
    WORK.mkdir(parents=True,exist_ok=True)
    report=args.report.absolute()
    if report.exists() or any(p.is_symlink() for p in (report,*report.parents)) or not report.parent.is_dir():
        raise ValueError('new report file required')
    if args.inputs_only:
        if not all((args.runs,args.manifest,args.sha256)):raise ValueError('explicit actual context required')
        CONTEXT=(args.runs,args.manifest,args.sha256)
    before={n:hashlib.sha256((HERE/n).read_bytes()).hexdigest() for n in
            ('driven_n128_probe.py','test_driven_n128_probe.py','job-driven-n128-probe.sh')}
    cls=StdlibTests if args.stdlib_only else AnalyticTests if args.analytic_only else InputTests
    expected={StdlibTests:5,AnalyticTests:6,InputTests:4}[cls]
    result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(cls))
    unchanged=all(hashlib.sha256((HERE/n).read_bytes()).hexdigest()==h for n,h in before.items())
    record=dict(schema='srmhd-driven-n128-probe-tests-v1',phase='stdlib' if args.stdlib_only else 'analytic' if args.analytic_only else 'inputs',
                pass_=result.wasSuccessful() and result.testsRun==expected and not result.skipped and unchanged,
                tests=result.testsRun,expected_tests=expected,skips=len(result.skipped),errors=len(result.errors),failures=len(result.failures),
                source_sha256=before,sources_unchanged=unchanged,native_jobs=0,solver_executions=0)
    if args.inputs_only and (WORK/'copy_dryrun_receipt.json').is_file():record['copy_dryrun']=json.loads((WORK/'copy_dryrun_receipt.json').read_text())
    with report.open('x') as f:json.dump(record,f,indent=2,allow_nan=False);f.write('\n')
    return 0 if record['pass_'] else 1


if __name__=='__main__':raise SystemExit(main())
