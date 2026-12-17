#!/usr/bin/env python3
"""Stdlib safety fixtures and compute-only real-copy input checks."""
import argparse
import ast
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

HERE=Path(__file__).resolve().parent
SPEC=importlib.util.spec_from_file_location('monitor_bmean_validation',HERE/'monitor_bmean_validation.py')
V=importlib.util.module_from_spec(SPEC);SPEC.loader.exec_module(V)
ARGS=None


class TempTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(dir=ARGS.work_dir)
        self.addCleanup(self.temp.cleanup);self.root=Path(self.temp.name).resolve()


class StdlibTests(TempTests):
    def test_protocol_returns_independent_definition(self):
        a=V.protocol();a['case_order'].clear();self.assertEqual(V.protocol()['case_order'],list(V.NAMES))
        self.assertEqual(V.protocol()['old_input_manifest_sha256'],V.OLD_MANIFEST_SHA)
    def test_copied_context_keeps_explicit_original_root_and_pins(self):
        baseline=self.root/'original';baseline.mkdir()
        manifest=dict(original_root=str(baseline),old_input_manifest_sha256=V.OLD_MANIFEST_SHA,old_raw_manifest_sha256=V.OLD_RAW_SHA)
        self.assertEqual(V.baseline_root(manifest),baseline)
        with self.assertRaises(ValueError):V.baseline_root(dict(manifest,old_raw_manifest_sha256='0'*64))
    def test_old_new_diagnostic_differences_are_reported_without_new_gate(self):
        old=[b'0.0 1.0 2.0\n'];new=[b'0.0 1.0 2.0000000000000004\n']
        result=V.diagnostic_difference(old,new,'budget.dat')
        self.assertEqual(result['classification'],'reported_only');self.assertNotIn('pass_',result)
        self.assertEqual(result['per_column'][2]['changed_tokens'],1)
        self.assertGreater(result['per_column'][2]['max_abs_difference'],0)
        with self.assertRaises(ValueError):V.diagnostic_difference(old,[],'budget.dat')
    def test_required_paths_reject_traversal_and_alias(self):
        path=self.root/'data';path.write_bytes(b'fixture')
        alias=self.root/'alias';alias.symlink_to(path)
        with self.assertRaises(ValueError):V.safe(self.root,'../data')
        with self.assertRaises(ValueError):V.safe(self.root,'alias')
        with self.assertRaises(ValueError):V.safe(self.root,'/data')
    def test_external_source_authority_and_tamper(self):
        sources={}
        for i in range(327):
            path=self.root/('source%d'%i);path.write_text('source fixture\n');sources[path.name]=V.digest(path)
        authority=self.root/'sources.json';authority.write_text(json.dumps(sources));pin=V.digest(authority)
        self.assertEqual(V.verify_sources(authority,pin,self.root),sources)
        with self.assertRaises(ValueError):V.verify_sources(authority,'0'*64,self.root)
        (self.root/'source7').write_bytes(b'changed')
        with self.assertRaises(ValueError):V.verify_sources(authority,pin,self.root)
    def test_new_binary_binding_rejects_legacy_name_and_false_build(self):
        directory=self.root/'bin';directory.mkdir();path=directory/'calliope_srmhd_bmean_123456789abc';path.write_bytes(b'executable fixture');path.chmod(0o700)
        desc=dict(path=str(path.relative_to(self.root)),sha256=V.digest(path),md5=V.digest(path,'md5'))
        self.assertEqual(V.binary_info(dict(pass_=True,source_files=327,binary=desc),self.root),desc)
        with self.assertRaises(ValueError):V.binary_info(dict(pass_=False,source_files=327,binary=desc),self.root)
        legacy=directory/'calliope_srmhd_driven_8dae206';legacy.write_bytes(path.read_bytes());legacy.chmod(0o700)
        with self.assertRaises(ValueError):V.binary_info(dict(pass_=True,source_files=327,binary=dict(desc,path=str(legacy.relative_to(self.root)))),self.root)
    def test_compute_guard_rejects_before_scientific_import(self):
        with patch.dict(os.environ,{},clear=True):
            with self.assertRaises(ValueError):V.guard()
        tree=ast.parse(Path(__file__).read_text());function=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='main')
        namespace=dict(argparse=argparse,V=V,Path=Path)
        exec(compile(ast.Module(body=[function],type_ignores=[]),'<actual-input-test-main>','exec'),namespace)
        work=self.root/'unallocated';report=self.root/'unallocated.json'
        with patch.dict(os.environ,{},clear=True),patch.object(sys,'argv',['tests','--inputs-only','--work-dir',str(work),'--report',str(report)]):
            with self.assertRaises(ValueError):namespace['main']()
        self.assertFalse(work.exists());self.assertFalse(report.exists())
    def test_no_old_global_patch_or_fixed_binary_workflow(self):
        tree=ast.parse((HERE/'monitor_bmean_validation.py').read_text())
        for node in tree.body:
            if isinstance(node,(ast.Import,ast.ImportFrom)):
                names=[a.name for a in node.names] if isinstance(node,ast.Import) else [node.module]
                self.assertNotIn('numpy',names)
        forbidden={'generate','load_reference','read_manifest','verify_inputs','check_run','analyze'}
        for node in ast.walk(tree):
            self.assertFalse(isinstance(node,(ast.Global,ast.Nonlocal)))
            if isinstance(node,(ast.Assign,ast.AnnAssign,ast.AugAssign)):
                for target in node.targets if isinstance(node,ast.Assign) else [node.target]:
                    self.assertFalse(isinstance(target,ast.Attribute) and isinstance(target.value,ast.Name) and target.value.id in ('P','K','W'))
            if isinstance(node,ast.Call) and isinstance(node.func,ast.Attribute) and isinstance(node.func.value,ast.Name) and node.func.value.id=='W':
                self.assertNotIn(node.func.attr,forbidden)


class InputTests(TempTests):
    """The fixed real context must exist; no skipped or synthetic success."""
    def copy_context(self):
        V.guard()
        V.verify_inputs(ARGS.manifest,ARGS.sha256,ARGS.source_manifest,ARGS.source_sha256,fresh=True)
        sources=V.pinned(ARGS.source_manifest,ARGS.source_sha256)
        manifest=V.pinned(ARGS.manifest,ARGS.sha256);copy=self.root/'copy';copy.mkdir()
        # All relative input paths are resolved beneath the actual RUNS tree.
        names=set(sources)|{str((V.RUNS/n).relative_to(V.ROOT)) for n in manifest['input_snapshot']}
        names|={str(V.REF.relative_to(V.ROOT))+'/'+n for n in ('manifest.json',manifest['reference']['filename'])}
        names|={manifest['build_receipt'],manifest['binary']['path'],'audit/source_sha256.json'}
        for name in sorted(names):
            src=V.safe(V.ROOT,name);dest=copy/name;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(src,dest);dest.chmod(src.stat().st_mode&0o777)
        return copy,manifest
    def verify_copy(self,copy):
        relative=str(V.REF.relative_to(V.ROOT))+'/manifest.json'
        cmd=[sys.executable,'-I','-B',str(copy/'tests/SRMHD_COMP_ISOTH/stages/monitor_bmean_validation.py'),'verify','--fresh',
             '--manifest',str(copy/relative),'--sha256',ARGS.sha256,'--source-manifest',str(copy/'audit/source_sha256.json'),'--source-sha256',ARGS.source_sha256]
        return subprocess.run(cmd,cwd=copy,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=60)
    def test_real_copied_verifier_and_tamper_rejection(self):
        copy,manifest=self.copy_context();r=self.verify_copy(copy)
        self.assertEqual(r.returncode,0,r.stdout.decode(errors='replace'))
        path=copy/V.RUNS.relative_to(V.ROOT)/V.NAMES[0]/'exe';path.write_text(path.read_text()+'tamper\n')
        r=self.verify_copy(copy);self.assertNotEqual(r.returncode,0)
    def test_shared_runner_copy_dryrun_no_solver_or_submission(self):
        copy,manifest=self.copy_context();r=self.verify_copy(copy)
        self.assertEqual(r.returncode,0,r.stdout.decode(errors='replace'))
        events=self.root/'events.jsonl';trap=self.root/'qsub_called';helpers=self.root/'helpers';helpers.mkdir()
        mpi=helpers/'mpirun_stub'
        mpi.write_text('#!'+sys.executable+'\nfrom pathlib import Path\nimport json,sys\nwith Path('+repr(str(events))+').open("a") as f:f.write(json.dumps(dict(case=Path.cwd().name,args=sys.argv[1:]))+"\\n")\n')
        mpi.chmod(0o700)
        qsub=helpers/'qsub';qsub.write_text('#!/bin/sh\ntouch '+str(trap)+'\nexit 99\n');qsub.chmod(0o700)
        env=dict(os.environ);env.update(DRYRUN='1',MPIRUN=str(mpi),CASEFILE=str(copy/V.RUNS.relative_to(V.ROOT)/V.CASEFILE),
            EXE=manifest['binary']['path'],PAR='4',BUDGET='27',RESOURCE='cpu_4',SINGLE_ATTEMPT='1',PATH=str(helpers)+os.pathsep+env.get('PATH',''))
        r=subprocess.run(['bash','tests/SRMHD_COMP_ISOTH/stages/job-tsubame-cpu.sh'],cwd=copy,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=60)
        self.assertEqual(r.returncode,0,r.stdout.decode(errors='replace'));self.assertFalse(trap.exists())
        rows=[json.loads(x) for x in events.read_text().splitlines()]
        self.assertEqual([r['case'] for r in rows],list(V.NAMES))
        for row in rows:
            self.assertIn('--bind-to',row['args']);self.assertIn('core',row['args']);self.assertIn('4',row['args'])


def main():
    global ARGS
    ap=argparse.ArgumentParser(description=__doc__);group=ap.add_mutually_exclusive_group(required=True)
    group.add_argument('--stdlib-only',action='store_true');group.add_argument('--inputs-only',action='store_true')
    ap.add_argument('--work-dir',type=Path,required=True);ap.add_argument('--report',type=Path,required=True)
    ap.add_argument('--manifest',type=Path);ap.add_argument('--sha256');ap.add_argument('--source-manifest',type=Path);ap.add_argument('--source-sha256')
    ARGS=ap.parse_args()
    if ARGS.inputs_only:V.guard();V.need(all(getattr(ARGS,k) for k in ('manifest','sha256','source_manifest','source_sha256')),'real fixed context required')
    V.plain(ARGS.work_dir,file=False);V.need(not ARGS.work_dir.exists(),'new work dir required');ARGS.work_dir.mkdir(parents=True)
    before={str(p):V.digest(p) for p in (HERE/'monitor_bmean_validation.py',HERE/'test_monitor_bmean_validation.py',HERE/'job-monitor-bmean.sh')}
    real_before={}
    if ARGS.inputs_only:
        manifest=V.pinned(ARGS.manifest,ARGS.sha256)
        paths=[V.safe(V.RUNS,n) for n in manifest['input_snapshot']]
        paths += [ARGS.manifest,ARGS.source_manifest,V.safe(V.REF,manifest['reference']['filename']),
                  V.safe(V.ROOT,manifest['build_receipt']),V.safe(V.ROOT,manifest['binary']['path'])]
        real_before={str(p):V.digest(p) for p in paths}
    cls=StdlibTests if ARGS.stdlib_only else InputTests;expected=8 if ARGS.stdlib_only else 2
    result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(cls))
    unchanged=all(V.digest(Path(p))==h for p,h in {**before,**real_before}.items())
    passed=result.wasSuccessful() and result.testsRun==expected and not result.skipped and unchanged
    V.write(ARGS.report,dict(schema='srmhd-monitor-bmean-tests-v1',phase='stdlib' if ARGS.stdlib_only else 'inputs',pass_=passed,
        tests=result.testsRun,expected_tests=expected,errors=len(result.errors),failures=len(result.failures),skips=len(result.skipped),sources_unchanged=unchanged,
        real_copy_verifier=bool(ARGS.inputs_only and passed),copy_sharedrunner_stub=bool(ARGS.inputs_only and passed),native_solver_runs=0,qsub_calls=0))
    raise SystemExit(0 if passed else 1)


if __name__=='__main__':main()
