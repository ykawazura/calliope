#!/usr/bin/env python3
"""Metadata and rejection regressions; no model, FFT or primitive calculations."""
import argparse
import ast
import copy
import hashlib
import importlib.abc
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest

HERE = Path(__file__).resolve().parent
class ScienceTripwire(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        if fullname.split('.')[0] in {'numpy', 'scipy', 'matplotlib', 'gen_ic', 'srmhd_rhs3d', 'srmhd_case', 'srmhd_reg'}:
            raise AssertionError('scientific import during metadata suite: '+fullname)
        return None
sys.meta_path.insert(0, ScienceTripwire())
loader = importlib.util.spec_from_file_location('_partition_under_test', HERE/'density_if_partition_probe.py')
P = importlib.util.module_from_spec(loader)
loader.loader.exec_module(P)

class MetadataTests(unittest.TestCase):
    def test_frozen_scope(self):
        s=P.read_spec();d=s['selected_design'];r=d['resource']
        self.assertEqual(s['previous_runtime_source_count'],372)
        self.assertEqual(s['runtime_source_count'],376)
        self.assertEqual(len(s['previous_runtime_sources']),372)
        self.assertEqual(len(s['new_exact_paths']),4)
        self.assertFalse(set(s['new_exact_paths']) & set(s['previous_runtime_sources']))
        self.assertEqual(d['alphas'],[1,.5,0])
        self.assertEqual((r['native_programs'],r['native_advanced_steps'],r['component_rhs_budget_evaluations'],r['nondefault_advanced_steps']),(5,128,12,0))
        self.assertEqual((r['h_rt_s'],r['workflow_s'],r['build_cap_s'],r['compat_cap_s'],r['probe_cap_s']),(600,540,120,60,30))
        self.assertEqual((r['build_admission_required_s'],r['final_tail_s'],r['nonlast_tail_s']),(500,200,80))
        self.assertEqual([x['name'] for x in d['fixtures']],['uniform','real_nyquist','raw_projection','mature'])
        self.assertEqual(d['fixtures'][2]['imag_lnD_nyquist_add'],.001)
        self.assertFalse(d['production_source_edits'])
        self.assertFalse(s['production_adoption'])
        self.assertEqual(s['scientific_verdict'],'not_assessed')
    def source_fixture(self):
        root=HERE.parents[2]
        names=P.read_spec()['selected_design']['source_transform_paths']
        return {**{n:(root/n).read_bytes() for n in names},'untouched/source.txt':b'opaque unchanged source\n'}
    def test_exact_transform_scope_and_no_mutation(self):
        before=self.source_fixture();snapshot=copy.deepcopy(before);after=P.transform_sources(before)
        self.assertEqual(before,snapshot)
        self.assertEqual(set(before),set(after))
        self.assertEqual({n for n in before if before[n]!=after[n]},set(P.read_spec()['selected_design']['source_transform_paths']))
        self.assertEqual(after['untouched/source.txt'],before['untouched/source.txt'])
        self.assertEqual(after,P.transform_sources(before))
    def test_source_tamper_refused(self):
        for name in P.read_spec()['selected_design']['source_transform_paths']:
            before=self.source_fixture();before[name]+=b'! unreviewed source\n'
            with self.assertRaises((ValueError,AssertionError)):P.transform_sources(before)
    def test_missing_source_refused(self):
        for name in P.read_spec()['selected_design']['source_transform_paths']:
            before=self.source_fixture();del before[name]
            with self.assertRaises((ValueError,KeyError,AssertionError)):P.transform_sources(before)
    def test_already_transformed_refused(self):
        transformed=P.transform_sources(self.source_fixture())
        with self.assertRaises((ValueError,AssertionError)):P.transform_sources(transformed)
    def test_compiled_and_replay_authorities_distinct(self):
        s=P.read_spec();c=s['compiled_authority'];b=c['binary']
        self.assertEqual(c['source_count'],332)
        self.assertEqual(c['source_manifest_sha256'],b['compiled_source_sha256'])
        self.assertEqual(len(s['compatibility']['descriptors']),11)
        self.assertEqual(set(s['compatibility']['descriptors']),{'restart/'+n for n in s['fields']}|{'budget.dat','cfl.dat','conservation.dat'})
        self.assertNotEqual(c['root'],s['remote_root'])
        for f in s['fixture_authorities'].values():
            self.assertEqual(set(f['ic_descriptors']),set(s['fields']))
            self.assertNotEqual(f['root'],s['remote_root'])
        self.assertEqual(s['compatibility']['ic_descriptors'],s['fixture_authorities']['mature']['ic_descriptors'])
    def test_metadata_json_rejections(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder).resolve()/'record.json'
            for bad in ['{"a":1,"a":2}','{"a":NaN}','{"a":1e999}']:
                p.write_text(bad)
                with self.assertRaises(ValueError):P._dipp_read(p)
            p.write_text('{"a":1}')
            pin=P._dipp_desc(p)['sha256'];self.assertEqual(P._dipp_read(p,pin),{'a':1})
            p.write_text('{"a":2}')
            with self.assertRaises(ValueError):P._dipp_read(p,pin)
            alias=Path(folder)/'alias';alias.symlink_to(p)
            with self.assertRaises(ValueError):P._dipp_desc(alias)
    def test_exclusive_records_preserve_failure(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder).resolve()/'record.json';P._dipp_write(p,{'pass_':False})
            with self.assertRaises(FileExistsError):P._dipp_write(p,{'pass_':True})
            self.assertFalse(P._dipp_read(p)['pass_'])
    def test_relative_paths_refused(self):
        for n in ['', '.', '../a','/absolute','a/../b','a\\b','a//b']:
            with self.assertRaises((ValueError,TypeError)):P._dipp_rel(n)
    def test_real_allocation_refused(self):
        # This machine is outside the fixed compute root; no child or donor I/O.
        with self.assertRaises(ValueError):P._dipp_guard(P.read_spec())
    def test_inventory_cap_and_alias(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder).resolve();(root/'a').write_bytes(b'123')
            cap=dict(hard_file_count=1,hard_payload_bytes=3)
            self.assertEqual(P._dipp_inventory(root,cap),{'files':1,'bytes':3})
            with self.assertRaises(ValueError):P._dipp_inventory(root,dict(hard_file_count=1,hard_payload_bytes=2))
            (root/'b').write_text('x')
            with self.assertRaises(ValueError):P._dipp_inventory(root,cap)
    def synthetic_native_proof(self,enum):
        # Scalar parser fixture, never an MHD oracle or a model calculation.
        f=P.read_spec()['selected_design']['fixtures'][enum-1];n=f['N']
        rows=['# density_if_partition_probe_v1','META %d %d 4 64 15 %s'%(enum,n,sys.float_info.epsilon)]
        dre=f['real_lnD_nyquist_add'];di=f['imag_lnD_nyquist_add']
        rows.append('INJECTION %d 1 1 1 1 0 0 %s %s %s %s'%(n//2+1,dre,di,dre,di))
        counts={1:n*n*(n//2+1),2:1,3:n*n*(n//2+1)-(n-1)*(n-1)*(n//2-1),4:1}
        for a in [1.,.5,0.]:
            for g in range(1,5):
                for field in range(1,8):
                    for part in range(1,3):
                        idx=(n//2+1,1,1) if g==4 else (1,1,1)
                        rows.append('RAW %s %d %d %d 0 0 0 0 %d %d %d %d 0'%(a,g,field,part,counts[g],*idx))
            res=(1-a)*di;allow=64*sys.float_info.epsilon;neg=int(abs(res)>allow)
            rows.append('NAIVE %s %s 1 %s %s 1 0 %s %d'%(a,res,allow,abs(res)/allow,-di,neg))
            rows.append('STATE %s 0 0 .001 0'%a)
            rows.append('CAPTURE '+' '.join(map(str,[a]+[0]*17+[1,1,1])))
            rows.append('SCRATCH %s 0 0 0 0'%a)
            for metric in range(1,5):rows.append('RATE %s %d 0 0 1e-11 0 0 0'%(a,metric))
            rows.append('END_ALPHA %s 0 0 0 0 %d'%(a,neg))
        rows.append('COMPONENT_COMPLETE %d 3 0'%enum)
        return f,rows
    def test_complete_scalar_contract_all_fixtures(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder).resolve()/'proof.txt'
            for enum in range(1,5):
                f,rows=self.synthetic_native_proof(enum);p.write_text('\n'.join(rows)+'\n')
                proof=P._dipp_parse_probe(p,enum,f)
                self.assertTrue(proof['pass_'],proof)
                self.assertEqual(proof['accepted_steps'],0)
    def test_malformed_scalar_contract_refused(self):
        f,rows=self.synthetic_native_proof(3)
        bad_cases=[rows[:-1],rows+['EXTRA'],rows[:3]+rows[4:],rows[:3]+[rows[3]]+rows[3:]]
        edits=[('META',5,'32'),('RAW',8,'1'),('RAW',9,'1'),('RAW',5,'1'),
               ('NAIVE',9,'0'),('STATE',2,'1'),('SCRATCH',5,'1'),('RATE',5,'1'),
               ('RATE',3,'1'),('END_ALPHA',2,'1'),('COMPONENT_COMPLETE',3,'1')]
        for tag,col,value in edits:
            altered=list(rows)
            for i,line in enumerate(altered):
                if line.startswith(tag+' '):
                    if tag=='NAIVE' and line.split()[1]=='1.0':continue
                    tokens=line.split();tokens[col]=value;altered[i]=' '.join(tokens);break
            bad_cases.append(altered)
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder).resolve()/'proof.txt'
            for bad in bad_cases:
                p.write_text('\n'.join(bad)+'\n')
                self.assertFalse(P._dipp_parse_probe(p,3,f)['pass_'])

    def test_python39_syntax(self):
        for name in ['density_if_partition_probe.py','test_density_if_partition_probe.py']:
            ast.parse((HERE/name).read_text(),feature_version=(3,9))
    def test_only_stdlib_top_level_imports(self):
        tree=ast.parse((HERE/'density_if_partition_probe.py').read_text())
        allowed={'argparse','collections','copy','hashlib','importlib','json','math','os','pathlib','platform','re','shlex','shutil','signal','subprocess','sys','time','typing','decimal'}
        for n in ast.walk(tree):
            if isinstance(n,ast.Import):
                self.assertTrue(all(a.name.split('.')[0] in allowed for a in n.names))
            if isinstance(n,ast.ImportFrom):self.assertIn(n.module.split('.')[0],allowed)

def main(argv=None):
    parser=argparse.ArgumentParser();parser.add_argument('--report',type=Path)
    args=parser.parse_args(argv)
    result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(MetadataTests))
    summary=dict(schema='srmhd-if-partition-metadata-tests-v1',tests=result.testsRun,errors=len(result.errors),failures=len(result.failures),skips=len(result.skipped),pass_=result.wasSuccessful() and not result.skipped,scientific_imports=0)
    if args.report:
        with args.report.open('x') as f:json.dump(summary,f,indent=2);f.write('\n')
    return 0 if summary['pass_'] else 1
if __name__=='__main__':raise SystemExit(main())
