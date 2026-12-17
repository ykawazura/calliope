#!/usr/bin/env python3
"""Test stage-stat parsing and the isolated NP4 compatibility experiment.

Execute on TSUBAME only. No solver or job is run. Fixtures use the actual
XY128 and XYZ16 generated ICs plus fabricated finite numerical outputs.
Only binary_digest is mocked; IC, namelist, static physics, path/order,
output-shape, completion, count and byte-comparison gates run normally.
"""
import json
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import check_reg_stage_stats as A  # noqa: E402

CANDIDATE='bin/calliope_srmhd_stats_test'
CANDIDATE_MD5='1234567890abcdef1234567890abcdef'


def digest(path):
    return A.REF_MD5 if path==A.REF_EXE else (CANDIDATE_MD5 if path==CANDIDATE else None)


def row(mode='T',calls=30,active=0,invalid=0,ratio=0.):
    return (' '+A.MARKER+' reg_on=%s calls=%s active_calls=%s invalid_calls=%s max_nu_ratio= %.17E'
            %(mode,calls,active,invalid,ratio))


def fake_outputs(run):
    cj=json.loads((run/'case.json').read_text())
    ini,dt=cj['initial'],cj['dt']
    cons=np.tile(ini['initial_cons'],(A.NSTEPS+1,1))
    cons[:,0],cons[:,1]=np.arange(A.NSTEPS+1)*dt,dt
    cfl=np.zeros((A.NSTEPS,7))
    cfl[:,0],cfl[:,1],cfl[:,2]=np.arange(A.NSTEPS)*dt,dt,cj['dt_adv']
    cfl[:,3],cfl[:,4],cfl[:,5],cfl[:,6]=ini['W_max'],ini['v_max'],3.,2.
    bgt=np.zeros((A.NSTEPS,22 if cj['reg_on'] else 20))
    bgt[:,0],bgt[:,1]=np.arange(A.NSTEPS)*dt,dt
    tables={'conservation.dat':cons,'cfl.dat':cfl,'budget.dat':bgt}
    if cj['reg_on']:
        reg=np.zeros((A.NSTEPS,6))
        reg[:,0],reg[:,1],reg[:,2]=np.arange(A.NSTEPS)*dt,dt,cj['dt_reg']
        reg[:,3],reg[:,4]=ini['initial_nu_ratio'],ini['initial_frac']
        tables['reg.dat']=reg
    for name,a in tables.items():
        np.savetxt(run/name,a,fmt='%.17e',header='fabricated compatible output')
    g=A.G.Grid(*cj['grid'])
    lk,sk,bk,_=A.G.read_restart(str(run/'ic'),g)
    A.G.write_restart(str(run/'restart'),g,lk,sk,bk,tt=cj['t_end'],tsc=cj['t_end'])
    text=' # of steps advanced 10\n'
    if cj['flag'] is True:
        active=cj['reg_on'] and cj['initial_branch']=='active'
        text+=row('T' if cj['reg_on'] else 'F',30 if cj['reg_on'] else 0,
                  30 if active else 0,0,1.0 if active else 0.)+'\n'
    (run/'calliope.out.std').write_text(text)
    shutil.copyfile(run/'calliope.in',run/'calliope_run.in')
    (run/'exit_status').write_text('exit 0\n')


class ParserTests(unittest.TestCase):
    def test_exact_counts_without_float_conversion(self):
        r=A.parse_stage_stats(row(calls=2**53+17,active=2**53+16,ratio=.75))
        self.assertEqual(r['calls'],2**53+17)
        self.assertEqual(r['active_calls'],2**53+16)
        self.assertEqual(A.parse_stage_stats(row(calls=A.INT64_MAX))['calls'],A.INT64_MAX)
        self.assertEqual(A.parse_stage_stats(row('F',0))['reg_on'],False)

    def test_missing_duplicate_and_schema_errors(self):
        invalid=['',row()+'\n'+row(),row().replace('calls=30','calls=-1'),
                 row().replace('calls=30','calls=30.0'),row().replace('reg_on=T','reg_on=.true.'),
                 row().replace('active_calls=0','active_calls=31'),
                 row().replace('invalid_calls=0','invalid_calls=31'),
                 row(calls=A.INT64_MAX+1),row().replace('max_nu_ratio=', 'unrecognized='),
                 row().replace(' calls=30',' active_calls=0 calls=30'),
                 row().replace('calls=30','calls=030'),row()+' extra',
                 row().replace('SRMHD_COMP_ISOTH','MHD_COMP_ISOTH')]
        for text in invalid:
            with self.assertRaises(ValueError,msg=text):
                A.parse_stage_stats(text)

    def test_nonfinite_negative_and_fortran_exponents(self):
        self.assertEqual(A.parse_stage_stats(row(ratio=.25).replace('E','D'))['max_nu_ratio'],.25)
        for value in ('NaN','Inf','Infinity','1e999','-1.0'):
            text=row().split('max_nu_ratio=')[0]+'max_nu_ratio= '+value
            with self.assertRaises(ValueError,msg=value):
                A.parse_stage_stats(text)

    def test_semantic_profiles_and_invalid_count(self):
        for profile in A.PROFILES:
            cj=A.expected_case(profile,'on',CANDIDATE,CANDIDATE_MD5)
            active=cj['reg_on'] and cj['initial_branch']=='active'
            text=row('T' if cj['reg_on'] else 'F',30 if cj['reg_on'] else 0,
                     30 if active else 0,0,.5 if active else 0.)
            self.assertTrue(A.stats_check(text,cj)['pass_'])
            self.assertFalse(A.stats_check('',cj)['pass_'])
            self.assertFalse(A.stats_check(text+'\n'+text,cj)['pass_'])
        quiet=A.expected_case('xy_quiet','on',CANDIDATE,CANDIDATE_MD5)
        for text in (row(calls=29),row(invalid=1),row(active=1),row(ratio=.1),row('F')):
            self.assertFalse(A.stats_check(text,quiet)['pass_'])
        active=A.expected_case('xy_active','on',CANDIDATE,CANDIDATE_MD5)
        for text in (row(active=30,ratio=0),row(active=29,ratio=.5),row(active=30,ratio=1.01)):
            self.assertFalse(A.stats_check(text,active)['pass_'])
        off=A.expected_case('xy_regoff','on',CANDIDATE,CANDIDATE_MD5)
        self.assertFalse(A.stats_check(row('F',1),off)['pass_'])
        for variant in ('ref','missing','off'):
            cj=A.expected_case('xy_quiet',variant,CANDIDATE,CANDIDATE_MD5)
            self.assertTrue(A.stats_check('',cj)['pass_'])
            self.assertFalse(A.stats_check(row(),cj)['pass_'])


class NativeFixtureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.base_tmp=tempfile.TemporaryDirectory(prefix='regstats_base_')
        cls.base=Path(cls.base_tmp.name)/'cases'
        with patch.object(A,'binary_digest',side_effect=digest):
            gates,paths=A.generate(cls.base,CANDIDATE,CANDIDATE_MD5)
        if gates['pass_'] is not True:
            raise AssertionError(gates)
        for p in paths:
            fake_outputs(p)

    @classmethod
    def tearDownClass(cls):
        cls.base_tmp.cleanup()

    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(prefix='regstats_check_')
        self.root=Path(self.tmp.name)/'cases'
        shutil.copytree(self.base,self.root)
        names=[p+'_'+v for p in A.PROFILES for v in A.VARIANTS]
        (self.root/'cases_reg_stage_stats.txt').write_text(''.join(str(self.root/n)+'\n' for n in names))
        self.run=self.root/'xy_quiet_on'
        self.mock=patch.object(A,'binary_digest',side_effect=digest)
        self.mock.start()

    def tearDown(self):
        self.mock.stop()
        self.tmp.cleanup()

    def metadata(self,fn,run=None):
        run=self.run if run is None else run
        p=run/'case.json'
        cj=json.loads(p.read_text())
        fn(cj)
        p.write_text(json.dumps(cj))

    def check(self):
        return A.check_run(self.run)

    def native_mean_shift(self):
        """The observed quiet difference is eight total iterations / 32768 cells.
        Apply the same change to all four variants, preserving their numerical
        equality while challenging equality against the numpy recovery count.
        """
        for variant in A.VARIANTS:
            path=self.root/('xy_quiet_'+variant)/'conservation.dat'
            a=np.atleast_2d(np.loadtxt(path))
            a[0,24]-=8/(128*128*2)
            np.savetxt(path,a,fmt='%.17e',header='fabricated compatible output')

    def preserve_legacy(self):
        result=A.analyze(self.root)
        path=A.write_summary(result,self.root)
        return result,path.read_bytes()

    def table_change(self,name,fn):
        p=self.run/name
        a=np.atleast_2d(np.loadtxt(p))
        out=fn(a)
        np.savetxt(p,a if out is None else out,fmt='%.17e',header='fabricated compatible output')

    def test_full_matrix_and_variant_bytes(self):
        r=A.analyze(self.root)
        self.assertTrue(r['pass_'],r['notes'])
        self.assertEqual(len(r['cases']),16)
        self.assertEqual(len(r['profiles']),4)
        self.assertTrue(all(c['input']['initial']['pass_'] for c in r['cases']))
        quiet=json.loads((self.root/'xy_quiet_ref/case.json').read_text())
        off=json.loads((self.root/'xy_regoff_ref/case.json').read_text())
        self.assertEqual(quiet['ic_md5'],off['ic_md5'])
        xyz=json.loads((self.root/'xyz_active_on/case.json').read_text())
        self.assertEqual(xyz['grid'],[16,16,16])
        self.assertGreater(xyz['initial']['initial_nu_ratio'],0)

    def test_generated_namelist_omits_new_keyword_from_old_binary(self):
        for profile in A.PROFILES:
            for variant in A.VARIANTS:
                p=self.root/(profile+'_'+variant)/'calliope.in'
                nml=A.U.parse_namelist(p.read_text())
                exists='reg_stage_stats' in nml['reg_parameters']
                self.assertEqual(exists,variant in ('off','on'))
                if exists:
                    self.assertEqual(nml['reg_parameters']['reg_stage_stats'],variant=='on')

    def test_input_hash_and_canonical_tiny_nonzero(self):
        p=self.run/'calliope.in'
        p.write_text(p.read_text().replace('  nu = 0.0d0','  nu = 1.0d-15',1))
        self.metadata(lambda cj:cj.update(calliope_in_md5=A.O.md5(p)))
        self.assertFalse(self.check()['pass_'])

    def test_executed_input_only_wall_limit_may_change(self):
        p=self.run/'calliope_run.in'
        lines=p.read_text().splitlines()
        lines=['  max_wall_time = 0.01d0' if 'max_wall_time' in s else s for s in lines]
        p.write_text('\n'.join(lines)+'\n')
        self.assertTrue(self.check()['pass_'])
        p.write_text(p.read_text().replace('  reg_stage_stats = T','  reg_stage_stats = F'))
        self.assertFalse(self.check()['pass_'])

    def test_metadata_binary_path_md5_and_ranks(self):
        for name,bad in (('nproc','16'),('exe',A.REF_EXE)):
            p=self.run/name
            old=p.read_text()
            p.write_text(bad)
            self.assertFalse(self.check()['pass_'])
            p.write_text(old)
        with patch.object(A,'binary_digest',return_value='0'*32):
            self.assertFalse(self.check()['pass_'])
        self.metadata(lambda cj:cj.update(dt=cj['dt']*(1+1e-9)))
        self.assertFalse(self.check()['pass_'])

    def test_ic_corruption_even_after_metadata_hash_update(self):
        p=self.run/'ic/sx.dat'
        data=np.fromfile(p,dtype=np.complex128)
        data[1]+=1e-5
        data.tofile(p)
        self.metadata(lambda cj:cj.update(ic_md5=A.O.hashes(self.run/'ic')))
        self.assertFalse(self.check()['pass_'])

    def test_bad_ic_time_and_file_set(self):
        p=self.run/'ic/time.dat'
        old=p.read_text()
        p.write_text(old.splitlines()[0]+'\n0 1\n')
        self.metadata(lambda cj:cj.update(ic_md5=A.O.hashes(self.run/'ic')))
        self.assertFalse(self.check()['pass_'])
        p.write_text(old)
        self.metadata(lambda cj:cj.update(ic_md5=A.O.hashes(self.run/'ic')))
        (self.run/'ic/extra').write_text('extra')
        self.assertFalse(self.check()['pass_'])

    def test_count_row_absence_duplicate_and_wrong_calls(self):
        p=self.run/'calliope.out.std'
        old=p.read_text()
        for text in (' # of steps advanced 10\n',old+row(),old.replace('calls=30','calls=29',1),
                     old.replace('invalid_calls=0','invalid_calls=1')):
            p.write_text(text)
            self.assertFalse(self.check()['pass_'])
        p.write_text(old)
        other=self.root/'xy_quiet_off/calliope.out.std'
        other.write_text(other.read_text()+row()+'\n')
        self.assertFalse(A.check_run(other.parent)['pass_'])

    def test_normal_completion_only(self):
        p=self.run/'exit_status'
        p.write_text('incomplete')
        self.assertFalse(self.check()['pass_'])
        p.write_text('exit 0')
        out=self.run/'calliope.out.std'
        text=out.read_text()
        out.write_text(text.replace('advanced 10','advanced 9'))
        self.assertFalse(self.check()['pass_'])
        out.write_text(text)
        (self.run/'chunk_1').mkdir()
        self.assertFalse(self.check()['pass_'])

    def test_table_shapes_finite_dt_time_and_bounds(self):
        for name in ('conservation.dat','cfl.dat','budget.dat','reg.dat'):
            p=self.run/name
            old=p.read_text()
            for fn in (lambda a:a[:-1],lambda a:a[:,:-1],lambda a:a.__setitem__((1,2),np.nan),
                       lambda a:a.__setitem__((1,1),a[1,1]*2),
                       lambda a:a.__setitem__((1,0),a[1,0]+1e-6)):
                self.table_change(name,fn)
                self.assertFalse(self.check()['pass_'],name)
                p.write_text(old)
        self.table_change('cfl.dat',lambda a:a.__setitem__((1,2),a[1,2]*.99))
        self.assertFalse(self.check()['pass_'])

    def test_stage_one_observation_cannot_contradict_all_stage_summary(self):
        self.table_change('reg.dat',lambda a:a.__setitem__((1,3),0.01))
        self.assertFalse(self.check()['pass_'])
        active=self.root/'xy_active_on'
        p=active/'calliope.out.std'
        p.write_text(' # of steps advanced 10\n'+row('T',30,30,0,1e-15)+'\n')
        self.assertFalse(A.check_run(active)['pass_'])

    def test_metadata_unknown_key_and_initial_diagnostic_tamper(self):
        self.metadata(lambda cj:cj['mpi'].update(unrecognized=1))
        self.assertFalse(self.check()['pass_'])

    def test_appended_ic_record_is_not_a_valid_single_restart(self):
        p=self.run/'ic/sx.dat'
        original=p.read_bytes()
        p.write_bytes(original+original)
        self.metadata(lambda cj:cj.update(ic_md5=A.O.hashes(self.run/'ic')))
        self.assertFalse(self.check()['pass_'])

    def test_missing_restart_and_wrong_final_time(self):
        p=self.run/'restart/time.dat'
        old=p.read_text()
        p.write_text(old.splitlines()[0]+'\n0 0\n')
        self.assertFalse(self.check()['pass_'])
        p.write_text(old)
        (self.run/'restart/sz.dat').unlink()
        self.assertFalse(self.check()['pass_'])

    def test_byte_difference_rejects_otherwise_valid_variant(self):
        p=self.run/'budget.dat'
        self.table_change('budget.dat',lambda a:a.__setitem__((5,7),1e-7))
        self.assertTrue(self.check()['pass_'])
        self.assertFalse(A.analyze(self.root)['pass_'])
        shutil.copyfile(self.base/'xy_quiet_on/budget.dat',p)
        p=self.run/'restart/sx.dat'
        data=np.fromfile(p,dtype=np.complex128)
        data[1]+=1e-12
        data.tofile(p)
        self.assertTrue(self.check()['pass_'])
        self.assertFalse(A.analyze(self.root)['pass_'])

    def test_matrix_order_paths_and_candidate_identity(self):
        p=self.root/'cases_reg_stage_stats.txt'
        old=p.read_text()
        p.write_text('\n'.join(old.splitlines()[::-1])+'\n')
        self.assertFalse(A.analyze(self.root)['pass_'])
        p.write_text('\n'.join(Path(s).name for s in old.splitlines())+'\n')
        self.assertFalse(A.analyze(self.root)['pass_'])
        p.write_text(old)
        (self.root/'extra').mkdir()
        self.assertFalse(A.analyze(self.root)['pass_'])

    def test_generation_rejects_existing_and_reserved_output(self):
        with self.assertRaises(ValueError):
            A.generate(self.root,CANDIDATE,CANDIDATE_MD5)
        for reserved in A.PROTECTED:
            with self.assertRaises(ValueError):
                A.generate(reserved/'never_created',CANDIDATE,CANDIDATE_MD5)

    def test_native_mean_difference_is_reported_without_relaxing_physics(self):
        self.native_mean_shift()
        legacy,raw=self.preserve_legacy()
        self.assertFalse(legacy['pass_'])
        self.assertIn('initial conservation differs from generated actual state',self.check()['notes'])
        result=A.analyze(self.root,criteria='physical-v2')
        self.assertTrue(result['pass_'],result['notes'])
        self.assertEqual(result['evidence_kind'],'posthoc_reanalysis')
        self.assertTrue(result['posthoc_reanalysis'])
        self.assertEqual(result['legacy_summary']['pass_'],False)
        self.assertEqual(result['legacy_summary']['md5'],A.hashlib.md5(raw).hexdigest())
        self.assertEqual(result['criteria']['sha256'],A.definition_hash())
        case=next(c for c in result['cases'] if c['case']=='xy_quiet_on')
        detail=case['tables']['checks']['conservation.dat']['physical_v2']
        self.assertEqual(detail['physical_columns'],list(range(1,24))+[26,27])
        self.assertEqual(detail['rtol'],1e-12)
        self.assertTrue(detail['physical_pass'])
        self.assertTrue(detail['iteration_diagnostics']['pass_'])
        self.assertEqual(detail['iteration_diagnostics']['delta_first'][1],-8/(128*128*2))
        path=A.write_summary(result,self.root,criteria='physical-v2')
        self.assertEqual(path.name,A.PHYSICAL_SUMMARY)
        self.assertEqual((self.root/A.LEGACY_SUMMARY).read_bytes(),raw)

    def test_v2_nit_difference_does_not_hide_physical_column_damage(self):
        self.native_mean_shift()
        self.assertTrue(A.check_run(self.run,criteria='physical-v2')['pass_'])
        path=self.run/'conservation.dat'
        old=path.read_text()
        # M, E, rho_min, |v|max, divB: each has its own physical meaning.
        for col in (2,7,17,22,25):
            self.table_change('conservation.dat',lambda a,k=col:a.__setitem__((0,k),a[0,k]+1e-3))
            result=A.check_run(self.run,criteria='physical-v2')
            self.assertFalse(result['pass_'],col)
            detail=result['tables']['checks']['conservation.dat']['physical_v2']
            self.assertFalse(detail['physical_pass'])
            path.write_text(old)

    def test_v2_checks_every_iteration_row_exactly(self):
        path=self.run/'conservation.dat'
        old=path.read_text()
        ncell=128*128*2
        invalid=[(-1,0),(101,1),(1.5,1),(10,-1),(10,11),(10,1/3),(10,1/ncell),(100,1e308),
                 (float('nan'),1),(10,float('inf'))]
        for mx,mean in invalid:
            def change(a):
                a[-1,23],a[-1,24]=mx,mean
            self.table_change('conservation.dat',change)
            with np.errstate(over='raise',invalid='raise'):
                result=A.check_run(self.run,criteria='physical-v2')
            self.assertFalse(result['pass_'],(mx,mean))
            path.write_text(old)
        # Both endpoints are allowed with normal completion. In particular,
        # nit_max=100 can be successful on the last permitted update.
        for count in (0,100):
            self.table_change('conservation.dat',lambda a,n=count:a.__setitem__((slice(None),slice(23,25)),n))
            result=A.check_run(self.run,criteria='physical-v2')
            self.assertTrue(result['pass_'],result['notes'])
            nit=result['tables']['checks']['conservation.dat']['physical_v2']['iteration_diagnostics']
            self.assertEqual(nit['rec_maxit'],100)
            self.assertEqual(nit['total_iterations'][-1],count*ncell)
            path.write_text(old)

    def test_v2_preserves_counts_chunks_inputs_and_byte_gates(self):
        self.native_mean_shift()
        self.preserve_legacy()
        self.assertTrue(A.analyze(self.root,criteria='physical-v2')['pass_'])
        p=self.run/'calliope.out.std'
        old=p.read_text()
        p.write_text(old.replace('calls=30','calls=29',1))
        self.assertFalse(A.analyze(self.root,criteria='physical-v2')['pass_'])
        p.write_text(old)
        (self.run/'chunk_1').mkdir()
        self.assertFalse(A.check_run(self.run,criteria='physical-v2')['pass_'])
        (self.run/'chunk_1').rmdir()
        p=self.run/'calliope_run.in'
        old=p.read_text()
        p.write_text(old.replace('  theta =','  unrecognized_theta =',1))
        self.assertFalse(A.check_run(self.run,criteria='physical-v2')['pass_'])
        p.write_text(old)
        p=self.run/'budget.dat'
        old=p.read_text()
        self.table_change('budget.dat',lambda a:a.__setitem__((4,7),1e-7))
        self.assertTrue(A.check_run(self.run,criteria='physical-v2')['pass_'])
        self.assertFalse(A.analyze(self.root,criteria='physical-v2')['pass_'])
        p.write_text(old)
        p=self.run/'restart/sx.dat'
        a=np.fromfile(p,dtype=np.complex128)
        a[1]+=1e-12
        a.tofile(p)
        self.assertTrue(A.check_run(self.run,criteria='physical-v2')['pass_'])
        self.assertFalse(A.analyze(self.root,criteria='physical-v2')['pass_'])

    def test_legacy_output_structure_and_new_default_writer_are_unchanged(self):
        # The separate native audit also compares the entire returned legacy
        # JSON and its known MD5 against the frozen pre-change implementation.
        result=A.analyze(self.root)
        explicit=A.analyze(self.root,criteria='legacy-v1')
        self.assertEqual(result,explicit)
        self.assertEqual(set(result),{'schema','normal_complete_only','pass_','notes','cases','profiles','interpretation'})
        self.assertEqual(result['schema'],'reg-stage-stats-compatibility-v1')
        self.assertNotIn('physical_v2',result['cases'][0]['tables']['checks']['conservation.dat'])
        path=A.write_summary(result,self.root)
        expected=json.dumps(A.V.jf(result),ensure_ascii=False,indent=1)+'\n'
        self.assertEqual(path.name,'summary_reg_stage_stats.json')
        self.assertEqual(path.read_text(),expected)

    def test_candidate_path_md5_and_symlinks(self):
        for name in ('/tmp/candidate','../candidate','bin/../candidate','other/candidate',A.REF_EXE):
            with self.assertRaises(ValueError):
                A.candidate_spec(name,CANDIDATE_MD5)
        for md5 in ('', 'abc', 'G'*32):
            with self.assertRaises(ValueError):
                A.candidate_spec(CANDIDATE,md5)
        with patch.object(A,'binary_digest',return_value=None):
            with self.assertRaises(ValueError):
                A.candidate_spec(CANDIDATE,CANDIDATE_MD5)
        # A separate root exercises the symlink guard without touching bin/;
        # binary_digest remains the sole mocked function.
        with tempfile.TemporaryDirectory(prefix='regstats_link_') as td:
            root=Path(td)
            (root/'bin').mkdir()
            (root/CANDIDATE).symlink_to('target')
            with self.assertRaises(ValueError):
                A.candidate_spec(CANDIDATE,CANDIDATE_MD5,root=root)


class CriteriaOutputTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(prefix='regstats_criteria_')
        self.root=Path(self.tmp.name)
        self.old=self.root/A.LEGACY_SUMMARY
        self.old.write_text(json.dumps(dict(schema='reg-stage-stats-compatibility-v1',pass_=False))+'\n')
        self.raw=self.old.read_bytes()

    def tearDown(self):
        self.tmp.cleanup()

    def result(self):
        return dict(schema='reg-stage-stats-compatibility-physical-v2',pass_=True,
                    criteria=dict(id='physical-v2',definition=A.PHYSICAL_DEFINITION,sha256=A.definition_hash()),
                    posthoc_reanalysis=True,evidence_kind='posthoc_reanalysis',
                    legacy_summary=A.legacy_summary_record(self.root))

    def test_legacy_name_is_protected_in_every_directory(self):
        for path in (self.old,self.root/'another'/A.LEGACY_SUMMARY):
            with self.assertRaises(ValueError):
                A.write_summary(self.result(),self.root,path,criteria='physical-v2')
        self.assertEqual(self.old.read_bytes(),self.raw)
        self.assertFalse((self.root/'another').exists())

    def test_v2_result_cannot_use_default_or_explicit_legacy_writer(self):
        for kwargs in ({},{'criteria':'legacy-v1'}):
            with self.assertRaises(ValueError):
                A.write_summary(self.result(),self.root,**kwargs)
        self.assertEqual(self.old.read_bytes(),self.raw)
        missing=self.root/'not_created'/'summary.json'
        with self.assertRaises(ValueError):
            A.write_summary(self.result(),self.root,missing)
        self.assertFalse(missing.parent.exists())

    def test_symlink_and_hardlink_aliases_are_protected(self):
        sym=self.root/'alias_symlink.json'
        sym.symlink_to(self.old)
        hard=self.root/'alias_hardlink.json'
        os.link(self.old,hard)
        for path in (sym,hard):
            with self.assertRaises(ValueError):
                A.write_summary(self.result(),self.root,path,criteria='physical-v2')
        self.assertEqual(self.old.read_bytes(),self.raw)

    def test_new_v2_output_only_and_no_prospective_label(self):
        path=A.write_summary(self.result(),self.root,criteria='physical-v2')
        self.assertEqual(path.name,A.PHYSICAL_SUMMARY)
        result=json.loads(path.read_text())
        self.assertEqual(result['evidence_kind'],'posthoc_reanalysis')
        self.assertEqual(result['legacy_summary']['pass_'],False)
        saved=path.read_bytes()
        with self.assertRaises(FileExistsError):
            A.write_summary(self.result(),self.root,criteria='physical-v2')
        self.assertEqual(path.read_bytes(),saved)
        self.assertEqual(self.old.read_bytes(),self.raw)
        existing=self.root/'existing.json'
        existing.write_text('preserve this\n')
        with self.assertRaises(FileExistsError):
            A.write_summary(self.result(),self.root,existing,criteria='physical-v2')
        self.assertEqual(existing.read_text(),'preserve this\n')

    def test_invalid_criteria_is_rejected_before_any_io(self):
        missing=self.root/'never_created'
        for func,args in ((A.table_checks,(missing,{},{})),(A.check_run,(missing,)),
                          (A.analyze,(missing,)),(A.summary_output_path,(missing,)),
                          (A.write_summary,({},missing))):
            with self.assertRaises(ValueError):
                func(*args,criteria='invented')
        self.assertFalse(missing.exists())
        self.assertEqual(self.old.read_bytes(),self.raw)

    def test_baseline_must_exist_and_keep_its_identity(self):
        result=self.result()
        self.old.write_text(json.dumps(dict(schema='reg-stage-stats-compatibility-v1',pass_=True))+'\n')
        with self.assertRaises(ValueError):
            A.write_summary(result,self.root,criteria='physical-v2')
        self.assertFalse((self.root/A.PHYSICAL_SUMMARY).exists())
        self.old.write_text(json.dumps(dict(schema='reg-stage-stats-compatibility-physical-v2',pass_=True))+'\n')
        with self.assertRaises(ValueError):
            A.legacy_summary_record(self.root)
        self.old.unlink()
        with self.assertRaises(OSError):
            A.analyze(self.root,criteria='physical-v2')


if __name__=='__main__':
    unittest.main(verbosity=2)
