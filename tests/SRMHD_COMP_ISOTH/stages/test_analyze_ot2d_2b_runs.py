#!/usr/bin/env python3
"""OT2D 2b run/recovery tests; run only on TSUBAME, no solver or job.

Fixtures contain real canonical small-grid ICs and fabricated native tables
and terminal restarts. Only executable digests are mocked. The SR density
variable, the parent density variable, time mappings, field rescalings and
source-derived physical/count gates are exercised separately.
"""
import json
import hashlib
import math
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
import analyze_ot2d_2b_runs as A  # noqa: E402

X=A.X


def binary(path):
    return {X.SR_EXE:X.SR_EXE_MD5,X.PARENT_EXE:X.PARENT_EXE_MD5}.get(path)


def write_table(path,a):
    np.savetxt(path,a,fmt='%.17e',header='fabricated endpoint-preserving fixture')


def fake_outputs(run):
    cj=json.loads((run/'case.json').read_text())
    n,dt,ini=cj['nstep'],cj['dt'],cj['initial']
    sr=cj['code']=='sr'
    if sr:
        first=np.asarray(ini['initial_cons'])
    else:
        p=ini['actual']
        first=np.array([0.,dt,p['mass'],0.,*p['momentum'],p['E_kin'],p['E_mag'],p['E_int'],p['E_total'],
                        p['rho_min'],p['rho_max'],0.,0.,0.,0.,0.,ini['geometry']['divb_rms'],ini['geometry']['divb_max']])
    cons=np.tile(first,(n+1,1))
    cons[:,0],cons[:,1]=np.arange(n+1)*dt,dt
    cfl=np.zeros((n,7 if sr else 17))
    cfl[:,0],cfl[:,1],cfl[:,2]=np.arange(n)*dt,dt,ini['dt_adv']
    if sr:
        cfl[:,3:7]=first[[21,22,23,24]]
    else:
        cfl[:,3],cfl[:,4:7]=np.finfo(float).max,ini['speeds']
    bud=np.zeros((n,22 if sr else 30))
    bud[:,0],bud[:,1]=np.arange(n)*dt,dt
    if not sr:
        bud[:,15:18]=[-.001,-.002,-.003]  # allowed hyper terms, not shock terms.
    for name,a in (('conservation.dat',cons),('cfl.dat',cfl),('budget.dat',bud)):
        write_table(run/name,a)
    if sr:
        reg=np.zeros((n,6))
        reg[:,0],reg[:,1],reg[:,2]=np.arange(n)*dt,dt,ini['dt_reg']
        write_table(run/'reg.dat',reg)
    g=A.G.Grid(*cj['grid'])
    reader=A.G if sr else A.P.PG
    lk,mk,bk,_=reader.read_restart(str(run/'ic'),g)
    reader.write_restart(str(run/'restart'),g,lk,mk,bk,tt=cj['t_end'],tsc=cj['t_end'])
    text=' # of steps advanced %d\n'%n
    if sr:
        text+=' SRMHD_COMP_ISOTH reg_stage_stats: reg_on=T calls=%d active_calls=0 invalid_calls=0 max_nu_ratio= 0.0E+000\n'%(3*n)
    (run/'calliope.out.std').write_text(text)
    (run/'exit_status').write_text('exit 0\n')
    shutil.copyfile(run/'calliope.in',run/'calliope_run.in')


class RunTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory(prefix='ot2b_base_')
        cls.base=Path(cls.tmp.name)/'runs'
        with patch.object(X,'binary_digest',side_effect=binary):
            report,paths=X.generate(cls.base,grids=(16,32))
        if not report['pass_']:
            raise AssertionError(report)
        for p in paths:
            fake_outputs(p)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def setUp(self):
        self.case_tmp=tempfile.TemporaryDirectory(prefix='ot2b_runs_')
        self.root=Path(self.case_tmp.name)/'runs'
        shutil.copytree(self.base,self.root)
        self.run=self.root/X.case_name('sr',16,.05,'coarse')
        self.parent=self.root/X.case_name('parent',16,.05,'coarse')
        self.mock=patch.object(X,'binary_digest',side_effect=binary)
        self.mock.start()

    def tearDown(self):
        self.mock.stop()
        self.case_tmp.cleanup()

    def cj(self,run=None):
        return json.loads(((self.run if run is None else run)/'case.json').read_text())

    def metadata(self,fn,run=None):
        run=self.run if run is None else run
        p=run/'case.json'
        d=json.loads(p.read_text())
        fn(d)
        p.write_text(json.dumps(d))

    def mutate_table(self,name,fn,run=None):
        run=self.run if run is None else run
        a=np.atleast_2d(np.loadtxt(run/name))
        out=fn(a)
        write_table(run/name,a if out is None else out)

    def fixed_reference(self):
        if hasattr(self,'reference_args'):
            return self.reference_args
        # This is a fixture copy. Bind its actual path list and the same 194
        # input files as the original pre-job snapshot, excluding all outputs.
        names=X.case_names((16,32))
        (self.root/'cases_2b.txt').write_text(''.join(os.path.relpath(self.root/n,X.ROOT)+'\n' for n in names))
        inputs=['gates_2b.json','cases_2b.txt']
        for name in names:
            inputs.extend(name+'/'+f for f in ('case.json','calliope.in','nproc','exe'))
            inputs.extend(str(p.relative_to(self.root)) for p in sorted((self.root/name/'ic').iterdir()))
        self.assertEqual(len(inputs),194)
        snapshot={p:X.md5(self.root/p) for p in inputs}
        path=Path(self.case_tmp.name)/'input_manifest.json'
        path.write_text(json.dumps(snapshot,sort_keys=True)+'\n')
        sha=hashlib.sha256(path.read_bytes()).hexdigest()
        module=A._reference_module()
        manifest,digest=module.build_reference(self.root,Path(self.case_tmp.name)/'fixed_reference',path,sha)
        self.reference_args=dict(reference_manifest=manifest,reference_sha256=digest)
        return self.reference_args

    def test_all_real_input_fixtures_pass_run_conditions(self):
        for code in X.CODES:
            for N in (16,32):
                for eps in X.EPS:
                    for refine in X.REFINEMENTS:
                        run=self.root/X.case_name(code,N,eps,refine)
                        rec=A.check_run(run)
                        self.assertTrue(rec['pass_'],(run.name,rec['notes']))
                        self.assertEqual(rec['case'],run.name)
                        self.assertTrue(rec['ic']['hashes'])
                        self.assertTrue(rec['restart']['hashes'])
                        self.assertEqual(rec['input']['protocol']['test_only'],True)
                        if code=='sr':
                            self.assertTrue(rec['tables']['checks']['iterations']['pass_'])
                        else:
                            self.assertLess(rec['restart']['native_cons'][9],0.)

    def test_sr_recovery_uses_rho_not_D_and_both_rescalings(self):
        cj=self.cj()
        rec=A.check_run(self.run)
        q,detail=A.recover_fields(self.run,location='restart',expected_hashes=rec['restart']['hashes'])
        g,m,u,initial=X.setup('sr',16,.05,'coarse')
        p=m.prim(u)
        raw=m.real(u)[0]
        self.assertGreater(float(np.abs(raw-np.log(p['rho'])).max()),1e-5)
        np.testing.assert_allclose(q['lnrho'],np.log(p['rho']),rtol=0,atol=1e-14)
        np.testing.assert_allclose(q['velocity'],p['v']/.05,rtol=1e-13,atol=1e-14)
        np.testing.assert_allclose(q['magnetic'],p['B']/(.05*math.sqrt(cj['sr_h'])),rtol=1e-13,atol=1e-14)
        self.assertGreater(float(np.abs(q['magnetic']-p['B']/.05).max()),1e-4)
        self.assertAlmostEqual(detail['t_parent'],.25)
        self.assertAlmostEqual(detail['t_native'],5.)
        self.assertEqual(q['lnrho'].shape,(16,2,16))
        self.assertEqual(q['velocity'].shape,(3,16,2,16))
        self.assertEqual(detail['reported_only']['classification'],'reported_only')

    def test_parent_is_not_epsilon_rescaled(self):
        rec=A.check_run(self.parent)
        q,detail=A.recover_fields(self.parent,'restart',rec['restart']['hashes'])
        g,m,u,_=X.setup('parent',16,.05,'coarse')
        p=m.prim(u)
        np.testing.assert_allclose(q['velocity'],p['v'],rtol=0,atol=1e-14)
        np.testing.assert_allclose(q['magnetic'],p['B'],rtol=0,atol=1e-14)
        self.assertGreater(float(np.abs(q['velocity']-p['v']/.05).max()),1.)
        self.assertAlmostEqual(detail['t_native'],.25)
        self.assertAlmostEqual(detail['t_parent'],.25)

    def test_reader_preserves_raw_unfiltered_state(self):
        # A valid high-k density mode must remain in log rho. Refiltering
        # here would erase a mode legitimately stored in the unfiltered row.
        path=self.parent/'restart'
        g=A.G.Grid(16,16,2)
        lk,mk,bk,tt=A.P.PG.read_restart(str(path),g)
        lk=lk+g.fft(.001*np.cos(7*g.X))
        A.P.PG.write_restart(str(path),g,lk,mk,bk,tt=tt,tsc=tt)
        before=X.O.hashes(path)
        q,_=A.recover_fields(self.parent,'restart',before)
        np.testing.assert_allclose(q['lnrho'],.001*np.cos(7*g.X)*np.ones((16,2,16)),rtol=0,atol=1e-14)
        self.assertEqual(X.O.hashes(path),before)

    def test_reader_hash_size_times_finite_and_location(self):
        rec=A.check_run(self.run)
        wrong=dict(rec['restart']['hashes'])
        wrong['sx.dat']='changed'
        with self.assertRaises(ValueError):
            A.recover_fields(self.run,'restart',wrong)
        with self.assertRaises(ValueError):
            A.recover_fields(self.run,'invalid')
        p=self.run/'restart/time.dat'
        old=p.read_text()
        p.write_text(old.splitlines()[0]+'\n5.0 0.0\n')
        with self.assertRaises(ValueError):
            A.recover_fields(self.run,'restart')
        p.write_text(old)
        p=self.run/'restart/sx.dat'
        raw=p.read_bytes()
        p.write_bytes(raw+raw)
        with self.assertRaises(ValueError):
            A.recover_fields(self.run,'restart')
        p.write_bytes(raw)
        data=np.fromfile(p,dtype=np.complex128)
        data[0]=np.nan
        data.tofile(p)
        with self.assertRaises(ValueError):
            A.recover_fields(self.run,'restart')

    def test_initial_canonical_state_and_both_ic_times_are_verified(self):
        p=self.run/'ic/sx.dat'
        data=np.fromfile(p,dtype=np.complex128)
        data[1]+=1e-5
        data.tofile(p)
        self.metadata(lambda cj:cj.update(ic_md5=X.O.hashes(self.run/'ic')))
        self.assertFalse(A.check_run(self.run)['pass_'])
        shutil.copyfile(self.base/self.run.name/'ic/sx.dat',p)
        t=self.run/'ic/time.dat'
        t.write_text(t.read_text().splitlines()[0]+'\n0.0 1e-30\n')
        self.metadata(lambda cj:cj.update(ic_md5=X.O.hashes(self.run/'ic')))
        self.assertFalse(A.check_run(self.run)['pass_'])

    def test_input_namelists_metadata_and_binary_are_independent_gates(self):
        p=self.run/'calliope.in'
        old=p.read_text()
        p.write_text(old.replace('  nu = 0.0d0','  nu = 1.0d-15',1))
        self.metadata(lambda cj:cj.update(calliope_in_md5=X.O.md5(p)))
        self.assertFalse(A.check_run(self.run)['pass_'])
        p.write_text(old)
        self.metadata(lambda cj:cj.update(calliope_in_md5=X.O.md5(p)))
        p=self.run/'calliope_run.in'
        old=p.read_text()
        p.write_text(old.replace('  reg_stage_stats = T','  reg_stage_stats = F'))
        self.assertFalse(A.check_run(self.run)['pass_'])
        p.write_text(old)
        with patch.object(X,'binary_digest',return_value='0'*32):
            self.assertFalse(A.check_run(self.run)['pass_'])
        self.metadata(lambda cj:cj.update(sr_h=cj['sr_h']*(1+1e-5)))
        self.assertFalse(A.check_run(self.run)['pass_'])

    def test_protocol_hash_and_test_only_label_are_bound_to_the_batch(self):
        self.metadata(lambda cj:cj.update(protocol_sha256='0'*64))
        self.assertFalse(A.check_run(self.run)['pass_'])
        shutil.copyfile(self.base/self.run.name/'case.json',self.run/'case.json')
        p=self.root/'gates_2b.json'
        report=json.loads(p.read_text())
        report['test_only']=False
        p.write_text(json.dumps(report))
        self.assertFalse(A.check_run(self.run)['pass_'])

    def test_missing_ic_hash_manifest_is_not_inferred_from_correct_fields(self):
        self.metadata(lambda cj:cj.pop('ic_md5'))
        self.assertFalse(A.check_run(self.run)['pass_'])
        with self.assertRaises(ValueError):
            A.recover_fields(self.run,'ic')

    def test_all_steps_fixed_time_no_chunks_or_early_termination(self):
        p=self.run/'exit_status'
        p.write_text('incomplete')
        self.assertFalse(A.check_run(self.run)['pass_'])
        p.write_text('exit 0')
        text=self.run/'calliope.out.std'
        old=text.read_text()
        text.write_text(old.replace('steps advanced','steps skipped'))
        self.assertFalse(A.check_run(self.run)['pass_'])
        text.write_text(old)
        (self.run/'chunk_1').mkdir()
        self.assertFalse(A.check_run(self.run)['pass_'])
        (self.run/'chunk_1').rmdir()
        for name in ('conservation.dat','cfl.dat','budget.dat','reg.dat'):
            p=self.run/name
            old=p.read_text()
            for fn in (lambda a:a[:-1],lambda a:a[:,:-1],lambda a:a.__setitem__((-1,1),a[-1,1]*2),
                       lambda a:a.__setitem__((1,0),a[1,0]+1e-5),lambda a:a.__setitem__((1,2),np.nan)):
                self.mutate_table(name,fn)
                self.assertFalse(A.check_run(self.run)['pass_'],name)
                p.write_text(old)

    def test_sr_all_stage_summary_and_reg_column_six_is_R_not_J(self):
        p=self.run/'calliope.out.std'
        old=p.read_text()
        n=self.cj()['nstep']
        for text in (' # of steps advanced %d\n'%n,old+old,
                     old.replace('calls=%d'%(3*n),'calls=%d'%(3*n-1),1),
                     old.replace('active_calls=0','active_calls=1'),
                     old.replace('invalid_calls=0','invalid_calls=1'),old.replace('0.0E+000','1.0E-015')):
            p.write_text(text)
            self.assertFalse(A.check_run(self.run)['pass_'])
        p.write_text(old)
        p=self.run/'reg.dat'
        old=p.read_text()
        for col in (3,4,5):
            self.mutate_table('reg.dat',lambda a,k=col:a.__setitem__((-1,k),1e-15))
            self.assertFalse(A.check_run(self.run)['pass_'])
            p.write_text(old)
        self.mutate_table('reg.dat',lambda a:a.__setitem__((-1,2),a[-1,2]*.99))
        self.assertFalse(A.check_run(self.run)['pass_'])

    def test_sr_iteration_bounds_are_checked_after_the_initial_row(self):
        p=self.run/'conservation.dat'
        old=p.read_text()
        for mx,mean in ((-1,0),(101,1),(1.5,1),(10,11),(10,1/3),(10,1/(16*16*2)),(100,1e308)):
            self.mutate_table('conservation.dat',lambda a,x=mx,y=mean:a.__setitem__((-2,slice(23,25)),[x,y]))
            with np.errstate(over='raise',invalid='raise'):
                self.assertFalse(A.check_run(self.run)['pass_'],(mx,mean))
            p.write_text(old)
        for count in (0,100):
            self.mutate_table('conservation.dat',lambda a,c=count:a.__setitem__((slice(None),slice(23,25)),c))
            self.assertTrue(A.check_run(self.run)['pass_'])
            p.write_text(old)

    def test_endpoint_physical_columns_do_not_ignore_damage(self):
        for run,col in ((self.run,17),(self.run,7),(self.parent,9),(self.parent,14)):
            path=run/'conservation.dat'
            old=path.read_text()
            self.mutate_table('conservation.dat',lambda a,k=col:a.__setitem__((-1,k),a[-1,k]+.01),run)
            self.assertFalse(A.check_run(run)['pass_'])
            path.write_text(old)

    def test_parent_cfl_excludes_z_and_allows_runtime_speeds_to_change(self):
        p=self.parent/'cfl.dat'
        old=p.read_text()
        def valid(a):
            a[1:,4]*=1.01
            a[1:,6]=100.
            dl=2*math.pi/16
            a[:,2]=.5/(a[:,4]/dl+a[:,5]/dl)
        self.mutate_table('cfl.dat',valid,self.parent)
        self.assertTrue(A.check_run(self.parent)['pass_'])
        def invalid(a):
            dl=2*math.pi/16
            a[:,2]=.5/(a[:,4]/dl+a[:,5]/dl+a[:,6]/math.pi)
        self.mutate_table('cfl.dat',invalid,self.parent)
        self.assertFalse(A.check_run(self.parent)['pass_'])
        p.write_text(old)
        self.mutate_table('cfl.dat',lambda a:a.__setitem__((1,3),self.cj(self.parent)['dt']/2),self.parent)
        self.assertFalse(A.check_run(self.parent)['pass_'])

    def test_parent_exact_zero_dissipation_does_not_disable_hyper_budget(self):
        rec=A.check_run(self.parent)
        self.assertTrue(rec['pass_'],rec['notes'])
        self.assertEqual(rec['tables']['checks']['parent_hyper_columns_not_required_zero'],[16,17,18])
        for name,col in (('cfl.dat',7),('cfl.dat',16),('conservation.dat',13),('conservation.dat',16),
                         ('budget.dat',10),('budget.dat',14),('budget.dat',20),('budget.dat',29)):
            p=self.parent/name
            old=p.read_text()
            self.mutate_table(name,lambda a,k=col:a.__setitem__((1,k),1e-15),self.parent)
            self.assertFalse(A.check_run(self.parent)['pass_'],(name,col))
            p.write_text(old)

    def test_cli_is_a_new_diagnostic_file_and_never_starts_solver(self):
        self.assertEqual(A.main([str(self.run)]),0)
        out=self.run/'postcheck_2b.json'
        raw=out.read_bytes()
        with self.assertRaises(FileExistsError):
            A.main([str(self.run)])
        self.assertEqual(out.read_bytes(),raw)
        alias=self.root/'postcheck_alias.json'
        alias.symlink_to(out)
        with self.assertRaises(FileExistsError):
            A.main([str(self.run),'--out',str(alias)])
        self.assertEqual(out.read_bytes(),raw)
        p=self.run/'exit_status'
        p.write_text('incomplete')
        self.assertEqual(A.main([str(self.run),'--out',str(self.run/'failure.json')]),1)
        self.assertEqual(json.loads((self.run/'failure.json').read_text())['pass_'],False)

    def test_fixed_reference_does_not_regenerate_for_one_ulp_or_signed_zero(self):
        args=self.fixed_reference()
        original=X.setup
        for kind in ('one_ulp','signed_zero'):
            def shifted(*pos,**kw):
                g,m,u,initial=original(*pos,**kw)
                u=u.copy()
                if kind=='one_ulp':
                    u[0].real.flat[0]=np.nextafter(u[0].real.flat[0],np.inf)
                else:
                    at=int(np.flatnonzero(u[0].imag==0)[0])
                    sign=1. if np.signbit(u[0].imag.flat[at]) else -1.
                    u[0].imag.flat[at]=np.copysign(0.,sign)
                return g,m,u,initial
            with patch.object(X,'setup',side_effect=shifted) as setup:
                legacy=A.check_run(self.run)
                self.assertFalse(legacy['pass_'])
                self.assertIn('actual IC differs from regenerated canonical Fourier state',legacy['notes'])
                self.assertNotIn('mode',legacy)
                setup.reset_mock()
                fixed=A.check_run(self.run,**args)
                self.assertTrue(fixed['pass_'],fixed['notes'])
                self.assertEqual(fixed['mode'],A.REFERENCE_MODE)
                self.assertEqual(fixed['schema'],A.REFERENCE_SCHEMA)
                self.assertEqual(fixed['input']['reference']['manifest_sha256'],args['reference_sha256'])
                self.assertEqual(fixed['initial']['diagnostics_origin'],'frozen_generation_metadata')
                setup.assert_not_called()
                q,detail=A.recover_fields(self.run,'restart',fixed['restart']['hashes'],**args)
                self.assertEqual(detail['reference']['manifest_sha256'],args['reference_sha256'])
                self.assertEqual(detail['mode'],A.REFERENCE_MODE)
                self.assertTrue(all(np.isfinite(a).all() for a in q.values()))
                setup.assert_not_called()

    def test_reference_keeps_generation_nit_metadata_separate_from_cpu_recovery(self):
        args=self.fixed_reference()
        prim=A.S3.Map.prim
        def different_nit(model,u):
            p=prim(model,u)
            p['nit']=p['nit'].copy()
            p['nit'].flat[0]+=1
            return p
        with patch.object(A.S3.Map,'prim',different_nit):
            legacy=A.check_run(self.run)
            self.assertFalse(legacy['pass_'])
            self.assertIn('initial metadata differs from independent regenerated state',legacy['notes'])
            fixed=A.check_run(self.run,**args)
            self.assertTrue(fixed['pass_'],fixed['notes'])
            frozen=fixed['initial']['diagnostics']['initial_cons'][24]
            actual=fixed['ic']['native_cons'][24]
            self.assertEqual(actual-frozen,1/(16*16*2))
            self.assertTrue(fixed['tables']['checks']['iterations']['pass_'])

    def test_fixed_reference_still_rejects_actual_ic_and_metadata_mutations(self):
        args=self.fixed_reference()
        p=self.run/'ic/sx.dat'
        old=p.read_bytes()
        values=np.fromfile(p,dtype=np.complex128)
        values[1]+=1e-8
        values.tofile(p)
        self.metadata(lambda c:c.update(ic_md5=X.hashes(self.run/'ic')))
        self.assertFalse(A.check_run(self.run,**args)['pass_'])
        with self.assertRaises(ValueError):
            A.recover_fields(self.run,'ic',**args)
        p.write_bytes(old)
        shutil.copyfile(self.base/self.run.name/'case.json',self.run/'case.json')
        self.metadata(lambda c:c['initial']['initial_cons'].__setitem__(24,c['initial']['initial_cons'][24]+1/(16*16*2)))
        self.assertFalse(A.check_run(self.run,**args)['pass_'])

    def test_reference_manifest_and_npy_hashes_are_external_pins(self):
        args=self.fixed_reference()
        path=Path(args['reference_manifest'])
        manifest=json.loads(path.read_text())
        npy=path.parent/manifest['cases'][self.run.name]['reference']['filename']
        original=npy.read_bytes()
        changed=bytearray(original)
        changed[-1]^=1
        npy.write_bytes(changed)
        self.assertFalse(A.check_run(self.run,**args)['pass_'])
        npy.write_bytes(original)
        with patch.object(A,'canonical_case',side_effect=AssertionError('case must not be read before pin verification')) as reader:
            bad=dict(args,reference_sha256='0'*64)
            result=A.check_run(self.run,**bad)
            self.assertFalse(result['pass_'])
            reader.assert_not_called()
        path.write_text(path.read_text()+'\n')
        self.assertFalse(A.check_run(self.run,**args)['pass_'])

    def test_reference_requires_both_caller_arguments_before_case_io(self):
        missing=self.root/'does_not_exist'
        for kw in (dict(reference_manifest=self.root/'manifest.json'),dict(reference_sha256='0'*64),
                   dict(reference_manifest=self.root/'manifest.json',reference_sha256='bad')):
            with self.assertRaises(ValueError):
                A.check_run(missing,**kw)
            with self.assertRaises(ValueError):
                A.recover_fields(missing,**kw)
        self.assertFalse(missing.exists())

    def test_reference_retains_physical_bounds_nit_counts_and_zero_R_gate(self):
        args=self.fixed_reference()
        self.assertTrue(A.check_run(self.run,**args)['pass_'])
        for name,fn in (('conservation.dat',lambda a:a.__setitem__((-1,17),a[-1,17]+.01)),
                        ('conservation.dat',lambda a:a.__setitem__((-2,slice(23,25)),[100,1e308])),
                        ('cfl.dat',lambda a:a.__setitem__((-1,2),a[-1,2]*.99)),
                        ('reg.dat',lambda a:a.__setitem__((-1,5),1e-15))):
            p=self.run/name
            raw=p.read_bytes()
            self.mutate_table(name,fn)
            with np.errstate(over='raise',invalid='raise'):
                self.assertFalse(A.check_run(self.run,**args)['pass_'],name)
            p.write_bytes(raw)
        p=self.run/'calliope.out.std'
        p.write_text(p.read_text().replace('active_calls=0','active_calls=1'))
        self.assertFalse(A.check_run(self.run,**args)['pass_'])

    def test_reference_writer_cannot_change_legacy_result_or_cross_modes(self):
        args=self.fixed_reference()
        original=X.setup
        def altered(*pos,**kw):
            g,m,u,initial=original(*pos,**kw)
            u=u.copy()
            u[0].real.flat[0]=np.nextafter(u[0].real.flat[0],np.inf)
            return g,m,u,initial
        with patch.object(X,'setup',side_effect=altered):
            legacy=A.check_run(self.run)
        self.assertFalse(legacy['pass_'])
        old=A.write_postcheck(legacy,self.run)
        raw=old.read_bytes()
        fixed=A.check_run(self.run,**args)
        self.assertTrue(fixed['pass_'])
        # Writer mismatches must be rejected before making an output directory.
        nowhere=self.root/'never_created'/'out.json'
        with self.assertRaises(ValueError):
            A.write_postcheck(fixed,self.run,nowhere)
        with self.assertRaises(ValueError):
            A.write_postcheck(legacy,self.run,nowhere,**args)
        self.assertFalse(nowhere.parent.exists())
        for p in (old,self.root/'elsewhere'/A.LEGACY_POSTCHECK):
            with self.assertRaises(ValueError):
                A.write_postcheck(fixed,self.run,p,**args)
        sym=self.root/'old_alias.json'
        sym.symlink_to(old)
        hard=self.root/'old_hardlink.json'
        os.link(old,hard)
        for p in (sym,hard):
            with self.assertRaises(ValueError):
                A.write_postcheck(fixed,self.run,p,**args)
        out=A.write_postcheck(fixed,self.run,**args)
        self.assertEqual(out.name,A.REFERENCE_POSTCHECK)
        self.assertEqual(old.read_bytes(),raw)
        self.assertFalse(json.loads(old.read_text())['pass_'])
        with self.assertRaises(FileExistsError):
            A.write_postcheck(fixed,self.run,**args)

    def test_reference_cli_uses_a_separate_new_output(self):
        args=self.fixed_reference()
        old=A.write_postcheck(A.check_run(self.run),self.run)
        raw=old.read_bytes()
        command=[str(self.run),'--reference-manifest',str(args['reference_manifest']),
                 '--reference-sha256',args['reference_sha256']]
        self.assertEqual(A.main(command),0)
        result=json.loads((self.run/A.REFERENCE_POSTCHECK).read_text())
        self.assertEqual(result['mode'],A.REFERENCE_MODE)
        self.assertEqual(old.read_bytes(),raw)
        with self.assertRaises(FileExistsError):
            A.main(command)


if __name__=='__main__':
    unittest.main(verbosity=2)
