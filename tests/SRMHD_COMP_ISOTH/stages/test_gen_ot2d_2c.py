#!/usr/bin/env python3
"""Canonical pilot and portable input identity; run on TSUBAME only."""
import copy
import json
import math
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
import gen_ot2d_2c as Q


class FormulaTests(unittest.TestCase):
    def test_production_matrix_and_clock_schedule(self):
        self.assertEqual([Q.expected_case(128,e)['m'] for e in Q.EPS],[815,408,204,92])
        self.assertEqual(Q.case_names(),['sr_e1sqrt5_N128','sr_e02_N128','sr_e01_N128','sr_e005_N128'])
        self.assertEqual(sum(Q.expected_case(128,e)['nstep'] for e in Q.EPS),36456)
        for e in Q.EPS:
            c=Q.expected_case(128,e)
            s=Q.schedule_check(c)
            self.assertEqual(len(s['raw_steps']),26)
            self.assertEqual(s['raw_steps'][12],c['targets']['3'])
            self.assertEqual(s['raw_steps'][24:], [c['nstep'],c['nstep']])
            t=Q.scheduled_times(c)
            self.assertEqual(t[-1],t[-2])
            self.assertLessEqual(c['dt'],.5*c['dt_adv'])
            self.assertLessEqual(c['dt'],c['dt_reg'])
            n=Q.namelist(c)
            self.assertEqual(n['reg_parameters'],dict(reg_on=True,reg_C2=.5,cfl_reg=2.,reg_stage_stats=True))
            self.assertEqual(n['diagnostics_parameters']['write_intvl_3D'],c['output_interval'])
            self.assertEqual(n['diagnostics_parameters']['write_intvl_2D'],0)

    def test_raw_clock_contract_distinguishes_mathematical_target(self):
        c=Q.expected_case(128,.05)
        times=Q.step_times(c)
        self.assertEqual(len(times),19561)
        self.assertFalse(np.array_equal(times,np.arange(len(times))*c['dt']))
        self.assertEqual(Q.scheduled_times(c)[12],times[12*c['m']])

    def test_initial_nonrelativistic_map_and_conserved_density(self):
        g,m,u,initial=Q.setup(32,.05)
        p=m.prim(u);eps=.05;h=1/(1-4*eps**2)
        np.testing.assert_allclose(p['v'][0]/eps,-np.sin(g.Y),rtol=1e-12,atol=1e-14)
        np.testing.assert_allclose(p['v'][1]/eps,np.sin(g.X),rtol=1e-12,atol=1e-14)
        np.testing.assert_allclose(p['B'][0]/(eps*math.sqrt(h)),-math.sqrt(.6)*np.sin(g.Y),rtol=1e-12,atol=1e-14)
        self.assertGreater(float(np.max(np.abs(p['D']-p['rho']))),1e-4)
        self.assertTrue(initial['pass_'])
        self.assertEqual(initial['initial_sensor']['nu_max'],0)
        self.assertEqual(initial['geometry']['vz_relative'],0)

    def test_invalid_grid_epsilon_and_binary_reject_before_output(self):
        for n in (True,0,64,256):
            with self.assertRaises(ValueError):Q.expected_case(n,.05)
        for e in (True,0,.3,.5,float('nan')):
            with self.assertRaises(ValueError):Q.expected_case(128,e)
        with tempfile.TemporaryDirectory() as d,patch.object(Q,'binary_digest',return_value=None):
            a,b=Path(d)/'runs',Path(d)/'reference'
            with self.assertRaises(ValueError):Q.generate(a,b,16)
            self.assertFalse(a.exists());self.assertFalse(b.exists())

    def test_independent_generation_byte_difference_rejects_before_output(self):
        setup=Q.setup
        calls=0
        def different_second_call(N,eps):
            nonlocal calls
            calls+=1
            g,m,u,initial=setup(N,eps)
            if calls==2:
                u=u.copy()
                u[0,0,0,0]=complex(np.nextafter(u[0,0,0,0].real,np.inf),u[0,0,0,0].imag)
            return g,m,u,initial
        with tempfile.TemporaryDirectory() as d,patch.object(Q,'binary_digest',return_value=Q.EXE_MD5), \
                patch.object(Q,'setup',side_effect=different_second_call):
            a,b=Path(d)/'runs',Path(d)/'ref'
            with self.assertRaisesRegex(ValueError,'independently'):Q.generate(a,b,16)
            self.assertFalse(a.exists());self.assertFalse(b.exists())


class PortableReferenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory(prefix='pilot2c_generator_')
        cls.root=Path(cls.tmp.name)
        cls.runs=cls.root/'runs';cls.ref=cls.root/'ref'
        with patch.object(Q,'binary_digest',return_value=Q.EXE_MD5):
            cls.report,cls.paths,cls.manifest,cls.pin=Q.generate(cls.runs,cls.ref,16)
        cls.original={str(p.relative_to(cls.root)):p.read_bytes() for p in cls.root.rglob('*') if p.is_file()}

    @classmethod
    def tearDownClass(cls):cls.tmp.cleanup()

    def tearDown(self):
        for p in list(self.root.rglob('*')):
            if p.is_symlink() or (p.is_file() and str(p.relative_to(self.root)) not in self.original):p.unlink()
        for name,data in self.original.items():
            p=self.root/name
            if p.is_symlink():p.unlink()
            p.write_bytes(data)

    def load(self,name=None,pin=None):
        name=name or Q.case_names(16)[0]
        c=Q.expected_case(16,json.loads((self.runs/name/'case.json').read_text())['eps'])
        return Q.load_reference(self.runs/name,c,self.manifest,pin or self.pin)

    def reseal(self,manifest):
        self.manifest.write_text(json.dumps(manifest,indent=1)+'\n')
        return Q.sha256(self.manifest)

    def test_full_snapshot_and_runtime_never_regenerates(self):
        d=Q.read_reference_manifest(self.manifest,self.pin)
        self.assertEqual(len(d['input_snapshot']),50)
        self.assertEqual(len(list(self.ref.glob('*.npy'))),4)
        self.assertTrue(self.report['test_only'])
        with patch.object(Q,'setup',side_effect=AssertionError('runtime regeneration forbidden')), \
                patch.object(Q,'binary_digest',return_value=Q.EXE_MD5):
            self.assertEqual(Q.verify_inputs(self.runs,self.manifest,self.pin,fresh=True)['N'],16)
            self.assertTrue(self.load()[2]['bit_equal'])

    def test_external_pin_and_manifest_alias_reject(self):
        for pin in ('0'*64,'invalid',None):
            with self.assertRaises(ValueError):Q.read_reference_manifest(self.manifest,pin)
        alias=self.root/'manifest_alias';alias.symlink_to(self.manifest)
        with self.assertRaises(ValueError):Q.read_reference_manifest(alias,self.pin)

    def test_test_grid_is_not_production_and_existing_trees_are_preserved(self):
        with patch.object(Q,'binary_digest',return_value=Q.EXE_MD5):
            with self.assertRaises(ValueError):Q.verify_inputs(self.runs,self.manifest,self.pin,production=True)
            with self.assertRaises(ValueError):Q.generate(self.runs,self.root/'newref',16)
        self.assertEqual(self.manifest.read_bytes(),self.original['ref/manifest.json'])
        with self.assertRaises(ValueError):
            Q.generate(Q.ROOT/'tests/SRMHD_COMP_ISOTH/runs/ot2d/early2b/forbidden_child',self.root/'x',16)

    def test_one_corrupt_case_does_not_break_other_case_binding(self):
        names=Q.case_names(16)
        (self.runs/names[0]/'nproc').write_text('8\n')
        with patch.object(Q,'binary_digest',return_value=Q.EXE_MD5):
            with self.assertRaises(ValueError):Q.verify_inputs(self.runs,self.manifest,self.pin)
        with self.assertRaises(ValueError):self.load(names[0])
        self.assertTrue(self.load(names[1])[2]['bit_equal'])

    def test_symlink_or_partial_output_rejects_freshness(self):
        p=self.runs/Q.case_names(16)[0]/'postcheck_2c.json'
        p.symlink_to(self.root/'must_not_create')
        with patch.object(Q,'binary_digest',return_value=Q.EXE_MD5):
            with self.assertRaises(ValueError):Q.verify_inputs(self.runs,self.manifest,self.pin,fresh=True)
        self.assertFalse((self.root/'must_not_create').exists())

    def test_actual_ic_change_even_resealed_input_hash_is_rejected(self):
        d=Q.read_reference_manifest(self.manifest,self.pin);name=Q.case_names(16)[0]
        p=self.runs/name/'ic/lnD.dat'
        u=np.frombuffer(p.read_bytes(),dtype='<c16').copy()
        u[0]=complex(np.nextafter(u[0].real,np.inf),u[0].imag)
        p.write_bytes(u.tobytes())
        d['input_snapshot'][name+'/ic/lnD.dat']=Q.md5(p)
        with self.assertRaisesRegex(ValueError,'bytewise'):self.load(pin=self.reseal(d))

    def test_signed_zero_reference_difference_remains_a_byte_failure(self):
        d=Q.read_reference_manifest(self.manifest,self.pin);name=Q.case_names(16)[0]
        desc=d['cases'][name]['reference'];file=self.ref/desc['filename']
        u=np.load(file,allow_pickle=False).copy();old=u.copy()
        sign=1. if np.signbit(u[3,0,0,0].real) else -1.
        u[3,0,0,0]=complex(math.copysign(0.,sign),u[3,0,0,0].imag)
        self.assertTrue(np.array_equal(u,old))
        self.assertNotEqual(u.tobytes(),old.tobytes())
        new=self.ref/('array_'+Q.array_sha(u)+'.npy')
        with new.open('wb') as f:np.save(f,u,allow_pickle=False)
        desc.update(filename=new.name,file_sha256=Q.sha256(new),array_byte_sha256=Q.array_sha(u))
        with self.assertRaisesRegex(ValueError,'bytewise'):self.load(pin=self.reseal(d))

    def test_npy_dtype_shape_nonfinite_and_unsafe_filename_reject(self):
        original=Q.read_reference_manifest(self.manifest,self.pin);name=Q.case_names(16)[0]
        desc=original['cases'][name]['reference'];u=np.load(self.ref/desc['filename'],allow_pickle=False)
        bad=u.copy();bad.flat[0]=np.nan
        for a in (u.astype('complex64'),u[:1],bad):
            d=copy.deepcopy(original);rec=d['cases'][name]['reference'];p=self.ref/rec['filename']
            with p.open('wb') as f:np.save(f,a,allow_pickle=False)
            rec['file_sha256']=Q.sha256(p)
            with self.assertRaises(ValueError):self.load(pin=self.reseal(d))
        d=copy.deepcopy(original);d['cases'][name]['reference']['filename']='../outside.npy'
        with self.assertRaises(ValueError):Q.read_reference_manifest(self.manifest,self.reseal(d))


if __name__=='__main__':unittest.main(verbosity=2)
