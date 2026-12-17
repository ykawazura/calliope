#!/usr/bin/env python3
"""A0: the Fortran recovery (src/model/SRMHD_COMP_ISOTH/srmhd_recovery.F90) against the mpmath reference.

    python3 -m unittest test_recovery_fortran        (needs gfortran; builds in a temporary directory)

Criteria (README, A0, fixed before the first run): for every state of srmhd_ref.write_vectors
(special states + 300 random states), status ok, nit <= 30, and the relative errors of rho, u = W v
and d rho/d(D, S, B) at most 32 eps kappa with kappa = 1 + B^2/Z (the condition number of S_par
computed from S when B^2 >> Z). The lab-frame energy En = w W^2 - p + (E^2 + B^2)/2 (energy_point) and
dEn/d(D, S, B) (dE_dU_point) are compared in the same way with the mpmath values (primitive form of En,
central differences at 60 digits), with the same bound 32 eps kappa. Failure injection returns the expected status for each case and
its report line carries the step, time, indices, coordinates, status, D, S and B.
Both -O0 -fcheck=all and -O3 -ffast-math builds are tested (the non-finite check uses the bits).
"""
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent / 'ref'))
import srmhd_ref as R  # noqa: E402

MODULE = ROOT / 'src' / 'model' / 'SRMHD_COMP_ISOTH' / 'srmhd_recovery.F90'
DRIVER = HERE / 'recovery_driver.F90'
EPS = np.finfo(float).eps
FLAGS = {'debug': ['-O0', '-g', '-fcheck=all', '-Wall', '-Wextra', '-std=f2018'],
         'fast': ['-O3', '-ffast-math', '-march=native']}
N_RANDOM = 300
EXPECTED_INJECT = ['bad_input', 'bad_input', 'bad_input', 'bad_input', 'bad_input', 'no_convergence',
                   'superluminal', 'ok']


def compare_vectors(ref, out):
    """Apply the A0 criteria to driver output OUT for the vectors REF (both from np.loadtxt).
    Returns (worst, problems): worst[k] = max err/(eps kappa) of k in rho, u, drho, En, dEn, and the
    list of the violated criteria (empty if all hold)."""
    problems = []
    if len(ref) != len(out):
        return {}, ['%d reference states but %d output lines' % (len(ref), len(out))]
    worst = dict(rho=0.0, u=0.0, drho=0.0, En=0.0, dEn=0.0)
    for r, o in zip(ref, out):
        th, D, B = r[0], r[1], r[5:8]
        rho_ref, u_ref, drho_ref = r[8], r[9:12], r[13:20]
        en_ref, de_ref = r[20], r[21:28]
        rho, u, nit, status, drho = o[0], o[1:4], int(o[5]), int(o[7]), o[8:15]
        en, de = o[15], o[16:23]
        if status != 0:
            problems.append('status %d at %s' % (status, r[:8]))
        if nit > 30:
            problems.append('nit %d at %s' % (nit, r[:8]))
        W = np.sqrt(1 + o[4])
        kappa = 1 + B @ B/(R.enthalpy(th)*D*W)
        e_rho = abs(rho - rho_ref)/rho_ref/(EPS*kappa)
        e_u = np.linalg.norm(u - u_ref)/max(np.linalg.norm(u_ref), 1e-300)/(EPS*kappa)
        e_d = np.max(np.abs(drho - drho_ref))/np.max(np.abs(drho_ref))/(EPS*kappa)
        e_en = abs(en - en_ref)/en_ref/(EPS*kappa)
        e_de = np.max(np.abs(de - de_ref))/np.max(np.abs(de_ref))/(EPS*kappa)
        for k, val in (('rho', e_rho), ('u', e_u), ('drho', e_d), ('En', e_en), ('dEn', e_de)):
            worst[k] = max(worst[k], val)
    for k, val in worst.items():
        if not val <= 32.0:
            problems.append('%s: max err/(eps kappa) = %g > 32' % (k, val))
    return worst, problems


def summary_line(name, worst, out):
    nits = out[:, 5]
    return ('[%s] %d states: max err/(eps kappa) rho %.3g, u %.3g, drho %.3g, En %.3g, dEn %.3g; '
            'nit max %d, mean %.2f' % (name, len(out), worst['rho'], worst['u'], worst['drho'], worst['En'],
                                      worst['dEn'], nits.max(), nits.mean()))


def inject_problems(lines):
    """Apply the A0 criteria to the lines of 'recovery_driver inject'; returns the violated ones."""
    if len(lines) != len(EXPECTED_INJECT):
        return ['%d lines, expected %d' % (len(lines), len(EXPECTED_INJECT))]
    problems = []
    for line, want in zip(lines, EXPECTED_INJECT):
        f = line.split()
        ok = (len(f) == 9 + 1 + 9                                  # status, nit, res D S(3) B(3) y
              and f[8] == want and f[0] == '7' and float(f[1]) == 0.25    # status, step, time
              and f[2:5] == ['3', '4', '5']                              # global indices
              and [float(x) for x in f[5:8]] == [0.1, 0.2, 0.3])         # coordinates
        if not ok:
            problems.append('expected %s: %s' % (want, line))
    if not problems and float(lines[0].split()[11]) != -1.0:       # D of the first case
        problems.append('D of the first case: %s' % lines[0])
    return problems


@unittest.skipIf(shutil.which('gfortran') is None, 'gfortran not found')
class FortranRecoveryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.dir = Path(cls.tmp.name)
        cls.vectors = cls.dir / 'vectors.txt'
        R.write_vectors(str(cls.vectors), N_RANDOM)
        cls.exe, cls.build_log = {}, {}
        for name, flags in FLAGS.items():
            b = cls.dir / name
            b.mkdir()
            cmd = ['gfortran', *flags, '-J', str(b), str(MODULE), str(DRIVER), '-o', str(b / 'driver')]
            p = subprocess.run(cmd, capture_output=True, text=True)
            cls.build_log[name] = p.stdout + p.stderr
            if p.returncode != 0:
                raise RuntimeError('build %s failed:\n%s' % (name, cls.build_log[name]))
            cls.exe[name] = b / 'driver'

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def run_vectors(self, name):
        out = self.dir / ('out_%s.txt' % name)
        subprocess.run([str(self.exe[name]), 'vectors', str(self.vectors), str(out)], check=True,
                       capture_output=True)
        return np.loadtxt(self.vectors), np.loadtxt(out)

    def check_vectors(self, name):
        ref, out = self.run_vectors(name)
        worst, problems = compare_vectors(ref, out)
        self.assertEqual(problems, [], name)
        print('\n' + summary_line(name, worst, out))

    def test_vectors_debug(self):
        self.check_vectors('debug')

    def test_vectors_fast(self):
        self.check_vectors('fast')

    def check_inject(self, name):
        out = self.dir / ('inject_%s.txt' % name)
        subprocess.run([str(self.exe[name]), 'inject', str(out)], check=True, capture_output=True)
        self.assertEqual(inject_problems(out.read_text().splitlines()), [], name)

    def test_inject_debug(self):
        self.check_inject('debug')

    def test_inject_fast(self):
        self.check_inject('fast')

    def test_build_has_no_warnings_in_module(self):
        log = self.build_log['debug']
        lines = [s for s in log.splitlines() if 'srmhd_recovery.F90' in s]
        self.assertEqual(lines, [], log)


if __name__ == '__main__':
    unittest.main()
