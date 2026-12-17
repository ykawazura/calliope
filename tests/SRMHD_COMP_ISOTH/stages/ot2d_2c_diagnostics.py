"""Pure, reported-only diagnostics for the OT2D 2c pilot.

No recovery, filtering, evolution, file I/O or scientific acceptance test.
Fields are actual recovered rho, W, ln(rho), v/epsilon and
B/(epsilon*sqrt(h)), in real-array order (x,z,y).  Energies use the full
box volume (2*pi)^3.  Each z plane contributes its power BEFORE averaging.
All square Fourier modes, including the corner modes and k=0, are retained.
"""
import math

import numpy as np

import ot2d_compare as C

VOLUME = (2*math.pi)**3
PARSEVAL_TOL = 1e-12
FIELD_KEYS = frozenset(('rho', 'W', 'lnrho', 'velocity', 'magnetic'))
RATE_COLUMNS = {
    'mass_actual': 3, 'mass_nonlinear_including_reg': 4,
    'mass_hyper': 5, 'mass_time_residual': 6,
    'energy_actual': 7, 'energy_nonlinear_including_reg': 8,
    'heat_bath': 9, 'res_N_including_reg': 10,
    'energy_hyper': 11, 'energy_time_residual': 12,
    'momentum_x_actual': 13, 'momentum_y_actual': 14, 'momentum_z_actual': 15,
    'heat_bath_momentum_x': 16, 'heat_bath_momentum_y': 17,
    'heat_bath_momentum_z': 18, 'energy_reg': 21, 'mass_reg': 22,
}


def _array(value, label):
    a = np.asarray(value)
    if a.dtype != np.dtype('float64') or not np.isrealobj(a):
        raise ValueError(label+' must be real float64')
    if not np.isfinite(a).all():
        raise ValueError(label+' must be finite')
    return a


def _finite(value, label):
    value = float(value)
    if not math.isfinite(value):
        raise ValueError(label+' is not finite and representable')
    return value


def _fields(fields):
    if not isinstance(fields, dict) or set(fields) != FIELD_KEYS:
        raise ValueError('fields must be exactly rho,W,lnrho,velocity,magnetic')
    a = {key: _array(fields[key], key) for key in FIELD_KEYS}
    shape = a['rho'].shape
    if len(shape) != 3 or shape[0] < 2 or shape[0] % 2 or shape != (shape[0], 2, shape[0]):
        raise ValueError('scalar fields must have shape (N,2,N) with even N >= 2')
    for key in ('W', 'lnrho'):
        if a[key].shape != shape:
            raise ValueError(key+' has the wrong shape')
    for key in ('velocity', 'magnetic'):
        if a[key].shape != (3,)+shape:
            raise ValueError(key+' has the wrong vector shape')
    if not np.all(a['rho'] > 0):
        raise ValueError('rho must be positive')
    if not np.all(a['W'] >= 1):
        raise ValueError('W must be at least one')
    return a, shape[0]


def _spectrum(a, shell, nshell, n):
    """Plane powers averaged over z, integrated over the full box volume."""
    amplitude = float(np.abs(a).max())
    normalized = a/amplitude if amplitude else np.zeros_like(a)
    coeff = np.fft.fft2(normalized, axes=(1, 3))/(n*n)
    # component,x,z,y -> x,y.  No mean of fields or amplitudes over z.
    power = np.mean(np.sum(np.abs(coeff)**2, axis=0), axis=1)
    shell_normalized = np.bincount(shell.ravel(), weights=power.ravel(), minlength=nshell)
    mean_square = float(np.mean(np.sum(normalized*normalized, axis=0)))
    spectrum = ((VOLUME*.5)*shell_normalized*amplitude)*amplitude
    real_energy = _finite(((VOLUME*.5)*mean_square*amplitude)*amplitude, 'real-space energy')
    if amplitude > 0 and real_energy == 0:
        raise ValueError('nonzero energy is not representable')
    if not np.isfinite(spectrum).all():
        raise ValueError('shell energies are not finite and representable')
    spectral_energy = _finite(np.sum(spectrum), 'shell energy sum')
    error = abs(spectral_energy-real_energy)
    relative = error/real_energy if real_energy else 0.0
    passed = relative <= PARSEVAL_TOL
    if not passed:
        raise ValueError('Parseval output-integrity check failed')
    return spectrum, real_energy, dict(real_integral=real_energy, shell_sum=spectral_energy,
                                      relative_error=relative, pass_=passed)


def diagnose_frame(fields):
    """Return (JSON report, compact numeric arrays); never modify fields.

    W is already recovered; scaled velocity is NOT a physical c=1 velocity,
    so this function does not impose |v/epsilon|<1 or recover W from it.
    Native recovery and native-state validity are the caller's prerequisites.
    """
    a, n = _fields(fields)
    q = {key: a[key] for key in C.FIELDS}
    try:
        with np.errstate(over='raise', invalid='raise', divide='raise'):
            # Exact signed integer FFT modes for the even grids of the pilot.
            modes = np.arange(n, dtype=np.int64)
            modes = np.where(modes < n//2, modes, modes-n)
            radius = np.hypot(modes[:, None], modes[None, :])
            shell = np.floor(radius+.5).astype(np.int64)
            nshell = math.ceil(math.sqrt(2)*n/2)+1
            ek, kinetic, pk = _spectrum(np.sqrt(a['rho'])[None, ...]*a['velocity'], shell, nshell, n)
            eb, magnetic, pb = _spectrum(a['magnetic'], shell, nshell, n)
            zdev = {}
            for key, value in q.items():
                # Scaling avoids overflow in the two-plane mean.
                peak = float(np.abs(value).max())
                norm = value/peak if peak else np.zeros_like(value)
                zdev[key] = (norm-np.mean(norm, axis=-2, keepdims=True))*peak
            norms = C.field_norms(q)
            znorms = C.field_norms(zdev)
            logrho_error = _finite(np.max(np.abs(a['lnrho']-np.log(a['rho']))), 'lnrho consistency')
    except (FloatingPointError, OverflowError) as err:
        raise ValueError('frame diagnostics are not finite and representable') from err
    report = dict(
        schema='ot2d-2c-frame-diagnostics-v1', classification='reported_only',
        scientific_verdict='not_assessed', N=n, volume=VOLUME,
        E_Khat=kinetic, E_Bhat=magnetic,
        rho_min=float(a['rho'].min()), rho_max=float(a['rho'].max()),
        W_min=float(a['W'].min()), W_max=float(a['W'].max()),
        lnrho_logrho_max_abs=logrho_error, field_norms=norms, z_nonuniform_norms=znorms,
        parseval=dict(tolerance=PARSEVAL_TOL, interpretation='operational output integrity only',
                      kinetic=pk, magnetic=pb),
        k_eff=dict(status='not_available', reason='same-epsilon N/2N pair is absent in the N128-only pilot'),
        definitions=dict(
            fields='actual recovered rho,W,lnrho; velocity=v/epsilon; magnetic=B/(epsilon*sqrt(h))',
            energies='E_Khat=V/2 mean(rho*|velocity|^2); E_Bhat=V/2 mean(|magnetic|^2); not SR lab energy',
            spectra='FFT2/N^2 per z plane of sqrt(rho)*velocity and magnetic; sum all three component powers, average z, multiply V/2',
            shells='nearest integer radius floor(|k|+.5); all square modes including k=0 and |k|>N/2; no filter/projection',
            norms='fixed scales 1,1,sqrt(.6) for lnrho,velocity,magnetic; vector L2/Linf include all components',
            z_nonuniformity='field minus its two-plane mean; reported only, not a smoothness or resolution gate',
            limitations='single N and single time step; no convergence, entropy, or scientific precision acceptance'))
    arrays = dict(shell_k=np.arange(nshell, dtype=np.int64), E_Khat_shell=ek, E_Bhat_shell=eb)
    return report, arrays


def budget_diagnostics(budget, cons):
    """Report native signed budget columns, without a scientific sign gate.

    Weighted sums use the table's left-labelled step and its dt. Native rates
    already contain the RK stage weights. These sums are not a replacement
    native evolution or an independent RK closure/accuracy proof.
    """
    b, c = _array(budget, 'budget'), _array(cons, 'cons')
    if b.ndim != 2 or b.shape[1] != 22 or len(b) == 0:
        raise ValueError('budget must have n>0 rows and 22 columns')
    if c.ndim != 2 or c.shape != (len(b)+1, 27):
        raise ValueError('cons must have n+1 rows and 27 columns')
    if not np.all(b[:, 1] > 0):
        raise ValueError('budget dt must be positive')
    rates, sums = {}, {}
    try:
        with np.errstate(over='raise', invalid='raise', divide='raise'):
            for name, column in RATE_COLUMNS.items():
                values = b[:, column-1]
                rates[name] = dict(column=column, minimum=float(values.min()), maximum=float(values.max()))
                sums[name] = _finite(np.sum(values*b[:, 1]), name+' weighted sum')
            residual = b[:, 9]-b[:, 20]
            rates['res_N_minus_reg'] = dict(columns='10-21', minimum=float(residual.min()), maximum=float(residual.max()))
            sums['res_N_minus_reg'] = _finite(np.sum(residual*b[:, 1]), 'res_N_minus_reg weighted sum')
            dm, de = _finite(c[-1, 2]-c[0, 2], 'mass change'), _finite(c[-1, 7]-c[0, 7], 'energy change')
            changes = dict(M_initial=float(c[0, 2]), M_final=float(c[-1, 2]), delta_M=dm,
                           relative_delta_M=_finite(dm/c[0, 2], 'relative mass change') if c[0, 2] != 0 else None,
                           E_initial=float(c[0, 7]), E_final=float(c[-1, 7]), delta_E=de,
                           sum_actual_mass_minus_delta_M=_finite(sums['mass_actual']-dm, 'mass closure difference'),
                           sum_actual_energy_minus_delta_E=_finite(sums['energy_actual']-de, 'energy closure difference'))
    except (FloatingPointError, OverflowError) as err:
        raise ValueError('budget diagnostics are not finite and representable') from err
    return dict(schema='ot2d-2c-budget-diagnostics-v1', classification='reported_only', scientific_verdict='not_assessed',
                rows=len(b), rates=rates, weighted_sums=sums, mass_and_energy_changes=changes,
                definitions=dict(
                    time='native SR time; no epsilon rescaling of rates or integration time',
                    quadrature='sum of each left-labelled step rate times its dt; rates already native RK-stage weighted; no independent RK closure proof',
                    energy_decomposition='heat_bath + res_N_minus_reg + energy_reg + energy_hyper + energy_time_residual; reg counted once',
                    mass_decomposition='mass_nonlinear_including_reg + mass_hyper + mass_time_residual; mass_reg is already in nonlinear',
                    signs='all signed rates and sums retained; no eps_reg sign or energy-monotonicity acceptance',
                    entropy='no entropy-stability claim; no physical/scientific error threshold applied',
                    closure='actual rates are native finite differences; their telescoping sum is primarily an output-consistency identity'))
