"""Pure comparisons of recovered OT2D primitive fields; no I/O or evolution.

Every q/delta argument is a dict with exactly lnrho (N,2,N), velocity and
magnetic (3,N,2,N), finite real values, in array order (x,z,y). The caller
supplies ln(rho), v/epsilon and B/(epsilon*sqrt(h)) for SR, and the matched
parent primitives. This module neither recovers nor rescales those fields.

field_difference(a,b) returns raw a-b. field_norms(q) returns per-field
{normalization,L2,Linf,components}; component keys are scalar or x/y/z.
L2 is sqrt(mean(f^2)) or sqrt(mean(sum_components(f^2))); Linf is max abs
or max vector length. All components use their field's fixed scale 1,1,
sqrt(.6), including initially zero z components. RMS uses scaled sums to
avoid squaring tiny signals directly; there is no signal cutoff.
Calculations use float64. Metrics outside its finite representable range
raise ValueError rather than returning an overflow/underflow artifact.

epsilon_report(hi,lo) assumes epsilon_hi=.1,epsilon_lo=.05 and returns
classification=reported_only and fields[key] with norm_hi,norm_lo,R,p,
scaled_residual and components. R,p,residual are the primary L2 values;
by_norm contains both L2 and Linf versions. R=D_hi/D_lo, p=log2(R), and the residual
is ||hi-4lo||/(4||lo||), using the field L2 norm. A zero denominator gives
None, never a pass; p is also None for a zero numerator. No uncertainty,
asymptotic claim, tolerance, or scientific acceptance gate is inferred.

common_projection(q,coarse_N=128,target_N=256) returns (projected,detail).
source_N and target_N must both be >=coarse_N. It averages z (kz=0), uses
full complex FFT2/N^2 coefficients, and keeps integer modes satisfying
3|kx|<coarse_N and 3|ky|<coarse_N for every field, including unfiltered
lnrho. Both inputs of a spatial comparison must use the same parameters.
Integer indices modulo N map modes, without floating-point fftfreq tests.
The target is the periodic grid x,y=2*pi*j/target_N; its Linf is a discrete
maximum, not a continuous-space bound.

detail contains source_N/coarse_N/target_N, signed integer modes and
per-field normalized coefficients (modes ordered increasingly), Parseval
L2 and component L2, full/projected/removed-tail/z-nonuniform norms,
removed-tail Parseval L2 (including kz!=0), and discarded imaginary Linf.
Complex coefficient arrays are intentional: this is a numerical core,
not a JSON format. Tails and z nonuniformity are recorded, not accepted or
silently discarded. Spatial sensitivity includes any change of hyper.
"""
import math

import numpy as np

FIELDS = ('lnrho', 'velocity', 'magnetic')
NORMALIZATION = dict(lnrho=1.0, velocity=1.0, magnetic=math.sqrt(0.6))


def _validate(q):
    if not isinstance(q, dict) or set(q) != set(FIELDS):
        raise ValueError('fields must be exactly lnrho, velocity and magnetic')
    arrays = {}
    for key in FIELDS:
        a = np.asarray(q[key])
        if a.dtype.kind not in 'iuf' or not np.isrealobj(a):
            raise ValueError(key+' must be real numeric values')
        a = np.asarray(a, dtype=float)
        if not np.isfinite(a).all():
            raise ValueError(key+' must be finite')
        arrays[key] = a
    shape = arrays['lnrho'].shape
    if len(shape) != 3 or shape[0] < 1 or shape[1] != 2 or shape[2] != shape[0]:
        raise ValueError('lnrho must have shape (N,2,N)')
    for key in FIELDS[1:]:
        if arrays[key].shape != (3,)+shape:
            raise ValueError(key+' must have shape (3,N,2,N)')
    return arrays, shape[0]


def _sum_l2(a, denominator=1):
    """sqrt(sum |a|^2 / denominator), scaled before squaring."""
    with np.errstate(over='ignore', invalid='ignore'):
        mag = np.abs(a)
    if not np.isfinite(mag).all():
        raise ValueError('norm magnitude is not finite and representable')
    scale = float(mag.max())
    if scale == 0:
        return 0.0
    value = scale*math.sqrt(float(np.sum((mag/scale)**2))/denominator)
    if not math.isfinite(value) or value == 0:
        raise ValueError('nonzero norm is not finite and representable')
    return value


def _pair(a, vector, scale):
    size = a[0].size if vector else a.size
    l2 = _sum_l2(a, size)/scale
    if vector:
        peak = float(np.abs(a).max())
        linf = 0.0 if peak == 0 else peak*float(np.sqrt(np.sum((a/peak)**2, axis=0)).max())/scale
    else:
        linf = float(np.abs(a).max())/scale
    if not (math.isfinite(l2) and math.isfinite(linf)):
        raise ValueError('normalized norm is not finite and representable')
    return dict(L2=l2, Linf=linf)


def _norms(a, vector, scale):
    rec = dict(normalization=scale, **_pair(a, vector, scale))
    rec['components'] = {axis: _pair(a[i], False, scale) for i, axis in enumerate(('x', 'y', 'z'))} \
        if vector else dict(scalar=_pair(a, False, scale))
    return rec


def field_difference(q_a, q_b):
    a, na = _validate(q_a)
    b, nb = _validate(q_b)
    if na != nb:
        raise ValueError('field grids must match')
    with np.errstate(over='ignore', invalid='ignore'):
        delta = {key: a[key]-b[key] for key in FIELDS}
    _validate(delta)
    return delta


def field_norms(q):
    arrays, _ = _validate(q)
    return {key: _norms(arrays[key], key != 'lnrho', NORMALIZATION[key]) for key in FIELDS}


def _ratio(hi, lo, vector, scale):
    nh, nl = _pair(hi, vector, scale), _pair(lo, vector, scale)
    # Scale BOTH fields before subtracting. Even hi/4-lo can overflow for
    # finite opposite-sign fields, while their relative residual is small.
    # The common amplitude and field normalization cancel in this ratio.
    amplitude = max(float(np.abs(hi).max()), float(np.abs(lo).max()))
    scaled_hi = hi/amplitude if amplitude else np.zeros_like(hi)
    scaled_lo = lo/amplitude if amplitude else np.zeros_like(lo)
    residual_norms = _pair(scaled_hi*0.25-scaled_lo, vector, 1.0)
    denominator_norms = _pair(scaled_lo, vector, 1.0)
    reports = {}
    for norm in ('L2', 'Linf'):
        if nl[norm] == 0:
            ratio = order = residual = None
        else:
            ratio = nh[norm]/nl[norm]
            if not math.isfinite(ratio) or (nh[norm] > 0 and ratio == 0):
                raise ValueError('nonzero norm ratio is not finite and representable')
            order = (math.log(nh[norm])-math.log(nl[norm]))/math.log(2) if nh[norm] > 0 else None
            if denominator_norms[norm] == 0:
                raise ValueError('scaled residual denominator is not representable')
            residual = residual_norms[norm]/denominator_norms[norm]
            if not math.isfinite(residual) or (residual_norms[norm] > 0 and residual == 0):
                raise ValueError('nonzero scaled residual is not finite and representable')
        reports[norm] = dict(R=ratio, p=order, scaled_residual=residual)
    return dict(norm_hi=nh, norm_lo=nl, by_norm=reports, **reports['L2'])


def epsilon_report(delta_hi, delta_lo):
    hi, nh = _validate(delta_hi)
    lo, nl = _validate(delta_lo)
    if nh != nl:
        raise ValueError('epsilon difference grids must match')
    fields = {}
    for key in FIELDS:
        vector, scale = key != 'lnrho', NORMALIZATION[key]
        rec = _ratio(hi[key], lo[key], vector, scale)
        rec['normalization'] = scale
        rec['components'] = {axis: _ratio(hi[key][i], lo[key][i], False, scale)
                             for i, axis in enumerate(('x', 'y', 'z'))} if vector else \
            dict(scalar=_ratio(hi[key], lo[key], False, scale))
        fields[key] = rec
    return dict(classification='reported_only', epsilon_hi=0.1, epsilon_lo=0.05, fields=fields)


def _grid_size(n, label):
    if isinstance(n, bool) or not isinstance(n, (int, np.integer)) or n < 1:
        raise ValueError(label+' must be a positive integer')
    return int(n)


def _restore(coeff, amplitude, n):
    if amplitude == 0:
        return np.zeros(coeff.shape, dtype=complex)
    return np.fft.ifft2(coeff/amplitude, axes=(-2, -1))*n*n*amplitude


def common_projection(q, coarse_N=128, target_N=256):
    arrays, source_N = _validate(q)
    coarse_N, target_N = _grid_size(coarse_N, 'coarse_N'), _grid_size(target_N, 'target_N')
    if source_N < coarse_N or target_N < coarse_N:
        raise ValueError('source_N and target_N must both be at least coarse_N')
    kmax = (coarse_N-1)//3
    modes = np.arange(-kmax, kmax+1, dtype=int)
    src, dst = modes % source_N, modes % target_N
    projected, detail_fields = {}, {}
    for key in FIELDS:
        a, scale = arrays[key], NORMALIZATION[key]
        vector = key != 'lnrho'
        amplitude = float(np.abs(a).max())
        # Scale before FFT and z averaging: preserve tiny signals and avoid
        # overflow of the unnormalized FFT or of the sum of the two planes.
        normalized = a/amplitude if amplitude else np.zeros_like(a)
        mean = np.mean(normalized, axis=-2)
        coeff = np.fft.fft2(mean, axes=(-2, -1))/(source_N*source_N)*amplitude
        kept = coeff[..., src[:, None], src[None, :]].copy()
        target = np.zeros(a.shape[:-3]+(target_N, target_N), dtype=complex)
        target[..., dst[:, None], dst[None, :]] = kept
        target_plane = _restore(target, amplitude, target_N)
        projected[key] = np.repeat(np.expand_dims(target_plane.real, axis=-2), 2, axis=-2)
        source = np.zeros_like(coeff)
        source[..., src[:, None], src[None, :]] = kept
        source_plane = _restore(source, amplitude, source_N)
        source_field = np.expand_dims(source_plane.real, axis=-2)
        tail = a-source_field
        zdev = (normalized-np.expand_dims(mean, axis=-2))*amplitude
        outside = coeff-source
        removed_l2 = math.hypot(_sum_l2(outside), _sum_l2(zdev, a[0].size if vector else a.size))/scale
        detail_fields[key] = dict(
            coefficients=kept, normalization=scale, parseval_L2=_sum_l2(kept)/scale,
            parseval_components_L2={axis: _sum_l2(kept[i])/scale for i, axis in enumerate(('x', 'y', 'z'))}
            if vector else dict(scalar=_sum_l2(kept)/scale),
            full_norms=_norms(a, vector, scale), projected_norms=_norms(projected[key], vector, scale),
            removed_tail_norms=_norms(tail, vector, scale), removed_tail_parseval_L2=removed_l2,
            z_nonuniform_norms=_norms(zdev, vector, scale),
            imaginary_Linf=_pair(target_plane.imag, vector, scale)['Linf'])
    _validate(projected)
    detail = dict(source_N=source_N, coarse_N=coarse_N, target_N=target_N,
                  mode_rule='kz=0; 3*abs(kx)<coarse_N and 3*abs(ky)<coarse_N',
                  modes_x=modes.copy(), modes_y=modes.copy(), coefficient_normalization='FFT2/N^2',
                  classification='reported_only', fields=detail_fields)
    return projected, detail
