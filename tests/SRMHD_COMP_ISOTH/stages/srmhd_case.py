#!/usr/bin/env python3
"""Generate calliope.in for SRMHD_COMP_ISOTH test cases (the form of tests/MHD_COMP_ISOTH/stages/isoth_case.py).

    from srmhd_case import write_case
    write_case('tests/SRMHD_COMP_ISOTH/runs/a1/x', nproc=1, box=dict(nlx=32),
               time=dict(dt=0.05, nstep=200), phys=dict(theta=1.0), ic=('restart', {}))

Each keyword (box, time, phys, num, sr_diag, diag, ...) overrides entries of the corresponding namelist
below. Values are written verbatim, so strings must carry their own quotes. Python bools become T/F.

The model reads its own groups strictly (params.F90): a variable it does not have stops the run, and the
groups &shock_parameters, &svv_parameters and &isoth_diagnostics of MHD_COMP_ISOTH are refused. v1 has no
NetCDF time series, 2D cuts, k_par, SF2 or transfer output (diagnostics.F90 stops if their interval is
positive), so write_intvl and write_intvl_2D are 0.
"""
import os
import copy

DEFAULTS = {
    'mpi_settings':           dict(dim_decomp=2),
    'box_parameters':         dict(lx=1.0, ly=1.0, lz=1.0, nlx=32, nly=2, nlz=2, pruned=False),
    'time_parameters':        dict(dt=1e-3, nstep=1000, cfl=0.5, reset_method="'stop'", increase_dt=1e10),
    'scheme_parameters':      dict(time_step_scheme="'eSSPIFRK3'"),
    'operation_parameters':   dict(nonlinear=True),
    'physical_parameters':    dict(theta=1.0, nu=0.0, nu_h=0.0, nu_h_exp=4, eta=0.0, eta_h=0.0, eta_h_exp=4,
                                   lmd=0.0, lmd_h=0.0, lmd_h_exp=4, shear=False, q=0.0),
    'numerics_parameters':    dict(filter_lnD=False, filter_mom=True, filter_mag=True, s_abort=100.0,
                                   debug_nan_step=-1, rec_tol=1e-14, rec_maxit=100),
    'srmhd_diagnostics':      dict(write_intvl_cons=0.0, budget=True),
    'force':                  dict(driven=False),
    # below the 30 min of A_dev, so that a long run ends by itself (exit_status "incomplete")
    'terminate':              dict(max_wall_time=0.45, terminate_file_name="'terminate'"),
    'diagnostics_parameters': dict(write_intvl=0.0, write_intvl_2D=0.0, write_intvl_3D=0.0),
    'restart_parameters':     dict(save_restart_intvl=1e10, restart_dir="'./restart/'"),
}

# short keyword -> namelist
ALIAS = {
    'mpi': 'mpi_settings', 'box': 'box_parameters', 'time': 'time_parameters',
    'scheme': 'scheme_parameters', 'op': 'operation_parameters', 'phys': 'physical_parameters',
    'num': 'numerics_parameters', 'sr_diag': 'srmhd_diagnostics',
    'force': 'force', 'term': 'terminate', 'diag': 'diagnostics_parameters',
    'restart': 'restart_parameters',
}

# init_type -> namelist of its parameters (fields.F90 of the model has 'zero' and 'restart' only)
IC_NML = {'zero': None, 'restart': None}


def fmt(v):
    if hasattr(v, 'item') and not isinstance(v, (list, tuple, str)):
        # numpy scalar: numpy >= 2 gives repr 'np.float64(x)', which the namelist read rejects
        v = v.item()
    if isinstance(v, bool):
        return 'T' if v else 'F'
    if isinstance(v, float):
        return repr(v).replace('e', 'd') if 'e' in repr(v) else repr(v) + 'd0'
    if isinstance(v, (list, tuple)):
        return ' '.join(fmt(x) for x in v)
    return str(v)


def render(nml):
    lines = []
    for name, entries in nml.items():
        lines.append('&' + name)
        for k, v in entries.items():
            lines.append('  %s = %s' % (k, fmt(v)))
        lines.append('/')
    return '\n'.join(lines) + '\n'


def make_nml(ic=('zero', {}), **kw):
    nml = copy.deepcopy(DEFAULTS)
    for key, over in kw.items():
        nml[ALIAS.get(key, key)].update(over)
    init_type, params = ic
    nml['initial_condition'] = dict(init_type="'%s'" % init_type)
    if IC_NML[init_type] is not None:
        nml[IC_NML[init_type]] = dict(params)
    return nml


def write_case(path, nproc=1, header='', **kw):
    os.makedirs(path, exist_ok=True)
    with open(os.path.join(path, 'calliope.in'), 'w') as f:
        if header:
            f.write(''.join('! %s\n' % l for l in header.splitlines()))
        f.write(render(make_nml(**kw)))
    with open(os.path.join(path, 'nproc'), 'w') as f:
        f.write('%d\n' % nproc)
    return path
