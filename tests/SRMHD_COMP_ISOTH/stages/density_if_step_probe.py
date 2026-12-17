"""Allocation-only IF-partition one-step diagnostic; exact gates and bounded workers.

No scientific module is imported by metadata/prepare orchestration.
"""
import argparse
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path, PurePosixPath
import platform
import re
import shutil
import signal
import sys
import time
import copy
import shlex

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
SPEC=HERE/'density_if_step_probe_spec.json'
SPEC_SHA256='de4094570b65790816f434cf6c9f8a5656ae8bdfd215034a755f34bb968c9a02'
SUMMARY='summary_density_if_step_probe.json'
POSTCHECK='postcheck_density_if_step_probe.json'
NAMES=('compatibility','uniform','real_nyquist','raw_projection','mature','saved_Q_n1','entry_a1_n1','entry_ahalf_n1','entry_a0_n1')


def need(ok,message):
    if not ok:raise ValueError(message)


def plain(path):
    p=Path(os.path.abspath(path));need(not any(q.is_symlink() for q in (p,*p.parents)),'aliased artifact path');return p


def relative(name):
    need(type(name) is str and '\\' not in name,'invalid relative path');p=PurePosixPath(name)
    need(bool(p.parts) and p.as_posix()==name and not p.is_absolute() and '..' not in p.parts,'unsafe relative path');return p


def descriptor(path):
    p=plain(path);need(p.is_file(),'regular file required');a=hashlib.sha256();b=hashlib.md5();size=0
    with p.open('rb') as f:
        for chunk in iter(lambda:f.read(1<<20),b''):a.update(chunk);b.update(chunk);size+=len(chunk)
    return dict(size_bytes=size,sha256=a.hexdigest(),md5=b.hexdigest())


def normalized(d):return dict(size_bytes=d.get('size_bytes',d.get('size')),sha256=d['sha256'],md5=d['md5'])


def finite(value):
    if type(value) is float:need(math.isfinite(value),'nonfinite JSON value')
    elif type(value) is dict:
        for v in value.values():finite(v)
    elif type(value) in (list,tuple):
        for v in value:finite(v)
    return value


def strict_json(path,pin=None):
    p=plain(path)
    if pin is not None:need(re.fullmatch('[0-9a-f]{64}',pin) is not None and descriptor(p)['sha256']==pin,'external JSON pin differs')
    def pairs(items):
        out={}
        for k,v in items:need(k not in out,'duplicate JSON key');out[k]=v
        return out
    data=json.loads(p.read_text(),object_pairs_hook=pairs,parse_constant=lambda x:(_ for _ in ()).throw(ValueError('nonfinite JSON')))
    need(type(data) is dict,'JSON object required');return finite(data)


def write_json(path,value):
    finite(value)
    with plain(path).open('x') as out:out.write(json.dumps(value,indent=2,sort_keys=True,allow_nan=False)+'\n')


def copy_new(source,target):
    source,target=plain(source),plain(target);need(source.is_file() and not target.exists(),'exclusive regular copy required')
    with source.open('rb') as a,target.open('xb') as b:shutil.copyfileobj(a,b)
    need(descriptor(source)==descriptor(target),'copied artifact differs')


def read_spec():return strict_json(SPEC,SPEC_SHA256)
def case_names():return list(NAMES)


def compute_guard(environ=None,system=None,isolated=None,no_bytecode=None,root=None,cwd=None):
    e=os.environ if environ is None else environ;r=plain(ROOT if root is None else root)
    need((sys.flags.isolated if isolated is None else isolated)==1 and bool(sys.dont_write_bytecode if no_bytecode is None else no_bytecode),'compute requires -I -B')
    need((platform.system() if system is None else system)=='Linux' and str(r)==read_spec()['remote_root'] and plain(Path.cwd() if cwd is None else cwd)==r,'dedicated allocated Linux root/cwd required')
    need(e.get('NSLOTS')=='4' and e.get('NHOSTS')=='1' and re.fullmatch('[1-9][0-9]*',e.get('JOB_ID','')),'allocated4slots/1host required')
    return r


def source_authority(path,pin):
    s=read_spec();sources=strict_json(path,pin);previous=s['previous_runtime_sources']
    need(len(previous)==392 and s['previous_runtime_source_count']==392 and s['runtime_source_count']==396 and len(sources)==396,'fixed392+4 runtime396 required')
    need(not set(previous)&set(s['new_exact_paths']) and set(sources)==set(previous)|set(s['new_exact_paths']),'source partition differs')
    need(all(sources[n]==h for n,h in previous.items()),'frozen previous392 changed')
    for n,h in sources.items():
        relative(n);need(type(h) is str and re.fullmatch('[0-9a-f]{64}',h) and Path(n).suffix.lower() not in ('.o','.mod','.a') and Path(n).name!='calliope','invalid runtime source leaf')
        need(descriptor(ROOT/n)['sha256']==h,'runtime source bytes changed')
    return sources



def load_helper():
    compute_guard();s=read_spec();rule=s['helper'];path=plain(ROOT/relative(rule['path']))
    need(descriptor(path)['sha256']==rule['sha256'],'immutable helper changed')
    sp=importlib.util.spec_from_file_location('_qcomponent_frozen_H',path);module=importlib.util.module_from_spec(sp);sp.loader.exec_module(module)
    return module


def authenticate_Q(s,H):
    """Read-only authority for old Q; its past default-only scope is retained."""
    snapshot={};a=s['q_authority'];origin,mf=H._dipp_origin(a,snapshot);records={}
    for name,d in a['selected_records'].items():
        path=H._dipp_bound_leaf(origin,mf,name,snapshot,d);records[name]=strict_json(path)
    sources=a['source_map'];need(len(sources)==332,'saved Q source332 required')
    for name in ('audit/copied_source_before.json','audit/copied_source_after_build.json','audit/copied_source_after.json'):
        need(records[name]==sources,'historical copied Q map differs')
    for name,pin in sources.items():
        path=H._dipp_bound_leaf(origin,mf,str(relative(a['source_prefix'])/relative(name)),snapshot)
        need(descriptor(path)['sha256']==pin,'saved Q source bytes differ')
    transform=records['audit/source_transform_receipt.json']
    need(transform['candidate_Q_sources']==sources and transform['pass_'] is True and transform['source_files']==332
        and transform['source_transformations']==2 and transform['restored_if_calls']==7
        and transform['source_contract_sha256']==a['source_contract_sha256'],'historical Q recipe differs')
    built=records[a['build_receipt']]
    need(built['pass_'] is True and built['default_only'] is True and built['source_files']==332
        and built['source_transformations']==2 and built['restored_if_calls']==7
        and built['source_contract_sha256']==a['source_contract_sha256']
        and built['compile_flags']==a['compile_flags'] and built['result']['status']==0
        and built['result']['timed_out'] is False,'historical Q build/scope differs')
    binary=H._dipp_bound_leaf(origin,mf,a['binary'],snapshot,a['binary_descriptor'])
    need(built['binary']['path']==str(binary) and normalized(built['binary'])==descriptor(binary)
        and os.access(binary,os.X_OK),'saved Q binary path/descriptor/permission differs')
    workflow=records[a['workflow']];summary=records[a['summary']];post=records[a['compatibility_post']]
    need(workflow['status']==0 and workflow['default_only'] is True and workflow['native_programs']==2
        and workflow['component_evaluations']==0 and summary['pass_'] is True
        and summary['old_failed_probe_verdict_preserved'] is True and summary['default_only'] is True
        and post['pass_'] is True and post['program_complete'] is True and post['normal_native_steps']==128
        and post['primary']['pass_'] is True,'historical Q default-only result differs')
    need(all(workflow[k] is True for k in ('runtime_sources_unchanged','copied_sources_unchanged',
        'copied_dependencies_unchanged','origin_selected_leaves_unchanged','new_binary_unchanged',
        'external_controls_unchanged','within_workflow_deadline')),'historical Q integrity differs')
    need(all(workflow.get(k)==mf[k] and summary.get(k)==mf[k] for k in ('source_commit','source_manifest_sha256')),'historical Q identity differs')
    need(set(post['primary']['observed'])==set(s['compatibility']['descriptors']) and all(
        normalized(d)==normalized(s['compatibility']['descriptors'][name]) for name,d in post['primary']['observed'].items()),'historical Q A11 differs')
    providers={}
    for name,rule in dict(compatibility=s['compatibility'],**s['fixture_authorities']).items():
        old,oldmf=H._dipp_origin(rule,snapshot);prefix=str(relative(rule['case_prefix']))
        H._dipp_bound_leaf(old,oldmf,prefix+'/calliope.in',snapshot,rule['calliope_in'])
        H._dipp_bound_leaf(old,oldmf,prefix+'/case.json',snapshot,rule['case_json'])
        need(len(s['fields'])==8 and set(rule['ic_descriptors'])==set(s['fields']),'exact IC8 required')
        for leaf,d in rule['ic_descriptors'].items():H._dipp_bound_leaf(old,oldmf,prefix+'/ic/'+leaf,snapshot,d)
        if name=='compatibility':
            need(len(rule['descriptors'])==11,'exact A11 required')
            for leaf,d in rule['descriptors'].items():need(normalized(oldmf['files'][prefix+'/'+leaf])==normalized(d),'A reference descriptor differs')
        providers[name]=(old,rule)
    for name,expected in s['dependencies'].items():
        resolved=Path(expected['reported_path']).resolve(strict=True)
        need(str(resolved)==expected['resolved_path'] and descriptor(resolved)==normalized(expected),'installed dependency differs')
        snapshot[str(resolved)]=descriptor(resolved)
    return binary,descriptor(binary),providers,snapshot


def compare_descriptors(run,rule,observed=None):
    if observed is None:observed={leaf:descriptor(plain(run)/relative(leaf)) for leaf in rule['descriptors']}
    need(type(observed) is dict and set(observed)==set(rule['descriptors']),'exact observed reference leaves required')
    mismatched=[leaf for leaf,d in observed.items() if d!=normalized(rule['descriptors'][leaf])]
    return dict(pass_=not mismatched,observed=observed,mismatched=mismatched,original_manifest_sha256=rule['manifest_sha256'],original_raw_outputs_reread=False,table_headers_included=True)

def admission(deadline,required):
    need(type(deadline) in (int,float) and math.isfinite(deadline) and type(required) is int and required>0,'invalid admission clock')
    need(deadline-time.monotonic()>required,'insufficient full remaining-matrix reservation')


def prepare_case(H,s,state,root,out,name,mode=None):
    need(name in NAMES and out==root/relative(s['output']),'fixed canonical case required')
    adapter=dict(s,selected_design=s['component_design']);run=H._dipp_prepare_run(out,name,state['providers'][name],mode,adapter);rule=s['compatibility'] if mode is None else s['fixture_authorities'][name]
    need({p.name for p in (run/'ic').iterdir()}==set(s['fields']),'exact IC8 required');immutable={}
    for leaf,d in rule['ic_descriptors'].items():need(descriptor(run/'ic'/leaf)==normalized(d) and descriptor(run/'restart'/leaf)==normalized(d),'fresh opaque seed differs')
    leaves=['calliope.in','calliope_run.in','original_case.json']+['ic/'+n for n in s['fields']]
    need(not (run/'dt_adjust').exists() and not (run/'dt_adjust').is_symlink(),'dt adjustment forbidden')
    modefile=run/s['component_design']['mode_file']
    if mode is None:need(not modefile.exists() and not modefile.is_symlink(),'component mode in compatibility case')
    else:
        need(type(mode) is int and 1<=mode<=4 and modefile.read_bytes()==(str(mode)+'\n').encode(),'exact fixed fixture mode required')
        leaves.append(s['component_design']['mode_file']);leaves+=['restart/'+n for n in s['fields']]
    for leaf in leaves:immutable[leaf]=descriptor(run/relative(leaf))
    need(immutable['calliope.in']==immutable['calliope_run.in']==normalized(rule['calliope_in']),'original executed input differs')
    case=strict_json(run/'original_case.json');N=64 if mode is None else s['component_design']['fixtures'][mode-1]['N']
    need(case['N']==N and case['reg_on'] is False and case['forcing'] is False and case['density_diffusion_form']=='split_D','fixed physical case differs')
    if mode is None:need(case['nstep']==128,'fixed compatibility128 required')
    # Component donor nstep (1 or512) stays in the original NML; exact mode exits
    # before solve. The native scalar contract proves zero accepted steps.
    return run,immutable


def _attempt(state,run,name,binary,binary_desc,mode):
    need(descriptor(binary)==binary_desc and os.access(binary,os.X_OK),'candidate binary changed/not executable')
    attempt=dict(ordinal=len(state['native_attempts'])+1,name=name,mode=mode,advanced_steps_max=(128 if name=='compatibility' else 1) if mode is None or name in NAMES[5:] else 0,component_evaluations_max=3 if name in NAMES[1:5] else 0,binary=dict(path=str(binary),**binary_desc),retry=False)
    write_json(run/'attempt.json',attempt);state['native_attempts'].append(attempt)


def compatibility_run(H,s,state,root,out,binary,binary_desc,deadline):
    name=NAMES[0];run,immutable=prepare_case(H,s,state,root,out,name)
    post=dict(schema=s['result_schema'],case=name,pass_=False,program_complete=False,primary=None,notes=[],scientific_verdict='not_assessed',production_adoption=False)
    try:
        admission(deadline,s['selected_design']['resource']['default_admission_s']);_attempt(state,run,name,binary,binary_desc,None)
        post['process']=H._dipp_run(H._dipp_native(binary),run,run/'calliope.out.std',s['selected_design']['resource']['default_cap_s'],320,deadline,root,s['selected_design']['resource'])
        text=(run/'calliope.out.std').read_text(errors='replace');need(re.findall(r'^\s*# of steps advanced\s+(\d+)\s*$',text,re.M)==['128'],'normal native128 not established')
        need(all(descriptor(run/n)==d for n,d in immutable.items()),'compatibility input changed')
        primary=compare_descriptors(run,s['compatibility']);post.update(primary=primary,normal_native_steps=128,immutable_input=immutable,observed_sha256={n:d['sha256'] for n,d in primary['observed'].items()})
        need(primary['observed']['restart/time.dat']==normalized(s['compatibility']['descriptors']['restart/time.dat']),'compatibility clock differs')
        post.update(program_complete=True,pass_=primary['pass_'])
    except (Exception,SystemExit,KeyboardInterrupt) as error:
        post['notes'].append(dict(type=type(error).__name__,message=str(error)[:240]));path=run/'calliope.out.std.process.json'
        if path.is_file():post['process']=strict_json(path)
        write_json(run/POSTCHECK,post);state['postchecks'][name]=post;raise
    write_json(run/POSTCHECK,post);state['postchecks'][name]=post;return post


def component_run(H,s,state,root,out,binary,binary_desc,deadline,enum,fixture):
    need(type(enum) is int and 1<=enum<=4 and fixture==s['component_design']['fixtures'][enum-1] and fixture['name']==NAMES[enum],'fixed fixture order required')
    name=fixture['name'];run,immutable=prepare_case(H,s,state,root,out,name,enum)
    post=dict(schema=s['result_schema'],case=name,fixture_enum=enum,pass_=False,program_complete=False,accepted_steps_established=None,component_evaluations_established=None,component_evaluations_max=3,proof=None,notes=[],scientific_verdict='not_assessed',production_adoption=False)
    try:
        admission(deadline,s['selected_design']['resource']['component_admissions_s'][enum-1]);_attempt(state,run,name,binary,binary_desc,enum)
        post['process']=H._dipp_run(H._dipp_native(binary),run,run/'calliope.out.std',s['selected_design']['resource']['component_cap_s'],s['selected_design']['resource']['component_reserves_s'][enum-1],deadline,root,s['selected_design']['resource'])
        need(all(descriptor(run/n)==d for n,d in immutable.items()),'component input/seed/mode changed')
        proof=H._dipp_parse_probe(run/'partition_probe.txt',enum,fixture);post.update(proof=proof,immutable_input=immutable)
        need(proof['pass_'] is True and proof['alpha_evaluations']==3 and proof['accepted_steps']==0,'component native validity failed or inconclusive')
        post.update(pass_=True,program_complete=True,accepted_steps_established=0,component_evaluations_established=3,observed_sha256={'partition_probe.txt':descriptor(run/'partition_probe.txt')['sha256']})
    except (Exception,SystemExit,KeyboardInterrupt) as error:
        post['notes'].append(dict(type=type(error).__name__,message=str(error)[:240]));path=run/'calliope.out.std.process.json'
        if path.is_file():post['process']=strict_json(path)
        write_json(run/POSTCHECK,post);state['postchecks'][name]=post;raise
    write_json(run/POSTCHECK,post);state['postchecks'][name]=post;state['completed_fixtures'].append(name);return post


# BEGIN FROZEN SOURCE FRAGMENT
"""Pure Q-source composition only; no workflow, parser, build or execution."""
import hashlib
from collections.abc import Mapping

STEP_ADVANCE = 'src/model/SRMHD_COMP_ISOTH/advance.F90'
STEP_MAIN = 'src/calliope.F90'
STEP_Q_MANIFEST_SHA256 = '528829912c6c55bb48828c235e6b316c5d0c686921aeaa2c4d273b99c71a1cf1'
STEP_SELECTED_DESIGN_SHA256 = '68252bdc650cb053eec57b83fd416914b07441b672a19791358392e81c73289e'
STEP_METADATA_FILE = 'partition_step.txt'
STEP_METADATA_HEADER = '# density_if_partition_step_v1'

STEP_DECLARATIONS = '''
  ! Test-only IF view; original physical diffusion arrays are never overwritten.
  real(r8) :: ifp_if_dcoef(nfields), ifp_if_dcoef_h(nfields)
  real(r8) :: ifp_step_alpha = 1.d0, ifp_step_dt = 0.d0
  integer :: ifp_step_enum = 0, ifp_step_stage_mask = 0, ifp_step_unit
  logical :: ifp_step_active = .false., ifp_step_started = .false.
'''

STEP_ROUTINES = r'''
  ! Early collective mode configuration only: no physical initialization here.
  subroutine ifp_init_step_mode(step_mode)
    use mp, only: proc0, nproc, broadcast
    use grid, only: nlx, nly, nlz, pruned
    use params, only: budget, reg_on, reg_selftest, filter_lnD, density_diffusion_form
    use force, only: driven
    use time, only: nstep, tt, dt
    use shearing_box, only: tsc
    use srmhd_util, only: abort_run
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    logical, intent(out) :: step_mode
    logical :: component_mode, stale_output, has_adjust
    integer :: ios, iu, i, job, mode_bytes
    character(len=256) :: env
    character(len=2) :: mode_record
    step_mode = .false.
    if(proc0) inquire(file='partition_step.mode', exist=step_mode)
    call broadcast(step_mode)
    if(.not. step_mode) return
    component_mode = .false.; stale_output = .false.; has_adjust = .false.
    if(proc0) then
      inquire(file='partition_probe.mode', exist=component_mode)
      inquire(file='partition_step.txt', exist=stale_output)
      inquire(file='dt_adjust', exist=has_adjust)
    endif
    call broadcast(component_mode); call broadcast(stale_output); call broadcast(has_adjust)
    if(component_mode) call abort_run('step and component modes are mutually exclusive')
    if(stale_output .or. has_adjust) call abort_run('step probe requires fresh metadata and fixed dt')
    if(ifp_step_active .or. ifp_step_started .or. counter /= 0 .or. istep_adv /= 0) &
      call abort_run('step probe is one fresh invocation')
    call get_environment_variable('NSLOTS', env, status=ios)
    if(ios /= 0 .or. trim(env) /= '4') call abort_run('step probe requires four allocated slots')
    call get_environment_variable('NHOSTS', env, status=ios)
    if(ios /= 0 .or. trim(env) /= '1') call abort_run('step probe requires one allocated host')
    call get_environment_variable('JOB_ID', env, status=ios)
    if(ios /= 0 .or. len_trim(env) == 0) call abort_run('step probe requires positive job identity')
    do i = 1, len_trim(env)
      if(env(i:i) < '0' .or. env(i:i) > '9') call abort_run('step probe job identity malformed')
    enddo
    read(env, *, iostat=ios) job
    if(ios /= 0 .or. job <= 0) call abort_run('step probe job identity invalid')
    if(nproc /= 4 .or. nlx /= 64 .or. nly /= 64 .or. nlz /= 64 .or. pruned) &
      call abort_run('step probe requires full N64 grid and four ranks')
    if(nstep /= 1 .or. .not. budget .or. reg_on .or. reg_selftest .or. driven) &
      call abort_run('step probe requires one step, budget, forcing and RJD off')
    if(trim(density_diffusion_form) /= 'split_D' .or. filter_lnD) &
      call abort_run('step probe requires split_D with unfiltered density')
    if(.not. all(ieee_is_finite((/tt, tsc, dt/)))) call abort_run('step probe clock is nonfinite')
    if(tt /= 0.d0 .or. tsc /= 0.d0 .or. dt <= 0.d0) call abort_run('step probe requires zero clocks and positive dt')
    if(proc0) then
      open(newunit=iu, file='partition_step.mode', status='old', action='read', &
           access='stream', form='unformatted', iostat=ios)
      if(ios /= 0) call abort_run('step probe mode cannot be opened')
      inquire(unit=iu, size=mode_bytes, iostat=ios)
      if(ios /= 0 .or. mode_bytes /= 2) call abort_run('step probe mode must be exactly enum and newline')
      read(iu, iostat=ios) mode_record
      close(iu)
      if(ios /= 0 .or. mode_record(2:2) /= achar(10)) call abort_run('step probe mode record invalid')
      select case(mode_record(1:1))
      case('1'); ifp_step_enum = 1
      case('2'); ifp_step_enum = 2
      case('3'); ifp_step_enum = 3
      case default; call abort_run('step probe mode must be enum 1, 2 or 3')
      end select
    endif
    call broadcast(ifp_step_enum)
    select case(ifp_step_enum)
    case(1); ifp_step_alpha = 1.d0
    case(2); ifp_step_alpha = .5d0
    case(3); ifp_step_alpha = 0.d0
    case default; call abort_run('step probe collective enum invalid')
    end select
    ifp_step_active = .true.
  end subroutine ifp_init_step_mode

  ! Must follow original physical init; never assign dcoef/dcoef_h/dcoef_exp.
  subroutine ifp_set_if_view(alpha)
    use srmhd_util, only: abort_run
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    real(r8), intent(in) :: alpha
    if(.not. ieee_is_finite(alpha)) call abort_run('IF view alpha is nonfinite')
    if(alpha /= 1.d0 .and. alpha /= .5d0 .and. alpha /= 0.d0) call abort_run('IF view alpha is not fixed enum')
    if(counter /= 1 .or. .not. density_split_active .or. filt_on(ilnD)) &
      call abort_run('IF view requires initialized active unfiltered physical density')
    if(.not. all(ieee_is_finite(dcoef)) .or. .not. all(ieee_is_finite(dcoef_h))) &
      call abort_run('IF view physical coefficients are nonfinite')
    ifp_if_dcoef = dcoef
    ifp_if_dcoef_h = dcoef_h
    if(alpha /= 1.d0) then
      ifp_if_dcoef(ilnD) = alpha*dcoef(ilnD)
      ifp_if_dcoef_h(ilnD) = alpha*dcoef_h(ilnD)
    endif
    ifp_alpha = alpha
    if(.not. all(ieee_is_finite(ifp_if_dcoef)) .or. .not. all(ieee_is_finite(ifp_if_dcoef_h))) &
      call abort_run('IF view coefficients are nonfinite')
  end subroutine ifp_set_if_view

  subroutine ifp_step_require_entry
    use time, only: nstep
    use srmhd_util, only: abort_run
    implicit none
    if(.not. ifp_step_active .or. ifp_step_started .or. nstep /= 1 .or. istep_adv /= 0 .or. counter /= 0) &
      call abort_run('step clone entry must be fresh, active and one step')
  end subroutine ifp_step_require_entry

  subroutine ifp_step_begin
    use mp, only: proc0
    use time, only: tt, dt
    use shearing_box, only: tsc
    use srmhd_util, only: abort_run
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer :: ios
    if(ifp_step_started .or. counter /= 1 .or. istep_adv /= 0) call abort_run('step metadata entry invalid')
    if(.not. all(ieee_is_finite((/tt, tsc, dt/)))) call abort_run('step metadata clocks nonfinite')
    if(tt /= 0.d0 .or. tsc /= 0.d0 .or. dt <= 0.d0) call abort_run('step metadata clocks invalid')
    ifp_step_stage_mask = 0
    ifp_step_dt = dt
    ifp_step_started = .true.
    if(proc0) then
      open(newunit=ifp_step_unit, file='partition_step.txt', status='new', action='write', iostat=ios)
      if(ios /= 0) call abort_run('step metadata must be fresh')
      write(ifp_step_unit,'(a)') '# density_if_partition_step_v1'
      write(ifp_step_unit,'(a,1x,i0,1x,es26.17e3)') 'CONFIG',ifp_step_enum,ifp_step_alpha
      write(ifp_step_unit,'(a,4(1x,es26.17e3))') 'COEFF',dcoef(ilnD),dcoef_h(ilnD),ifp_if_dcoef(ilnD),ifp_if_dcoef_h(ilnD)
      flush(ifp_step_unit)
    endif
  end subroutine ifp_step_begin

  subroutine ifp_step_complete
    use mp, only: proc0
    use time, only: tt, dt, nstep
    use shearing_box, only: tsc
    use srmhd_util, only: abort_run
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    if(.not. ifp_step_started .or. nstep /= 1 .or. istep_adv /= 1 .or. ifp_step_stage_mask /= 15) &
      call abort_run('step probe incomplete accepted-step or stage mask')
    if(.not. all(ieee_is_finite((/tt, tsc, dt/)))) call abort_run('step probe terminal clocks nonfinite')
    if(dt /= ifp_step_dt .or. tt /= ifp_step_dt .or. tsc /= ifp_step_dt) &
      call abort_run('step probe terminal clocks differ from one fixed step')
    if(proc0) then
      write(ifp_step_unit,'(a,1x,i0,1x,es26.17e3,2(1x,i0),3(1x,es26.17e3))') &
        'COMPLETE',ifp_step_enum,ifp_step_alpha,istep_adv,ifp_step_stage_mask,tt,tsc,dt
      flush(ifp_step_unit)
      close(ifp_step_unit)
    endif
  end subroutine ifp_step_complete
'''


def _step_need(ok, message):
    if not ok:
        raise ValueError(message)


def _step_once(text, old, new):
    _step_need(text.count(old) == 1, 'unique step source anchor required')
    return text.replace(old, new, 1)


def _step_routine(text, name):
    begin = '  subroutine '+name
    end = '  end subroutine '+name+'\n'
    lines = text.splitlines(keepends=True)
    starts = [i for i,line in enumerate(lines) if line.rstrip('\n') == begin or line.startswith(begin+'(')]
    stops = [i for i,line in enumerate(lines) if line == end]
    _step_need(len(starts) == len(stops) == 1 and starts[0] < stops[0], 'unique ordered step routine boundary required')
    return ''.join(lines[starts[0]:stops[0]+1])


def make_step_sources(mapping, spec=None):
    """Return exactly2 changed leaves in a new full332 Q bytes map."""
    _step_need(isinstance(mapping, Mapping) and len(mapping) == 332 and set(mapping) == set(STEP_Q_SOURCE_SHA256), 'fixed Q332 source keys required')
    _step_need(all(type(b) is bytes and hashlib.sha256(b).hexdigest() == STEP_Q_SOURCE_SHA256[n] for n,b in mapping.items()), 'fixed saved Q source bytes required')
    if spec is not None:
        _step_need(isinstance(spec, Mapping), 'step specification object required')
        if 'q_authority' in spec:
            _step_need(spec['q_authority']['source_map'] == STEP_Q_SOURCE_SHA256, 'spec savedQ source map differs')
        if 'selected_design_sha256' in spec:
            _step_need(spec['selected_design_sha256'] == STEP_SELECTED_DESIGN_SHA256, 'step selected design differs')
    before = dict(mapping)
    advance = before[STEP_ADVANCE].decode('utf-8')
    main = before[STEP_MAIN].decode('utf-8')
    oldsolve = _step_routine(advance, 'solve')
    clone = _step_once(oldsolve, '  subroutine solve\n', '  subroutine solve_partition_step\n')
    clone = _step_once(clone, '  end subroutine solve\n', '  end subroutine solve_partition_step\n')
    oldcoef = 'dcoef(n), dcoef_h(n), dcoef_exp(n))'
    newcoef = 'ifp_if_dcoef(n), ifp_if_dcoef_h(n), dcoef_exp(n))'
    _step_need(clone.count(oldcoef) == 7, 'exact seven Q IF argument sites required')
    clone = clone.replace(oldcoef, newcoef)
    entry_anchor = '    if (proc0) call put_time_stamp(timer_advance)\n    call tmr_on(itmr_step)\n'
    clone = _step_once(clone, entry_anchor, '    call ifp_step_require_entry\n'+entry_anchor)
    pack_anchor = '    endif\n\n    call pack_state(u0)\n'
    clone = _step_once(clone, pack_anchor, '    endif\n\n    call ifp_set_if_view(ifp_step_alpha)\n    call ifp_step_begin\n\n    call pack_state(u0)\n')
    markers = [('    call get_nonlinear_terms(u0, 1)\n', 1),
               ('    call get_nonlinear_terms(u_tmp, 2)\n', 2),
               ('    call get_nonlinear_terms(u_tmp, 3)\n', 4),
               ('      call get_nonlinear_terms(u0, 0)\n', 8)]
    for call,bit in markers:
        indent = call[:len(call)-len(call.lstrip())]
        clone = _step_once(clone, call, call+indent+'ifp_step_stage_mask = ior(ifp_step_stage_mask, '+str(bit)+')\n')
    clone = _step_once(clone, '  end subroutine solve_partition_step\n', '    call ifp_step_complete\n  end subroutine solve_partition_step\n')
    # Reverse every enumerated clone-only addition and argument/name edit.
    inverse = clone.replace(newcoef, oldcoef)
    inverse = inverse.replace('    call ifp_step_require_entry\n', '', 1)
    inverse = inverse.replace('    call ifp_set_if_view(ifp_step_alpha)\n    call ifp_step_begin\n\n', '', 1)
    for call,bit in markers:
        indent = call[:len(call)-len(call.lstrip())]
        inverse = inverse.replace(indent+'ifp_step_stage_mask = ior(ifp_step_stage_mask, '+str(bit)+')\n', '', 1)
    inverse = inverse.replace('    call ifp_step_complete\n', '', 1)
    inverse = inverse.replace('  subroutine solve_partition_step\n', '  subroutine solve\n', 1).replace('  end subroutine solve_partition_step\n', '  end subroutine solve\n', 1)
    _step_need(inverse == oldsolve, 'clone inverse did not restore whole Q solve')
    advance = _step_once(advance, '  public :: solve, allocate_advance, deallocate_advance, if_partition_probe\n',
        '  public :: solve, allocate_advance, deallocate_advance, if_partition_probe, ifp_init_step_mode, solve_partition_step\n')
    advance = _step_once(advance, '\ncontains\n', STEP_DECLARATIONS+'\ncontains\n')
    advance = _step_once(advance, '      ifp_alpha = alphas(a)\n', '      call ifp_set_if_view(alphas(a))\n')
    oldactual = '              call ifp_get_imp(coeff,1.d0,kx(i),ky(j),kz(k),dcoef(n),dcoef_h(n),dcoef_exp(n),n)\n'
    newactual = '              call get_imp_terms_tintg(coeff,1.d0,kx(i),ky(j),kz(k),ifp_if_dcoef(n),ifp_if_dcoef_h(n),dcoef_exp(n))\n'
    advance = _step_once(advance, oldactual, newactual)
    advance = _step_once(advance, '    ifp_alpha=1.d0;ifp_capture=.false.\n', '    call ifp_set_if_view(1.d0)\n    ifp_capture=.false.\n')
    advance = _step_once(advance, 'end module advance\n', clone+'\n'+STEP_ROUTINES+'\nend module advance\n')
    main = _step_once(main, '  use advance, only :solve, allocate_advance, deallocate_advance, if_partition_probe\n',
        '  use advance, only :solve, allocate_advance, deallocate_advance, if_partition_probe, ifp_init_step_mode, solve_partition_step\n')
    main = _step_once(main, '  logical :: partition_mode\n', '  logical :: partition_mode, partition_step_mode\n')
    main = _step_once(main, '  call broadcast(partition_mode)\n', '  call broadcast(partition_mode)\n  call ifp_init_step_mode(partition_step_mode)\n')
    main = _step_once(main, '    call solve\n', '    if(partition_step_mode) then\n      call solve_partition_step\n    else\n      call solve\n    endif\n')
    for name in ('solve','get_imp_terms_tintg','add_density_diffusion_correction','stage_budget'):
        _step_need(_step_routine(advance, name) == _step_routine(before[STEP_ADVANCE].decode('utf-8'), name), 'preserved Q routine changed')
    result = dict(before)
    result[STEP_ADVANCE] = advance.encode('utf-8')
    result[STEP_MAIN] = main.encode('utf-8')
    _step_need({n for n in result if result[n] != before[n]} == {STEP_ADVANCE, STEP_MAIN}, 'step source changes exceed exact2')
    return result

# Fixed historical Q source authority (never a caller-selected pin).
STEP_Q_SOURCE_SHA256 = {'Makefile': '908da3301c793cfe064050e83c87c187c388455efac33758c25c5c7f7ad13ea8', 'Makefile.in': '3ac157326f9662c47e037ac15744cd2ceb6e5f5e9a7b986747cb79fb997dafc9', 'src/Makefile': '0f94a7284b20bc0733e483170e4e0a2ea3f77762fbe0c6061020989e84dc73e7', 'src/advance_common.F90': 'c8c4cea905fa11df5fb06bbe188c72397d3cac5988325af4de40a297f0d0a9c2', 'src/calliope.F90': 'ef1b096c540ff8938fc7cf00bbb96b433a6591911195be352b10abeeb3ae8dfb', 'src/dealias.F90': 'a142a28d9e936dd3ef6c2468330aa62d0cdde01b2f40a5a7e11204d8f1c07731', 'src/diagnostics_common.F90': 'd82acbacc30b9d3076189b0e0b0e51e36e9e413c8eaf07f2182e102e82e3c6cb', 'src/expand/2decomp/alloc.f90': 'ed01592807f5897e01768a6eab78a9e0f1bd7fd45614dfb44ab3e9d0879529fd', 'src/expand/2decomp/decomp_2d.f90': 'a1a5481ed1ef8814c5739f6227eace1e16d1bdb5588c2e9ff36f80deaff1104c', 'src/expand/2decomp/factor.f90': '5d6a943da3fc47fd6e550278308904300a4191ada0739e586ee4b9e0143007dc', 'src/expand/2decomp/fft_common.f90': '39f6a0d84b52bee65a73c9696d55c1c2a0c358aaaa97331acb49ffc1a465b6b0', 'src/expand/2decomp/fft_fftw3.f90': '86bf497ba18dfb3fd901ed82fc8e353bb75d6b72e4866da04d7e73a564304237', 'src/expand/2decomp/fft_generic.f90': 'a4663bd54ba249a293aeebffb8f97bac9b8e48af5101a866bc3f8ca7d977af05', 'src/expand/2decomp/fft_mkl.f90': 'eaedade08904b209348f23661b47b7384761a59b65ceced233a2f35cc4fd27f3', 'src/expand/2decomp/glassman.f90': '657c4cacedc64746104eaf7c83765c128fa3a236e39b298db760e726a77c2f44', 'src/expand/2decomp/halo.f90': '260ab64618ac0af1bdbdb353d47aeb745c015ccce2154a016e1ea0f06360f6b2', 'src/expand/2decomp/halo_common.f90': '1f79fa2a9a4a6aeea708d6ff7d43b1bea55b7692d49f6def7680acfbb141e23c', 'src/expand/2decomp/io.f90': '6ecc55539f07c84f2dba99711579c400613f9c84ac41bf730ce72d473fd6850a', 'src/expand/2decomp/io_read_one.f90': '284d5022d2c1e83622837fdfc0de01a21bb13fc258f362e03f15f54d8c90379a', 'src/expand/2decomp/io_read_var.f90': 'e8abe36603c426bf80727cb76b235c00730a83401da96bbd559fc401d19ad816', 'src/expand/2decomp/io_write_every.f90': '8f99097b1b46a0ecc2f0a6100e7753a1aa6fc0fa41e09450e47e05971fcc8708', 'src/expand/2decomp/io_write_one.f90': 'bd2b62c60cab51015a542c088c3be77a4078152c6ee8babfe51587378c802b02', 'src/expand/2decomp/io_write_plane.f90': '6e4551fe86c631ed4dd2270e083fc00b13d1f56a5dab528ca0549bf7d0d7b1dd', 'src/expand/2decomp/io_write_var.f90': '92fce96ac7ae85ad6491ec8ed445d6a1c35b7f5b979aed23b423fbb77fa3bc4e', 'src/expand/2decomp/transpose_x_to_y.f90': '833370750a280e9473d4007077740b3d6e5037d72a0cc804ba6e5bc2329d6c2c', 'src/expand/2decomp/transpose_y_to_x.f90': 'd3b8f4a1917f79849058d1316fd0454a7920256e3eb0ac430bfa32ffceec0df5', 'src/expand/2decomp/transpose_y_to_z.f90': 'c7c588a52a12eeff94be730df46bbae2f0c2e3ecb5b8ce5a88d26423f99fe9ef', 'src/expand/2decomp/transpose_z_to_y.f90': '649979f51a53c31429e87de9c84e5b35c91b43e9988aad2dc49db26da35cc373', 'src/expand/Makefile': 'b98148041260e100e1ea00b46681f8f280cd5257cd7928b3638adf8fe5c99a21', 'src/expand/expand.f90': 'bbb3606bfa11a84524e3160b187f7685d0bdf7fcd599b878de9599b70b53ff46', 'src/file.F90': '02b8322fea1db3c0e2a33bf55a1e90213536135124d383a99aa2a6665535eff7', 'src/force_common.F90': 'c13fa22507996af48189ab47c80eb2e6fd8f89933a8f6aea2be904abe15869e0', 'src/grid.F90': 'a5da9ba58d4f1da8b4f481f54c29e01e331d31a22350ed7005d4ec6cd791bc69', 'src/model/EMHD/EMHD_specific.F90': 'b965d8af8c9201883db96622e48c73bc8bdfd63888daef8d4bcaacd89f6d6959', 'src/model/EMHD/advance.F90': '6a06d8db1dd1b9c89d42bc6b74dc1cc3030edd0314ba7dce19114b0941ea7554', 'src/model/EMHD/diagnostics.F90': 'f34075ba2ca97a0b3636d15e66fd0bad760e4fd9e49037efe5963675e363ae0d', 'src/model/EMHD/fields.F90': '2b1228176050afb7dedb14f97390eec5d901c4e8b44443016d1ff27e3d1b3f16', 'src/model/EMHD/force.F90': 'ad5b51197793c7c59d8ef307f4fd784f45c0381e05c79f374efd298b71c60092', 'src/model/EMHD/io.F90': '650ca1ce09c6a4c1421a1f5c7ae00c01cafbf3b835a890e4aed25ab2b3393860', 'src/model/EMHD/params.F90': 'a20479ab64f216f793846386b60a2cc7a8b90ea188d27fa50b1aba0924e4a1ac', 'src/model/HIGH_BETA_RMHD/HIGH_BETA_RMHD_specific.F90': 'dea045bd97a02029b66b3d6afa8c46c55c2a442e254c777f99b804a214aab76e', 'src/model/HIGH_BETA_RMHD/advance.F90': '96b75297f4648dfce0f8ba52a32ada8ca2088f6d64c689c51ac52b18ae0df19b', 'src/model/HIGH_BETA_RMHD/diagnostics.F90': '05bb9251941139a0a214992762dfe6fc538f54cf93a50d0652bd551201dcd9b8', 'src/model/HIGH_BETA_RMHD/fields.F90': '565683c0885634f78291b721e87dbb45f88247f9725ef209ceb5173e7d46b720', 'src/model/HIGH_BETA_RMHD/force.F90': '6847a2bdaa1f5696acbe3e10b7ac5d3d8f7b4599bb8bb8936fc7faa6b0d5006b', 'src/model/HIGH_BETA_RMHD/io.F90': '6b6845db6827beda02e7678e96c1ac58c616a91dff76ecc5267e31d45bcfeead', 'src/model/HIGH_BETA_RMHD/params.F90': '90e96b6806bf5f2c9d9cefb0caa203c1c278501fbee19b49024b6aa4dafc577f', 'src/model/HRMHD/HRMHD_specific.F90': 'dea045bd97a02029b66b3d6afa8c46c55c2a442e254c777f99b804a214aab76e', 'src/model/HRMHD/advance.F90': '6b753b446822824b027a9ed1690a7e51d926a20077aef7b64b4f72b4bc5fc388', 'src/model/HRMHD/diagnostics.F90': '4d6d12459a3a15c3effef5e956fbe681f1b61dd4b3d73c86e7e602d3ca07d45c', 'src/model/HRMHD/fields.F90': '4b6ecd23fbea37952dec47f121607e445687dd692dde835722255c6abc6f5f88', 'src/model/HRMHD/force.F90': 'fbf03ac2b8c3aa8400a34a6e1517df48fe0884e55fef725e4a24a571fb9253eb', 'src/model/HRMHD/io.F90': 'e2bc18d9cc6f8f371b7cbdaa59acfa007f50318ef7b3fecff805cd67a01a953b', 'src/model/HRMHD/params.F90': 'a6fc72380c7587d807eb43b9c1683db17708c7d1833f92a0f2b334b38c5fdbf4', 'src/model/MHD_COMP_ADIAB/MHD_COMP_ADIAB_specific.F90': 'b2680751d67bfa22916648d87929c926a0226dd1d35e18a7fea347a1c23ab42f', 'src/model/MHD_COMP_ADIAB/advance.F90': '16b68a855da7baca75bdb3f83956e95b9355a303bf4e82077cba41c664babf88', 'src/model/MHD_COMP_ADIAB/diagnostics.F90': '91b275e73cc95c937ffcc33f7ae80cec4d0124e841fd4f6b6e00af077a2978bb', 'src/model/MHD_COMP_ADIAB/fields.F90': 'd2379b6d4cc79fe142e769b7b81ba70aec86f95c3da642e3ace8fb4193fa7fbe', 'src/model/MHD_COMP_ADIAB/force.F90': '9dee0aeefe33560f55ef80034fc6af0c5f317b2e80c9d1513186006d877e2280', 'src/model/MHD_COMP_ADIAB/io.F90': '5d7d052d54e39ce6dc9b963037f82a4e9950ad4f1b1fe83b57440f6257fbaa15', 'src/model/MHD_COMP_ADIAB/params.F90': '2714c93c8f421a720f551dc9955308689911eb296a1de363742b7434c99d779a', 'src/model/MHD_COMP_ISOTH/MHD_COMP_ISOTH_specific.F90': '7c11725de4b8059f3cd40109d836b98fed574ccd87fd36e61c1911f2a7b232de', 'src/model/MHD_COMP_ISOTH/advance.F90': '3a03bd4b2ea0d9a9e91d0acf4791d845b1e7764a5f2755339b8a93f3989c1f79', 'src/model/MHD_COMP_ISOTH/diagnostics.F90': 'b41959e85b0060f4465d1dd58778b3cddd49d55ec3608513d7b4a7baaf81c868', 'src/model/MHD_COMP_ISOTH/fields.F90': 'fe8986d6fa62064b65f87a847ede8526bd32971894c87a05010853e3c8f72e2b', 'src/model/MHD_COMP_ISOTH/force.F90': '676a21a8d2530f8a04b9d65301423f7bbc7e3227d5e0ee8c88c27e0d94ba53e8', 'src/model/MHD_COMP_ISOTH/io.F90': '3e5577bbfad15503088b90065079c0e5040452ef262cc2703c247666cdf9497c', 'src/model/MHD_COMP_ISOTH/params.F90': '2c427f39bd519d8bd36bd467946e47cbe60767de80c1bb91e25ef7ce78bddcc0', 'src/model/MHD_COMP_ISOTH/shock_viscosity.F90': '32b843b4359b61e422d55b614e94dbfbfdf25c3ff7e938bd2de656037389e8ab', 'src/model/MHD_INCOMP/MHD_INCOMP_specific.F90': 'b759987d0b34b1f6e156061744ab4592a48ef425276c88b2782db31d2854ea5f', 'src/model/MHD_INCOMP/advance.F90': '8d0de3247da1a5c5f8b5357502fd0f8faf233aa660055e21bfa0340992a916f0', 'src/model/MHD_INCOMP/diagnostics.F90': 'd61064ce53829acfd70f589db417d705074dc9b78caadc5db19aff3c60a3cf7c', 'src/model/MHD_INCOMP/fields.F90': 'edd196dbe6a023e3f1b39dfa226df4b50a7cf9126da85ab25606b7b69c46429b', 'src/model/MHD_INCOMP/force.F90': 'ca828c16523037c6206ad4b913a112a61759d58bd365183539d23457437aae14', 'src/model/MHD_INCOMP/io.F90': '4a3e79ec79c6aef730c0514224eb080522db9976a29b5fa5b1b776e1fa8a8ece', 'src/model/MHD_INCOMP/params.F90': 'd35e72cd3efe1c9544d9eb112e740f4c4eb3b624e727328dd6cf1a17a21e523c', 'src/model/RMHD/RMHD_specific.F90': 'b7da69a6bff36cb8f311ccc5bbe2d209d2d9c6999db89b0a2009931f1e67ab7f', 'src/model/RMHD/advance.F90': 'b6a6519774236d478bfb516f892635dba0c4d955f479b931590d8a8c40e025d0', 'src/model/RMHD/diagnostics.F90': '9be905d673de015b6ef2d86c898d69d13a2f4142c4d6cc6fcde94f80cd06f3a6', 'src/model/RMHD/fields.F90': '530b9e4ef2f5723e0969561855f00ef5a27e43747b69afa7c4e66738bd3604b1', 'src/model/RMHD/force.F90': '63948acc958c7e12ee578b8e94eb64eb508a9c12981bb4064dc0a16e58fad529', 'src/model/RMHD/io.F90': '24112fb18c5df71af1cc1bad14e8f1ab9c6d1d398170d84d7f737cc48558a28e', 'src/model/RMHD/params.F90': '13c636c53bd242e8cba61437c859154494c3db19cd3d4df49e57e0e3e4833481', 'src/model/RRMHD/RRMHD_specific.F90': 'dea045bd97a02029b66b3d6afa8c46c55c2a442e254c777f99b804a214aab76e', 'src/model/RRMHD/advance.F90': '9b5d053f99711c015acc8f793672bac2a92f5443d6da052112015dcfe94903ca', 'src/model/RRMHD/diagnostics.F90': 'da8d2f449506f98eb474a35010c530b6ae6492e6fcc1f37d14d85315b7edf943', 'src/model/RRMHD/fields.F90': '565683c0885634f78291b721e87dbb45f88247f9725ef209ceb5173e7d46b720', 'src/model/RRMHD/force.F90': '6847a2bdaa1f5696acbe3e10b7ac5d3d8f7b4599bb8bb8936fc7faa6b0d5006b', 'src/model/RRMHD/io.F90': '924e058b9dde4daf0642d3f3a4f4f919ed574ba413a5f47ac24cb222f6bc9fb6', 'src/model/RRMHD/params.F90': '0616a2d1749dcb24912c9cb3ddcf886e35e37d2bba364ae4e1fd4d161f89bea0', 'src/model/SRMHD_COMP_ISOTH/SRMHD_COMP_ISOTH_specific.F90': '5016ab093276684d1ad28c84368c9d78771124649bdda6849be709e3004c536b', 'src/model/SRMHD_COMP_ISOTH/advance.F90': '051318dae8c54e3f54c17ad9c6e2a370a0e6ea9c4fbfd1af135ed92ae533ddee', 'src/model/SRMHD_COMP_ISOTH/diagnostics.F90': '8b3a4e449ffcf9e1feaec50893b8c67bc1386a934a79e01b0ddbcdbcb790cd5b', 'src/model/SRMHD_COMP_ISOTH/fields.F90': '0836b9bec6582152c0dbb040d7181ff454781c2c03951cd680c5ad80fb71ae08', 'src/model/SRMHD_COMP_ISOTH/force.F90': 'ceaeef1ef4e79fd25141761a503c394e701fca928c0a3a8657462939364065c3', 'src/model/SRMHD_COMP_ISOTH/io.F90': '42ddc416197206b2c6bf600ce9686d867f5f78e9c34977928aba744d6f913df7', 'src/model/SRMHD_COMP_ISOTH/params.F90': '58d9f0ed12651998941a1079f069f5a39c631708ca72c783d511e76076896b6f', 'src/model/SRMHD_COMP_ISOTH/srmhd_recovery.F90': 'd3859027f730717ff4e29dfebc32d85bc64e1cf1fbca1166d38a876adb30a5db', 'src/model/SRMHD_COMP_ISOTH/srmhd_reg.F90': '0fcb09b6b95256c6254634ca493d6576b0eb85fb54edcdcfa2ce65b5409851a3', 'src/model/SRMHD_COMP_ISOTH/srmhd_util.F90': '54f27b491fa6358c308bbab75d26b3a4b17dbbcf8c3485522732a05a13e1084e', 'src/model/WILL/WILL_specific.F90': '89de8ef98b0865c32b89e5a8601bd592282175bdd72b87bcebe32cfe87cf5d5d', 'src/model/WILL/advance.F90': 'c454cbf00b8ec3b66fc1ec060782e1466ed6abc4650075c2cde919c2129aa2b3', 'src/model/WILL/diagnostics.F90': '5a72ba65a37d1de3ba5b72a546ccf185957d9d2cdbbe9f3c66a7475077a5c141', 'src/model/WILL/fields.F90': 'f4d567f99e08d2b41313e688e4575d134435ca87994b5fb79ba5901d516ea538', 'src/model/WILL/force.F90': '6847a2bdaa1f5696acbe3e10b7ac5d3d8f7b4599bb8bb8936fc7faa6b0d5006b', 'src/model/WILL/io.F90': '598e8b6e218749cb3fcbb435d82ff2c7fac347ec42b24d2d7d5c31ffcbbffa44', 'src/model/WILL/params.F90': '1c3a12e9bf878879a5cd365ae4a3c42103b33214300c7e27a5e67828360ba1e4', 'src/mp.F90': '1d5cb1d11c777e1c02900c76f296530e6b62232d3b0acd8185fa5378aef6c7ec', 'src/mpiio.F90': 'f37a17749bbb8834bf2da75b872f02a22f2daf21ecd959be325e9d7e11ef14b4', 'src/mpiio_read_one.F90': '54b131224c8d80aea600b648960f50f8450f8372afffb91db0d2391ae354e2ff', 'src/mpiio_write_one.F90': 'c54964fd17ea98da33b48f7fd2c178930945283e0188876a4d35cbfccb24eee7', 'src/mpiio_write_var.F90': '38359c351a85391209fb3191fec1e15b7ef80b2a072328d4395e824450126a05', 'src/mpiio_write_var_2d.F90': 'b4fdacc25354f736f4e09a5ed8275b1f95efa0c68ad93c3487e641cef3a80647', 'src/p3dfft.F90': '979732a2024063ebab859d206445dff818c01e3a025ebada97e364a0259a2d41', 'src/params_common.F90': '5f633ef9c75c02d05c9a97c759a90e64bfc657ee711f0825ec9dd50ff6da5234', 'src/shearing_box.F90': '50fbd149ace2d2673392d1b8248f5bf66f72f08fdce1284a569a06e2636f23a3', 'src/terminate.F90': 'b8d5b4a9e4d52f4dba1fe44e7e9b7c1cf8b251905a00b19f1b8aaa716c14890c', 'src/time.F90': '776856ea0cc6dc7f11a76de167e7d7de19d3afc082b559f9d7419a25fe367f21', 'src/time_stamp.F90': '74c62debfcc1443cf4d127be8d73df1f9c9200fe8a648e0a84f9984881540673', 'src/utils.F90': '74f9c57d201c935a5311c0afd22d6871b0715ba42d4136c3da65694570488abb', 'tests/MHD_COMP_ISOTH/stages/REPORT_stage1.md': '504ab0b0dc07f0d24f3dcba5e8aef07357675b3e05a177bfb72f216a7022001b', 'tests/MHD_COMP_ISOTH/stages/REPORT_stage13.md': 'fe1c02c39e3a04567a4e91f62122b243e17b23802bc8c50b41c600387bdff8e1', 'tests/MHD_COMP_ISOTH/stages/REPORT_stage14.md': '4e2a0394ed3d2e67f997f39a822b4b87eed292b4d24ba645525da01a3928bcb7', 'tests/MHD_COMP_ISOTH/stages/REPORT_stage15.md': '192c920ec6279f2056bcad9105ec0a69b187bb123fbb84ea96ddfeec5756685c', 'tests/MHD_COMP_ISOTH/stages/REPORT_stage16.md': '43bdd95c06cf95f8be3111c9664a1348807f02b5a3b598b86b4582ad123e78f7', 'tests/MHD_COMP_ISOTH/stages/REPORT_stage2.md': '360531cb89c3e9c7ae1e07cb01839527aeac61e85e31d82751d5a442c5aaf63d', 'tests/MHD_COMP_ISOTH/stages/REPORT_stage3.md': '12525e158adc3c4831f030e133a2305890e5efb23b5b133768434a02cefae56b', 'tests/MHD_COMP_ISOTH/stages/REPORT_stage4.md': '49b5b71cc238745059769f0684a49d8561c51428c93b93dbeb33f6e645e65ca2', 'tests/MHD_COMP_ISOTH/stages/REPORT_stage5.md': '671ab0891a72dd7cee842f3a51758cdd2cb465fc0595ddb822f9a2b089d622c0', 'tests/MHD_COMP_ISOTH/stages/REPORT_stage6.md': '7e7194b52b3c82b351e957a78fc90c4a13a4aa0d7bd1901889b45e6da05e3e4d', 'tests/MHD_COMP_ISOTH/stages/REPORT_stage7.md': '7ee8385e9878e4abbc5ca7ed5036e9610572b9ab34c9012cfcebf6428275814e', 'tests/MHD_COMP_ISOTH/stages/REPORT_stage8.md': 'f97501cb527554f11cc0384c5fb8d222d7b971f4036be335e12878bc3616ce7e', 'tests/MHD_COMP_ISOTH/stages/analyze_lowbeta.py': '02328ea05f233fea451c7ed8180921cd48c8ff9d33ce44fc8faca93681e4a7e1', 'tests/MHD_COMP_ISOTH/stages/analyze_lowbeta_mach.py': 'c1f62b102172a910490d49a742e511f9fdc449f5db034b4c168f988f107468d0', 'tests/MHD_COMP_ISOTH/stages/analyze_stage1.py': 'af40ff643258285df5b24691277ac5c1dbea30b80dbc02113740c0683fc6b0bd', 'tests/MHD_COMP_ISOTH/stages/analyze_stage13.py': 'ad55c8d7e8b471d4b77810d3c941719545bdc05a7562dac389354503b09f7251', 'tests/MHD_COMP_ISOTH/stages/analyze_stage14.py': 'e29ea77d872ff759f4131a2b1009fbff8216b18aa88149667b7b2e2844c636b3', 'tests/MHD_COMP_ISOTH/stages/analyze_stage15.py': 'c89f5002f6db880c5ec8b3720967b4922062e776792e5cd5ca4939f31f0a9a91', 'tests/MHD_COMP_ISOTH/stages/analyze_stage16.py': '4ffe77bbfeec668670ea2f2fde4bdebfc2918a9d3691585dcb8e297298684ab1', 'tests/MHD_COMP_ISOTH/stages/analyze_stage3.py': 'b988366f30fb8f64cee30bde54855777990c301ee2db0935f12d038dc3d28905', 'tests/MHD_COMP_ISOTH/stages/analyze_stage4.py': '7110fe1519ef4fc75008831615f6ed1dc3c785486983faffd71a77c7719ad1d3', 'tests/MHD_COMP_ISOTH/stages/analyze_stage5.py': '5ae0d75595550ed7c9006d6c2ca5c7085c1a5672015f533ada290da5ac5c61b3', 'tests/MHD_COMP_ISOTH/stages/analyze_stage6.py': '89ef52cd22aec407077d0b3fb031af28c42ecb4effca33a1fbb4e95ec5e2f605', 'tests/MHD_COMP_ISOTH/stages/analyze_stage7.py': 'b20c56a6bebf2a51f0c8621955a399bab4f1676b3166d607429a22ba91f8b022', 'tests/MHD_COMP_ISOTH/stages/analyze_stage8.py': '60f2a14f912858dcb02a03ab3b88b940cc6586ece02074c3ccf5d3913288b2f1', 'tests/MHD_COMP_ISOTH/stages/check_report_stage16.py': '4372965ea6811a2cf8ed7bc9eedae1f57d27c75ac6e4cdf68ebd622fadd1210b', 'tests/MHD_COMP_ISOTH/stages/check_seams.py': 'c4fc9d6f0e5086de7560e4828b546ea5827f713e336ad38d615d946c35b48763', 'tests/MHD_COMP_ISOTH/stages/compare_lowbeta_turb1.py': '63ca80d14f1be583dfc79c12a84ec5bb72297d4be881fa5a3c492f4cd5779c66', 'tests/MHD_COMP_ISOTH/stages/cp_stability.py': 'ac28e76d0e0dba040fb552a9cf18ad403ee05ed6a2432240f9e1940fbdf709e8', 'tests/MHD_COMP_ISOTH/stages/fftw_shim.c': '737ffa66390c8413d5d7553f1a1c5b447033031814895fd56c6225d9f355e0b4', 'tests/MHD_COMP_ISOTH/stages/figdata.py': '3499c1d56a13373aedacaba015d8a4921ed1df13e810810d92706d38621f6f7d', 'tests/MHD_COMP_ISOTH/stages/figstyle.py': '7f24ce46f1a8395058c582db92c6517a03649c0ba1bba1ba912327905a2d50d2', 'tests/MHD_COMP_ISOTH/stages/fv_mhd1d.py': 'd6526851d638a98f50c1557926f42507e365ec6cb101bd0bad6bb5b158491d10', 'tests/MHD_COMP_ISOTH/stages/gen_ic.py': '13ec78d4baffb6a1b82e77320029cfb0cb9e92c90ef149fa760cb144f180df9f', 'tests/MHD_COMP_ISOTH/stages/gen_lowbeta.py': '1c955b20775135e837577325dec3df282d86a5e2859d990228d2b5c5fb8fd7db', 'tests/MHD_COMP_ISOTH/stages/gen_lowbeta_mach.py': '9327e90abdeb9745fe67725034a4ffdea212f3966459d67c8623568099bf5163', 'tests/MHD_COMP_ISOTH/stages/gen_stage1.py': '0700519610bf5e96cad1519b505f39c8be9d39ecf0aa427d2337e616837eff76', 'tests/MHD_COMP_ISOTH/stages/gen_stage13.py': 'd6489904c344dcfd1f394a650001e2579d678b506fafe9759a538309e01c00f6', 'tests/MHD_COMP_ISOTH/stages/gen_stage14.py': 'c22c4f547578d84c995c1a60ca3dc21ce581b1347d6d525d67d0af5b319993c1', 'tests/MHD_COMP_ISOTH/stages/gen_stage15.py': 'd4cb1bfd49c05270dd093a94b7dd076580449e59c5af1452706aa12323ad7cbb', 'tests/MHD_COMP_ISOTH/stages/gen_stage16.py': '0c2d00e1ac423bc40855a2c51e18ea5219cb6496480bbdeebaac3f272cfb1666', 'tests/MHD_COMP_ISOTH/stages/gen_stage3.py': 'ca3b0138c8fcc550fe66bd0469aa9182727d9cc423a6350df286a45f7f7d28d8', 'tests/MHD_COMP_ISOTH/stages/gen_stage4.py': '0d4f5fdbf6b6d737fe77c92093d4346f7eeec6914a474d9d8343fc6429eb05d6', 'tests/MHD_COMP_ISOTH/stages/gen_stage5.py': 'eadf17c927234e4c7305fecec26a93a0782379fc7295219f39206a267964e066', 'tests/MHD_COMP_ISOTH/stages/gen_stage6.py': 'ad532f6e23356ea13a3e64a8b497c5bc1ab81cba6c4df4c0bb760a50af7ca088', 'tests/MHD_COMP_ISOTH/stages/gen_stage8.py': '7ef20b5aa2b09dca1ee56cce68408753ffd2f6ba1117bc3e7d21eb4ba052ea1a', 'tests/MHD_COMP_ISOTH/stages/incomp_regress.in': 'cb8f6749e23d2d0342178b3b00082893bfeb3f4a8e1a1d5a021356aee648f8b6', 'tests/MHD_COMP_ISOTH/stages/isoth_case.py': 'fbb8b5ee3abaa77624a87d4cb374f6b45b875aa0ad8be35383a4ffe84dd0e006', 'tests/MHD_COMP_ISOTH/stages/job.pbs-ps-fes-dev': '9097a9f61e1e40ecedc2927c2874e1b9542668b3479c1d94cca420618f1cfe26', 'tests/MHD_COMP_ISOTH/stages/judge_stage1.py': '3c85fe50a5c64a8ee6e22c7b38b228a8cff87825172eee418498478b5728be45', 'tests/MHD_COMP_ISOTH/stages/mhd_exact.py': '150dddb996ab676eee33b852fa02252596fc09927887f2a0d0ea1fc421b6614d', 'tests/MHD_COMP_ISOTH/stages/paths.py': '18ff5651865ba332885821aacee2b60b88dde5cdb15e395c4fc770b5b88bae2f', 'tests/MHD_COMP_ISOTH/stages/proto1d.py': '22cd354a6be096452f74da5b0cb0e05ba978bf78caa4f8bffa1a2ed1b632becf', 'tests/MHD_COMP_ISOTH/stages/proto_mhd1d.py': '2602c0badb518b3c5a91136d75d22ea6a1fcb67f6adc31a65f3796f8aff0373d', 'tests/MHD_COMP_ISOTH/stages/regen_inputs.py': '84d61625f0c428ed7e5693b43687952d00d346ad7df13d3dfc19f29fb8aef0d2', 'tests/MHD_COMP_ISOTH/stages/riemann_exact.py': 'a357e06680d31a4213051de27fd9d53ee92e758194256cc6157a3b6575077c58', 'tests/MHD_COMP_ISOTH/stages/stage2.py': 'e59f3d0c446722839498a9e6f0f6b8ba86946e6df47b568c21e63f34826e4d96', 'tests/MHD_COMP_ISOTH/stages/stage2_table.py': '25e18fd6ffdd5eec4e11e8d885b51afdc428b379da87bd06f443d5f18123da85', 'tests/MHD_COMP_ISOTH/stages/stage3.py': 'cc65107b5e4cafa96b185a2996f8b18bcf596d8de4553b81e52ddfdb86c633a6', 'tests/MHD_COMP_ISOTH/stages/stage3_aux.py': 'b5718b770d9f8f206ac13d2e37ab2618aaaf74a8e14782d226d49add2ead4945', 'tests/MHD_COMP_ISOTH/stages/stage3_nstep.json': '4402b171d5020944c4d58de9c23f0eda8fa3730707ef501bd004a36a5b7e9e2a', 'tests/MHD_COMP_ISOTH/stages/stage3_table.py': 'e79bf54c013c50add733e30e157be4d93571fdbff73febcaf45f862cc55f1660', 'tests/MHD_COMP_ISOTH/stages/svv3d.py': 'c8a36cb7f470fbf9ae548a6758abeb0e59921a6e8c5b1ab12bf722148e39fed0', 'tests/MHD_COMP_ISOTH/stages/test_compare_lowbeta_turb1.py': '291b2b6b99202a60b41ced51c2b21ba6463a18ab609d0e48f61cc9ee71367b97', 'tests/MHD_COMP_ISOTH/stages/test_lowbeta.py': 'e881b915dfc71dad39d63cb69139aeff4e78fdf5aae45798aa37389d5c05b930', 'tests/MHD_COMP_ISOTH/stages/test_lowbeta_mach.py': 'c365bc99ba85c2650976eba46ca1a011fb74efcb5cdd8a4a667df3c0729e1654', 'tests/MHD_COMP_ISOTH/stages/test_lowbeta_mach_analysis.py': '521e1f2c84383cfc742a5e75caa96eb655573b213f37f41835ff359470902020', 'tests/SRMHD_COMP_ISOTH/README.md': 'a092de8eedb00b60e215928cc977d35c6afa98dd3bcc36940a1cd20e0c37e961', 'tests/SRMHD_COMP_ISOTH/ref/srmhd_ref.py': '75c49674f97340550fd1a64a31b9e410ee98e4441eca53438fb3af6cf1e19407', 'tests/SRMHD_COMP_ISOTH/ref/test_srmhd_ref.py': '3fa1bdb11ea806648446efaa3fd89a4f85b4ea64bf382515866eac47c173bc55', 'tests/SRMHD_COMP_ISOTH/stages/analyze_1e.py': 'dc5263a9db5de2c3ca2dd635301820319b5fbb2668f921a5468e85264e2324a1', 'tests/SRMHD_COMP_ISOTH/stages/analyze_a1a3.py': 'a29f61a9a5ea70213a821e26a985e7cf3c68546f30fa5687f3e1d8e966828664', 'tests/SRMHD_COMP_ISOTH/stages/analyze_a3b.py': 'f884e94ea90e285ec4bb6c7e64f01335dfdaa4b0599d713283763ee2c57282f4', 'tests/SRMHD_COMP_ISOTH/stages/analyze_a4a5.py': '7ce46046e57546ded708bf5ee5d434e0a20c4e12d6703679768d388414f1bb27', 'tests/SRMHD_COMP_ISOTH/stages/analyze_a6.py': '58e46a1037eef2c46470815a27a8f251822417a8eb66c5c7bd739f56cfcf0350', 'tests/SRMHD_COMP_ISOTH/stages/analyze_ot2d_2b.py': '0a83b97a175b26f4a707e5bfc843e51f6f38bb2e84d30cb6e73f54519e8afe78', 'tests/SRMHD_COMP_ISOTH/stages/analyze_ot2d_2b_runs.py': 'a9d465b0aec30f4390f478746a47bcd4341a9d240c535c596f002723a25e2889', 'tests/SRMHD_COMP_ISOTH/stages/analyze_ot2d_2c.py': '5363da34b2adf30a34fe09b9bf5f706b42473d9719996e162a157bf409e49de3', 'tests/SRMHD_COMP_ISOTH/stages/analyze_ot2d_2c_runs.py': 'ac57b852a10d4534af3d424aed770350191ccd93edb08a19eb8bf52c5804fdfa', 'tests/SRMHD_COMP_ISOTH/stages/analyze_ot2d_calib.py': '6277d6b6ee3f7416ac80fcb21f19b6b57cd08bb1c4d80d562dc61e0b18c34adc', 'tests/SRMHD_COMP_ISOTH/stages/analyze_ot2d_mass.py': 'a8a5569d9a7313a32d0d242e1e039638fe277c67cb9cf7f8935f5e3f53a1427e', 'tests/SRMHD_COMP_ISOTH/stages/analyze_ot2d_mass_runs.py': '2c72eabb77d2d7326f789d7e54cfb71828a1a129b3d8aa87c4ffa852792790f2', 'tests/SRMHD_COMP_ISOTH/stages/analyze_ot2d_parent_calib.py': '6d033f24c5ce327b2ce21c638e60d930d14791f291bbed81fce7a3a97bc9a00a', 'tests/SRMHD_COMP_ISOTH/stages/analyze_reg.py': 'd8fb4c43f6b480dc745e0dd65d5b89f6be5a6a419ba0a812ac39b889324b47cf', 'tests/SRMHD_COMP_ISOTH/stages/analyze_stop_a6.py': 'd3e129339875333ff8ab6a4f6cf4985705ae9a162d669f6e6c3c99648c0a48fd', 'tests/SRMHD_COMP_ISOTH/stages/analyze_v2.py': '26a17b9a41ba66e445323b8f762ad1dc34ed9f0f63131306d04eb536f820b7e9', 'tests/SRMHD_COMP_ISOTH/stages/build_density_split.py': 'fd595e8849bdb7bf8c02e752e8a820624fe31479ef76c71abec6d6f064a52395', 'tests/SRMHD_COMP_ISOTH/stages/build_monitor_bmean.py': '3a91be1e5a4088db34527c4573983a20872d63ec26df7ea51f5101ac73b59fd8', 'tests/SRMHD_COMP_ISOTH/stages/check_driven_perf.py': 'c6b693cf9358152b00ba9c5255cf402604967fcb0d6e41a77708017d94256209', 'tests/SRMHD_COMP_ISOTH/stages/check_forcing.py': '13cebf104d27a0fb5f0a27c6eed2e82e4646815233a60f827deaa10467bc0e24', 'tests/SRMHD_COMP_ISOTH/stages/check_reg_stage_stats.py': 'd9698955a96c3e6e13cc33974a59e0ba4cc557c5675b08021a82ca0bcbace252', 'tests/SRMHD_COMP_ISOTH/stages/check_stop_a6.py': '7765c697a30948974fb45571d5328ee2750d758b80eedbc118c62dc4c4c7eef9', 'tests/SRMHD_COMP_ISOTH/stages/compare_a6_v2.py': '17cccb39d389e47d0c111e2270423b27eccfb9d8d77293d6bbc2b415e2fb7261', 'tests/SRMHD_COMP_ISOTH/stages/compare_rerun_a6.py': 'baa27568aa64ba40d4cc7e8b3faa76b2d1fbeec6e1743ad9fb4570dfee4d386d', 'tests/SRMHD_COMP_ISOTH/stages/compare_sigma0.py': 'ab5d3e83ecd5b610d20a5337c57948fae87f3cb112cbe030ca45fccd75ac95b9', 'tests/SRMHD_COMP_ISOTH/stages/cutoff.py': '1a66af4c3e23c1320f8cba4d83445e56c0df15ba950b07099c004bdee4e899d5', 'tests/SRMHD_COMP_ISOTH/stages/density_split_native.py': '0cd3ff0ffa65943c763ba2d4a5e1e43d29049aa883335b05436ca24aeaefadb1', 'tests/SRMHD_COMP_ISOTH/stages/density_split_native_spec.json': 'ccb398eff5cbe26b16dfb42a58c82ea7ce30d57bca3bc071c1349ed4d6fa45c3', 'tests/SRMHD_COMP_ISOTH/stages/diag_stop_a6.py': 'eae44094e07fd851aa959c0f8de6a371238447632ebfcf682b96522f1c74211e', 'tests/SRMHD_COMP_ISOTH/stages/driven_amplitude.py': '638e2f7e5bcbba23f81f9badcee4636567736ddefc3aa55e5b4559d4b2d2b527', 'tests/SRMHD_COMP_ISOTH/stages/driven_grid.py': '09cf00f157147c5386102395419e3bed8b2a87b2cf7973dc78a42dad21e95cee', 'tests/SRMHD_COMP_ISOTH/stages/driven_long.py': 'b1e7277c26c05f5f9c6390969290c1b88b0aeb1e40e6cee88e793bda9fa60c65', 'tests/SRMHD_COMP_ISOTH/stages/driven_n128_probe.py': '635916c2f5ddf39e4fae53b2ecc54de66b0fcb478294d95b7d89eee7bf5d05b8', 'tests/SRMHD_COMP_ISOTH/stages/driven_weak.py': '5b841aae38027e4067a32575078ca9552770bb34ff212b283cb6a8cf42ee3d3e', 'tests/SRMHD_COMP_ISOTH/stages/gen_a1a3.py': '0d81a5ba051fc783db11d1fd2b409d389b2b06f6be1608b3c23bd7adae21efa2', 'tests/SRMHD_COMP_ISOTH/stages/gen_a3b.py': '3bd32644d743b225b6e2f7120f54cc1401eb3e4ee39d0623ceaa0f9b85d77c56', 'tests/SRMHD_COMP_ISOTH/stages/gen_a4a5.py': '9e0210a4f4581626ab6ea886944e2d903d7aeb586682670eeaf21c3ffc33d9ad', 'tests/SRMHD_COMP_ISOTH/stages/gen_a6.py': 'e80bda6352bd68734dba8abfb511fda7a048b67fc906199197a7501dd8c76921', 'tests/SRMHD_COMP_ISOTH/stages/gen_a6_rerun.py': '3d57331699eaf54b6a5a2bcecb0660ae6265b000bad5af1a7add43b517eaea22', 'tests/SRMHD_COMP_ISOTH/stages/gen_driven_perf.py': '001fb339c213a073c69f5d65c833aa385c5506dae8912cdbcd7566a218d8b392', 'tests/SRMHD_COMP_ISOTH/stages/gen_ic.py': '7e1d33eaea760d3b7a1156d14b3cbdd007777e807d4dbaa3817211442bf42d19', 'tests/SRMHD_COMP_ISOTH/stages/gen_ot2d.py': '070dfc355876354237b6161726dcaac27706b5f9dc319c9d45d01163cc377e07', 'tests/SRMHD_COMP_ISOTH/stages/gen_ot2d_2b.py': 'a9569908c747830729db032c572e352d88c3e4b8fe1235db9125ea04e75ad14a', 'tests/SRMHD_COMP_ISOTH/stages/gen_ot2d_2c.py': '0f5a34c24a43bd3e75b0e7cf9442b40e6c05f2a1be8b1d3a161142e1a41ca38b', 'tests/SRMHD_COMP_ISOTH/stages/gen_ot2d_mass.py': '8139cc34e6b1123a714cbed38b8f49ea651ad3a968294421305544b334befe83', 'tests/SRMHD_COMP_ISOTH/stages/gen_ot2d_parent_calib.py': '8ecf72f7d479922c1f1c383b250f703d0a06ddbda4eda74ac4f9150ec3054303', 'tests/SRMHD_COMP_ISOTH/stages/gen_v2.py': '1639f3a88388a936c2fc7eadf494763f6272df58a11a61267f121a469e5c866c', 'tests/SRMHD_COMP_ISOTH/stages/isoth_rhs3d.py': '4a44ba057d4e4c4b8bbd996ccaffa6a184d773473307003a4aa7210b74409867', 'tests/SRMHD_COMP_ISOTH/stages/job-density-split-native.sh': '97c39ff1957869db72d472c7e421b8b790bdc51f55607e430a518a58c035b4e4', 'tests/SRMHD_COMP_ISOTH/stages/job-driven-amplitude.sh': '50101592cf460f4f77236b14773d6d511e8f490b1be2b1de407360e6e8137bbc', 'tests/SRMHD_COMP_ISOTH/stages/job-driven-grid.sh': '26db0b2c1158a617b51f4846638e68156d63bf1c2562705c646a826f3330dd18', 'tests/SRMHD_COMP_ISOTH/stages/job-driven-long.sh': 'ed5e0f9d8bf6e01bdf5d5a5d3ff413b1f5b2881a3381152a116074004478de22', 'tests/SRMHD_COMP_ISOTH/stages/job-driven-n128-probe.sh': 'a91a7a80c88d471b0549caedfee0d9975330fbabef973a47bc93ab7852d5b492', 'tests/SRMHD_COMP_ISOTH/stages/job-driven-perf.sh': '157e3ab0abbba95e5780f77676d5260a0dfafe92150c4d53986009f395a13ef5', 'tests/SRMHD_COMP_ISOTH/stages/job-driven-weak.sh': '81d22a8a5601613ecb2dffd7bf502e45f0a3b9006406de0ae911c1eaf4d550cc', 'tests/SRMHD_COMP_ISOTH/stages/job-forcing.sh': '14e85d2826a5c4c929fc7e6ec9d25608ef382e423a5e11eac745359a372aaebf', 'tests/SRMHD_COMP_ISOTH/stages/job-monitor-bmean.sh': 'cc963daf022af6e3b54f2eb25f2375fa9e4f8eb6ff8bf4a193890a9c81e8c8b5', 'tests/SRMHD_COMP_ISOTH/stages/job-ot2d-2b.sh': '7d87d04b8d2d573336d23e7bb265163582aeb9ef66518f2bd0dee7ba99642030', 'tests/SRMHD_COMP_ISOTH/stages/job-ot2d-2c.sh': 'fdedde609001760904e1178586dc5cd629d6ca2fc6b2d57193f0d6e469047761', 'tests/SRMHD_COMP_ISOTH/stages/job-ot2d-mass.sh': '4272937f4e4de6cca3a7b636eda95c6be5efb7f01dd2193639a8bc6ca4a1c6ee', 'tests/SRMHD_COMP_ISOTH/stages/job-tsubame-cpu.sh': '71e500af124a9b467b119afb128f98656c5fef8976253125ac112114d3bde008', 'tests/SRMHD_COMP_ISOTH/stages/job-tsubame-reduce.sh': '9ab0eb443aed52b7475cf8db407f0c1c92edcc72727d15d58c6edd10a176afde', 'tests/SRMHD_COMP_ISOTH/stages/job-tsubame-reg.sh': '7e77fe2c88fbabbd3f49120dd9b1b3141842cf4775fa1368e04359e01300c3a3', 'tests/SRMHD_COMP_ISOTH/stages/job.pbs-ps-fes-dev': 'c8a60f205dfee0cbc6456a372e5572c9883c2aae007756179da83158e0a2f12c', 'tests/SRMHD_COMP_ISOTH/stages/monitor_bmean_validation.py': 'f7623f12d89ce5010f7cd7523a3f03ae57dd118b257ea39394e2b0af636b04b9', 'tests/SRMHD_COMP_ISOTH/stages/ot2d_2b_reference.py': 'f714d2cb89501edcbcae8bc763981eac736141acf1e086aa9e78fcded890968b', 'tests/SRMHD_COMP_ISOTH/stages/ot2d_2c_diagnostics.py': '46b0662bb23f15427756de5e6f2a4c157df82c3e8abbe4504fae2a5c8f62cdf5', 'tests/SRMHD_COMP_ISOTH/stages/ot2d_compare.py': 'fae304b1e5dcc9d294168ffba3547ec609e8c7938aac4c684caeb30f67dde32f', 'tests/SRMHD_COMP_ISOTH/stages/plot_1e.py': '000296befa2120439287b1d4dddad4142c4d3aee3df9b38ae17a84bfec3b32f6', 'tests/SRMHD_COMP_ISOTH/stages/plot_a4a5.py': 'cf79ae06c18a1f352ab73789fb50a98c6489308cba99ba3be17181a7fa02dfb0', 'tests/SRMHD_COMP_ISOTH/stages/plot_a6.py': 'bbeffb06b4ae86e812c29b801a4e876286cb51dc84c18afca5d206e753b33f9e', 'tests/SRMHD_COMP_ISOTH/stages/plot_a6_v2.py': 'b51722325447c4a7c6843103802832d4b84e6b1ad295d89b8d07c8141ba7357e', 'tests/SRMHD_COMP_ISOTH/stages/plot_sigma0.py': '064bda501187a17769ccb8edf3c5e0ec04a8a360cf0e09ad8045748076be288e', 'tests/SRMHD_COMP_ISOTH/stages/plot_stop_a6.py': '2247ea96771b539aca4dcd78d507696491f1b9fff7972e0e2c9e2c722631cc31', 'tests/SRMHD_COMP_ISOTH/stages/plot_stop_v2.py': '5c0652fe0ff75554ff0165349233720156aa54a8155619e4f666d580b6e3b15e', 'tests/SRMHD_COMP_ISOTH/stages/prepare_ot2d_2b_resume.py': '163aea15ca9cbacb9304907268d5d6f62006546c5d684f362ec3fcd31241331b', 'tests/SRMHD_COMP_ISOTH/stages/reduce_a6.py': '05efff52c1969dba169002a832fe6e2470376891aad7d7724abb3013a66bd410', 'tests/SRMHD_COMP_ISOTH/stages/reduce_out3d.py': '3ec51ba45275deed49180d56ba124fb0c37cb530debe6ccc6b49049852ba8c97', 'tests/SRMHD_COMP_ISOTH/stages/srmhd_case.py': '93ccc12ea7aac30dcf796c43f77d1bb24ed54d7e89e37e9f36a9f7a1564ba52f', 'tests/SRMHD_COMP_ISOTH/stages/srmhd_forcing.py': 'a58dccad0071ffd30290e60ebcedee1d2ce7a7e827bd21156bb32a96728fc3b8', 'tests/SRMHD_COMP_ISOTH/stages/srmhd_reg.py': '2f500f8bddfff805c5b85e9698e93e2b87fe1a7250b606f878dded3d58f26f95', 'tests/SRMHD_COMP_ISOTH/stages/srmhd_rhs3d.py': '7891fae4f6658bae0ef7a7e6a05a9ef7ce276253b6a8c15efd610f3d3bc37655', 'tests/SRMHD_COMP_ISOTH/stages/stop_v2.py': '5f4742e06d0e5469cca161cb603bbc250bff9109c420a5d9a439d4f4af2ef6c8', 'tests/SRMHD_COMP_ISOTH/stages/test_analyze_1e.py': '2ab2dab86d59e9a5e7d7f5d11241998c35b5599b2c123a2fded847dfae615c15', 'tests/SRMHD_COMP_ISOTH/stages/test_analyze_a1a3.py': 'de351dd49a1b56b7ef0a9b67c3604171e3d1b2b53448b5399452a54fb27e4492', 'tests/SRMHD_COMP_ISOTH/stages/test_analyze_a3b.py': '3702914c4514145b8f526ffc838dac266afadee16695647053feedabf48c2781', 'tests/SRMHD_COMP_ISOTH/stages/test_analyze_a4a5.py': '4fc99fc50a4c89327513979e2979a7e6057dfeae759abe8f34162ecb8bdbafd6', 'tests/SRMHD_COMP_ISOTH/stages/test_analyze_a6.py': 'f8dd018279b89a94e3e776e366b3d347980e1b2b62a83b5dbc02b8d50727cabc', 'tests/SRMHD_COMP_ISOTH/stages/test_analyze_ot2d_2b.py': 'c59ca867208bc841507cc9ab6e3cc4ced2e3831cfd3a762b3607f85c4524f030', 'tests/SRMHD_COMP_ISOTH/stages/test_analyze_ot2d_2b_runs.py': '469ea7e1b82401e658e7d141220f4fcdffa30920c6e1a3ca7feaffdb220c6115', 'tests/SRMHD_COMP_ISOTH/stages/test_analyze_ot2d_2c.py': 'cc4b81bd087447f635c9df6b27bbebda5373f7c0161c4b254f1337abc02e56cc', 'tests/SRMHD_COMP_ISOTH/stages/test_analyze_ot2d_2c_runs.py': 'f43aa218b177c88cdeff6b42ad26d97a9a1fcce0ff4f09a6a0a5c7ad2ba53384', 'tests/SRMHD_COMP_ISOTH/stages/test_analyze_ot2d_calib.py': 'f0bb8f787bc132a448133b58b7e4b0a0e868def563f94b2087a7c3b6641b6a52', 'tests/SRMHD_COMP_ISOTH/stages/test_analyze_ot2d_mass.py': 'd91a704f54fe1fa88ed4b59af025ce657cc433ad8b1b12b0f8c3f0e81270e7fc', 'tests/SRMHD_COMP_ISOTH/stages/test_analyze_ot2d_mass_runs.py': '2349168407d99436d15c4cc9ccc90e947732f6beeaed35041dc06e71546a0f29', 'tests/SRMHD_COMP_ISOTH/stages/test_analyze_ot2d_parent_calib.py': '2775259229befbb784050cb422c0d9516341af3b2eb0ad38447b7c8ed43ed187', 'tests/SRMHD_COMP_ISOTH/stages/test_analyze_reg.py': '5fc0c79226aec1a2498c32c215a86204ecc9eb8d133b48285f41a3b5435efb50', 'tests/SRMHD_COMP_ISOTH/stages/test_analyze_stop_a6.py': 'f88b91bada6df1b9ec3e95c279c9fc69b9ee0d3744ae366f7ee2279d25bfdd58', 'tests/SRMHD_COMP_ISOTH/stages/test_analyze_v2.py': '1fc14ad858499ef6c2d3250d2d9388acf3272c55bcc7462b3bfdffcf7da3f483', 'tests/SRMHD_COMP_ISOTH/stages/test_check_driven_perf.py': '0ec1eed56ad8d928e653108bf2b2375abb1de259d26455253fcf30dcd5a3e84a', 'tests/SRMHD_COMP_ISOTH/stages/test_check_forcing.py': 'f9b963c66df651c4fda9cc57f4653c9a2bb09f5854f05bc2eca7e56098af1150', 'tests/SRMHD_COMP_ISOTH/stages/test_check_reg_stage_stats.py': 'e2772a62777a0fc7bff41afe92bde9af133a009038ab00dae5bcde29c5cfab32', 'tests/SRMHD_COMP_ISOTH/stages/test_compare_a6_v2.py': 'cb296016ddddf906002c7a91314ec77a8e593c2a2739bb2c0e6992755fe1d4ff', 'tests/SRMHD_COMP_ISOTH/stages/test_compare_rerun_a6.py': '6eabe53e1e87220e01dd13f52400bb40a2f336812407c3fae1104cf2116414f9', 'tests/SRMHD_COMP_ISOTH/stages/test_density_split_native.py': 'e688cbaebdef3af87511ae3a52803ae9ae17e97d160a5331fd4490bdc5db977d', 'tests/SRMHD_COMP_ISOTH/stages/test_diag_stop_a6.py': '909a128ad77616f7442028ebb9a891270d3bbf398a92f59425fdcf9a4e8a6bcf', 'tests/SRMHD_COMP_ISOTH/stages/test_driven_amplitude.py': 'cf1eb350b4839f56c5ca44c735a528dfd44be4e7f4fdb6c53372334eb184cd8c', 'tests/SRMHD_COMP_ISOTH/stages/test_driven_grid.py': '2ee67a496eda9aeb4cd972b03d5eeaef5abdcd29bca2782433189adc3f54d558', 'tests/SRMHD_COMP_ISOTH/stages/test_driven_long.py': '210a9cdf59e6539641e7ffd1f354565504b15cea056fbcb32a0e126f53b4df10', 'tests/SRMHD_COMP_ISOTH/stages/test_driven_n128_probe.py': '50f6295ae07e0a393c15ad683b0924f065da431df2383cbaa2e15f212d504e24', 'tests/SRMHD_COMP_ISOTH/stages/test_driven_weak.py': '038bdb1e9ff81e8b746cc732fb09ef96871389ddc9a57005f31c1dcf1fd53202', 'tests/SRMHD_COMP_ISOTH/stages/test_gen_driven_perf.py': 'c5be0db441596478a9ba13fa14bf9a6d39fe1d531d48492b423ebfdfaa9c59eb', 'tests/SRMHD_COMP_ISOTH/stages/test_gen_ot2d.py': 'ab824bb43a3bc7e177f3225f899467a5c1fbf433869551baf80f386b3592e6ae', 'tests/SRMHD_COMP_ISOTH/stages/test_gen_ot2d_2b.py': '4a36dea645b43a0e3f2ff4c51cb88c8bc86f0df0d76fc0d11c5e7a826277d57e', 'tests/SRMHD_COMP_ISOTH/stages/test_gen_ot2d_2c.py': '94749c9b9b32cd2f47aa543a0e248e4ae137687170f7db0a7eb4df9eaff20f39', 'tests/SRMHD_COMP_ISOTH/stages/test_gen_ot2d_mass.py': '930421e973e044002bec90f71db6181518db5b8518c1f222a87d57d734c51642', 'tests/SRMHD_COMP_ISOTH/stages/test_gen_ot2d_parent_calib.py': '541b7d47ae5f051e3725143dab2d62a53a200a38499b3d908324af86dcc2d149', 'tests/SRMHD_COMP_ISOTH/stages/test_job_ot2d_2b.py': '8f249a30c9314ee62bb812133497a6976e5da6eaae078ac52cd6b329688dd7bb', 'tests/SRMHD_COMP_ISOTH/stages/test_job_ot2d_2c.py': '9650b79a4bad5cf491f5a7083eac6a9fab53c21b1361b7228f68973f1918a27f', 'tests/SRMHD_COMP_ISOTH/stages/test_job_ot2d_mass.py': '1262e799c94638a86653eda7811c0922f84421bd8e7557c46013660ebfe9153b', 'tests/SRMHD_COMP_ISOTH/stages/test_monitor_bmean_validation.py': 'c96aa1825c2a71048b39e076509acdad80edd633e228eea4026859c6514fa6e8', 'tests/SRMHD_COMP_ISOTH/stages/test_ot2d_2b_reference.py': '9486d9fe3794a13d0bb473de137ff9c63be3c7133a2d75dbfb90c5198cb71d4c', 'tests/SRMHD_COMP_ISOTH/stages/test_ot2d_2c_diagnostics.py': '0143acc0830af2f25c5895a680b4a9954d7059e2a1b6219e5dbeca9fdaac629c', 'tests/SRMHD_COMP_ISOTH/stages/test_ot2d_compare.py': 'f3da3300ce0326fd59751ce4eb6a71119254796d52c62f9d43b27798d01424f1', 'tests/SRMHD_COMP_ISOTH/stages/test_prepare_ot2d_2b_resume.py': '6415ba02cc6f322306703e745cc3a69d03e5cce0be45c8b8abb8a377ed353c67', 'tests/SRMHD_COMP_ISOTH/stages/test_reduce_a6.py': 'b105decdbf3240ecbca592af84edcabb986140205bdbd6297ee6fc6b29bdbd01', 'tests/SRMHD_COMP_ISOTH/stages/test_srmhd_forcing.py': '3b1688b5349ac8eee5c8be7ff60b925a72a15ab9622d5c57f2afe9a86336fcfd', 'tests/SRMHD_COMP_ISOTH/stages/test_srmhd_reg.py': 'c894a25670d568d818ccb37050695efa78f74314be22ca555fc4dbdc72245ec2', 'tests/SRMHD_COMP_ISOTH/stages/test_srmhd_rhs3d.py': '666a2971dd755820c9a8697199432cb0aeda0dc6e1e0258474cbe9780e0cecef', 'tests/SRMHD_COMP_ISOTH/stages/test_stop_v2.py': 'c039b51f804675ee6fe8158ba36d417683181b4f4b216efc5c80ab2a8900e15b', 'tests/SRMHD_COMP_ISOTH/unit/check_external.py': '19c7d63cc2e457dd31c6e7badf8593f3753f45f12c566b0d14956e20e6967f02', 'tests/SRMHD_COMP_ISOTH/unit/forcing_driver.F90': '42c23666394a243a74f01958417b05a5fc98b9f6bb8b7ac8d3b5574f6a001407', 'tests/SRMHD_COMP_ISOTH/unit/forcing_grid_driver.F90': '7c26609cca73bc61346ae0c91cfb923819e8a5d3677febd22746855a173bbb87', 'tests/SRMHD_COMP_ISOTH/unit/get_monitor_sums_driver.F90': '9d14afb189af8c98157de76a8d75181f390e3603eb421ecdb3057ef89687736a', 'tests/SRMHD_COMP_ISOTH/unit/recovery_driver.F90': 'b0fa38d96a59542f948574cb39e36950a1a6af087da06585b9b63ec139b94ffe', 'tests/SRMHD_COMP_ISOTH/unit/reg_stage_stats_driver.F90': '76859e4fce65622b3452d48c8021d9f3bfa82d4dbfd8ede571a8ee7f129397d4', 'tests/SRMHD_COMP_ISOTH/unit/test_forcing_amplitude_fortran.py': 'd5ec797513df731af22d42cf089d5694d54d810ff6c8786acda75a0ad1359c1a', 'tests/SRMHD_COMP_ISOTH/unit/test_forcing_fortran.py': 'abf784e41c07850fac99d31f4426022b078917e93e1fd4d054e60063ba91410b', 'tests/SRMHD_COMP_ISOTH/unit/test_forcing_grid_fortran.py': '30344bb201cf9d0d086776a735565d48f6e79ea093964f9df1121e92ff9571bd', 'tests/SRMHD_COMP_ISOTH/unit/test_get_monitor_sums_fortran.py': '5ae9abe1864dc692fa205e46236d992f697b6ab3af90991849c804783db9327d', 'tests/SRMHD_COMP_ISOTH/unit/test_recovery_fortran.py': 'a60a8aa79725e1a664937141b51980ea2f6cb5f9de7d9afb5cbcd8a4960bee27', 'tests/SRMHD_COMP_ISOTH/unit/test_reg_stage_stats_fortran.py': '36c81343c0e8415addae5fa2af073ecc11ea47f237ff28bec9d7dff6b12ed5cb'}

# END FROZEN SOURCE FRAGMENT

# BEGIN FROZEN ANALYSIS FRAGMENT (private names only renamed)
"""Allocation-only, read-only N64 one-step checks using frozen analysis344.

This fragment never imports scientific modules until its explicit caller guard
and independent analysis authority have passed. It does not authenticate the
new case: the worker must bind its case/input/IC/native/binary first.
"""
import ast
import copy
import hashlib
import importlib.util
import json
from pathlib import Path, PurePosixPath
import re
import sys
from types import SimpleNamespace


def _analysis_need(condition, message):
    if not condition:
        raise ValueError(message)


def _analysis_digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def _analysis_plain(path, directory=False):
    p = Path(path)
    _analysis_need(p.is_absolute() and p == p.resolve(), 'analysis path must be absolute/canonical')
    _analysis_need(all(not x.is_symlink() for x in (p,) + tuple(p.parents)), 'analysis symlink forbidden')
    _analysis_need(p.is_dir() if directory else p.is_file(), 'analysis regular path missing')
    return p


def _analysis_safe(root, relative):
    _analysis_need(type(relative) is str and '\\' not in relative, 'invalid relative analysis path')
    r = PurePosixPath(relative)
    _analysis_need(not r.is_absolute() and r.parts and all(x not in ('', '.', '..') for x in relative.split('/')),
               'unsafe relative analysis path')
    return _analysis_plain(Path(root).joinpath(*r.parts))


def _analysis_json(path):
    def unique(pairs):
        out = {}
        for key, value in pairs:
            _analysis_need(key not in out, 'duplicate analysis JSON key')
            out[key] = value
        return out
    def invalid(value):
        raise ValueError('nonfinite analysis JSON constant')
    return json.loads(Path(path).read_text(), object_pairs_hook=unique, parse_constant=invalid)


def _analysis_authority(s):
    a = s['analysis_authority']
    root = _analysis_plain(a['root'], directory=True)
    mf = _analysis_safe(root, a['manifest'])
    sm = _analysis_safe(root, a['source_manifest'])
    _analysis_need(_analysis_digest(mf) == a['manifest_sha256'] and
               _analysis_digest(sm) == a['source_manifest_sha256'], 'analysis authority pins differ')
    manifest, sources = _analysis_json(mf), _analysis_json(sm)
    _analysis_need(type(a['identity']) is dict and a['identity'] and
               all(manifest.get(k) == v for k, v in a['identity'].items()), 'analysis MF identity differs')
    _analysis_need(type(a['source_count']) is int and a['source_count'] == 344 and
               type(sources) is dict and len(sources) == 344, 'analysis runtime344 required')
    _analysis_need(manifest['source_manifest_sha256'] == a['source_manifest_sha256'], 'analysis MF/source tuple differs')
    for relative, pin in sources.items():
        _analysis_need(type(pin) is str and re.fullmatch('[0-9a-f]{64}', pin), 'invalid source SHA')
        path = _analysis_safe(root, relative)
        d = manifest['files'][relative]
        _analysis_need(d['sha256'] == pin and path.stat().st_size == d['size_bytes'] and
                   _analysis_digest(path) == pin, 'analysis source bytes differ: ' + relative)
    helpers = {p: h for p, h in sources.items() if p.endswith(('.py', '.json'))}
    _analysis_need(type(a['helper_source_paths']) is list and
               a['helper_source_paths'] == sorted(helpers) and a['helper_sha256'] == helpers,
               'complete analysis Python/JSON source map differs')
    checker = _analysis_safe(root, a['checker_path'])
    _analysis_need(a['checker_path'] == 'tests/SRMHD_COMP_ISOTH/stages/density_split_native.py' and
               sources[a['checker_path']] == '7909bee84f598eaab979cd9031489c59b1b36e317082b7764ff9918056c9e347',
               'frozen extracted checker identity differs')
    functions = {n.name for n in ast.parse(checker.read_bytes()).body if isinstance(n, ast.FunctionDef)}
    _analysis_need({'check_outputs', 'packages', 'make_map'} <= functions, 'extracted checker API missing')
    return a, root, sources, checker


def _analysis_import_closure(root, sources, checker):
    """Audit static project imports without importing any numerical module."""
    model = 'tests/SRMHD_COMP_ISOTH/'
    candidates = {}
    for relative in sources:
        if relative.startswith(model) and relative.endswith('.py'):
            name = PurePosixPath(relative).stem
            _analysis_need(name not in candidates, 'ambiguous project import name')
            candidates[name] = relative
    pending = ['gen_ic', 'srmhd_case', 'srmhd_rhs3d', 'srmhd_reg', 'check_driven_perf']
    closure = {}
    while pending:
        name = pending.pop()
        if name in closure:
            continue
        relative = candidates[name]
        closure[name] = relative
        tree = ast.parse(_analysis_safe(root, relative).read_bytes())
        for node in ast.walk(tree):
            dependencies = []
            if isinstance(node, ast.Import):
                dependencies = [x.name.split('.')[0] for x in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module:
                _analysis_need(node.level == 0, 'relative project imports need explicit review')
                dependencies = [node.module.split('.')[0]]
            pending.extend(x for x in dependencies if x in candidates and x not in closure)
    return closure


def _analysis_modules(root, sources, closure):
    for name, relative in closure.items():
        if name in sys.modules:
            module = sys.modules[name]
            _analysis_need(module is not None and getattr(module, '__file__', None) is not None,
                       'project module has no authenticated file: ' + name)
            _analysis_need(_analysis_plain(module.__file__) == _analysis_safe(root, relative),
                       'project module origin collision: ' + name)
    # Include dynamically loaded project helpers, not only static closure names.
    for module in tuple(sys.modules.values()):
        filename = getattr(module, '__file__', None) if module is not None else None
        if not filename:
            continue
        path = Path(filename)
        try:
            relative = path.relative_to(root).as_posix()
        except ValueError:
            continue
        _analysis_need(relative in sources and relative.endswith('.py') and
                   _analysis_digest(_analysis_plain(path)) == sources[relative], 'unbound loaded project module')


def load_step_checker(s, guard):
    """Return {checker,packages,authority}; guard is a no-argument callable.

    Imports only frozen runtime344. It is distinct from the compiled332/binary
    authority and is not patched to accept a new root. Refuse origin collisions.
    """
    _analysis_need(callable(guard), 'explicit allocation worker guard required')
    guard()
    a, root, sources, checker_path = _analysis_authority(s)
    closure = _analysis_import_closure(root, sources, checker_path)
    _analysis_modules(root, sources, closure)
    guard()
    name = '_partition_analysis_checker_' + sources[a['checker_path']]
    _analysis_need(name not in sys.modules, 'step checker must be freshly imported in its worker')
    module_spec = importlib.util.spec_from_file_location(name, checker_path)
    checker = importlib.util.module_from_spec(module_spec)
    # Deliberately do not replace checker ROOT/HERE/guards/packages or globals.
    module_spec.loader.exec_module(checker)
    _analysis_need(checker.ROOT == root and checker.HERE == checker_path.parent, 'checker original origin differs')
    guard()
    packages = checker.packages()
    _analysis_modules(root, sources, closure)
    _analysis_authority(s)
    return SimpleNamespace(checker=checker, packages=packages,
                           authority=dict(root=str(root), manifest_sha256=a['manifest_sha256'],
                                          source_manifest_sha256=a['source_manifest_sha256'],
                                          checker_sha256=sources[a['checker_path']], source_count=344),
                           closure=closure, sources=sources, root=root)


def check_one_step(run, cj, s, guard):
    """Check one already-authorized step; never write a result or exit_status.

    The caller validates new input/source/context/binary/IC before this call.
    Primitive recovery and monitors use original physical coefficients. N64
    avoids Map.run/step/rhs: it is not an alpha1 evolution oracle. The existing
    signed budget is reported only; no new terminal norm/method comparison.
    """
    guard()
    _analysis_need(type(cj) is dict and cj['N'] == 64 and cj['nstep'] == 1 and
               cj['reg_on'] is False and cj['density_diffusion_form'] == 'split_D' and
               cj['budget_columns'] == 22 and not cj['expected_rejection'], 'one-step N64 split/RJD-off scope differs')
    case = copy.deepcopy(cj)
    run = _analysis_plain(run, directory=True)
    loaded = load_step_checker(s, guard)
    q = loaded.packages
    g = q.G.Grid(64, 64, 64)
    ic = run / 'ic'
    _analysis_need(_analysis_plain(ic, directory=True) == ic and
               {p.name for p in ic.iterdir()} == {n + '.dat' for n in loaded.checker.FIELDS} | {'time.dat'},
               'initial exact eight-file set differs')
    for field in loaded.checker.FIELDS:
        _analysis_need(_analysis_safe(run, 'ic/' + field + '.dat').stat().st_size == 16 * 64**2 * 33,
                   'initial native record size differs')
    _analysis_safe(run, 'ic/time.dat')
    guard()
    lnD, momentum, magnetic, initial_time = q.G.read_restart(str(ic), g)
    u0 = q.np.asarray([lnD] + list(momentum) + list(magnetic))
    _analysis_need(initial_time == 0 and u0.shape == (7, 64, 64, 33) and
               u0.dtype == q.np.dtype('complex128') and bool(q.np.isfinite(u0).all()),
               'initial zero-origin native field shape/dtype/finite differs')
    # check_outputs filters u0 once for initial monitors, final restart is raw.
    result = loaded.checker.check_outputs(run, case, g, u0)
    guard()
    _analysis_modules(loaded.root, loaded.sources, loaded.closure)
    _analysis_authority(s)
    _analysis_need(cj == case, 'checker unexpectedly mutated supplied case metadata')
    return dict(checker_result=result, analysis_authority=loaded.authority,
                analysis_scope='N64_one_analysis_physical_schema_clock_CFL_semimass',
                physical_coefficients_unmodified=True, evolution_mirror_performed=False,
                signed_budget_classification='reported_only',
                nondefault_integrator_accuracy_assessed=False,
                long_driven_mass_loss_cause_or_cure_assessed=False)

# END FROZEN ANALYSIS FRAGMENT


def authenticate_step(s,H,state,snapshot):
    rule=s['step_fixture_authority'];origin,mf=H._dipp_origin(rule,snapshot)
    for name,desc in [('calliope.in',rule['calliope_in']),('case.json',rule['case_json'])]:
        path=H._dipp_bound_leaf(origin,mf,rule['case_prefix']+'/'+name,snapshot,desc)
        if name=='calliope.in':need(path.read_text()==s['step_original_input_text'],'step original NML differs')
        else:need(strict_json(path)==s['step_original_case'],'step original case differs')
    need(set(rule['ic_descriptors'])==set(s['fields']) and len(s['fields'])==8,'exact step IC8 required')
    for leaf,d in rule['ic_descriptors'].items():H._dipp_bound_leaf(origin,mf,rule['case_prefix']+'/ic/'+leaf,snapshot,d)
    need(hashlib.sha256(s['step_input_text'].encode()).hexdigest()==s['step_input_sha256'],'step NML pin differs')
    # Only nstep changes; all physical coefficients, h, zero-origin and cadence stay frozen.
    old=s['step_original_input_text'].splitlines();new=s['step_input_text'].splitlines()
    need(len(old)==len(new),'step NML lines differ');diff=[(a,b) for a,b in zip(old,new) if a!=b]
    need(len(diff)==1 and re.fullmatch(r'\s*nstep\s*=\s*1024\s*',diff[0][0]) and re.fullmatch(r'\s*nstep\s*=\s*1\s*',diff[0][1]),'only nstep1024->1 permitted')
    state['step_provider']=(origin,rule)
    a=s['build_reference'];ref,mf=H._dipp_origin(a,snapshot)
    state['reference_logs']={n:H._dipp_bound_leaf(ref,mf,n,snapshot,d).read_text() for n,d in a['logs'].items()}
    state['built']=strict_json(H._dipp_bound_leaf(ref,mf,'audit/build_receipt.json',snapshot,a['build_receipt']))
    need(state['built']['pass_'] is True and state['built']['compile_flags']==s['compiler']['flags'],'build reference differs')
    # Scientific checker authority is distinct from compiled Q source332.
    ar,aroot,analysis_sources,_=_analysis_authority(s)
    for name in (ar['manifest'],ar['source_manifest']):snapshot[str(aroot/relative(name))]=descriptor(aroot/relative(name))
    for name,pin in analysis_sources.items():
        path=plain(ar['root'])/relative(name);snapshot[str(path)]=descriptor(path);need(snapshot[str(path)]['sha256']==pin,'analysis source differs')


def _build(H,s,state,root,audit,deadline):
    resource=s['selected_design']['resource'];admission(deadline,resource['build_admission_s'])
    work=plain(root/'build_density_if_step_probe');need(not work.exists(),'exclusive fresh build required');work.mkdir();state['work']=work
    q=plain(s['q_authority']['root'])/relative(s['q_authority']['source_prefix'])
    source={n:plain(q/relative(n)).read_bytes() for n in s['source_contract']['q_sources']}
    candidate=make_step_sources(source,s);expected=s['source_contract']['candidate_sources']
    need(len(expected)==332 and set(candidate)==set(expected) and all(hashlib.sha256(candidate[n]).hexdigest()==pin for n,pin in expected.items()),'candidate332 source contract differs')
    state['source_transformations']=1;state['if_coefficient_argument_sites']=7
    write_json(audit/'Q_source_map.json',s['source_contract']['q_sources'])
    write_json(audit/'source_transform_receipt.json',dict(pass_=True,source_files=332,source_transformations=1,changed_paths=s['source_contract']['changed_paths'],if_coefficient_argument_sites=7,source_contract_sha256=s['source_contract_sha256'],Q_sources=s['source_contract']['q_sources'],candidate_sources=expected,production_source_edits=False))
    for name,pin in expected.items():
        target=plain(work/relative(name));target.parent.mkdir(parents=True,exist_ok=True)
        with target.open('xb') as handle:handle.write(candidate[name])
        need(descriptor(target)['sha256']==pin,'candidate copy differs');state['copied'][name]=pin
    write_json(audit/'copied_source_before.json',expected)
    (work/'arch').mkdir(exist_ok=True);copy_new(s['dependencies']['arch']['resolved_path'],work/'arch/tsubame.in')
    state['copied_dependencies']={'arch/tsubame.in':normalized(s['dependencies']['arch'])}
    need(descriptor(work/'arch/tsubame.in')==state['copied_dependencies']['arch/tsubame.in'],'architecture copy differs');write_json(audit/'copied_dependencies.json',state['copied_dependencies'])
    for option in ('--version','--showme','--showme:command'):
        name='audit/compiler_'+option.replace('-','').replace(':','_')+'.log';log=root/name
        H._dipp_run([s['compiler']['mpif90'],option],work,log,15,380,deadline,root,resource)
        need(log.read_text()==state['reference_logs'][name],'compiler identity differs')
    need(s['compiler']['make_argv'][:2]==['/usr/bin/make','-j1'],'serial make required')
    shown=audit/'make_variables.log';H._dipp_run(['/usr/bin/make','-s','--no-print-directory','-C','src',*s['compiler']['make_argv'][2:],'print'],work,shown,15,380,deadline,root,resource)
    vals=lambda text:dict(line.split(' = ',1) for line in text.splitlines() if ' = ' in line)
    need(vals(shown.read_text())==vals(state['reference_logs']['audit/make_variables.log']) and shlex.split(vals(shown.read_text())['F90FLAGS'])==s['compiler']['flags'],'make variables/flags differ')
    admission(deadline,resource['build_admission_s']);state['build_attempts']=1
    write_json(audit/'build_attempt.json',dict(ordinal=1,retry=False,source_files=332,source_transformations=1,if_coefficient_argument_sites=7))
    result=H._dipp_run(s['compiler']['make_argv'],work,audit/'build.log',resource['build_cap_s'],resource['default_admission_s'],deadline,root,resource)
    binary=plain(work/'calliope');need(os.access(binary,os.X_OK),'candidate binary not executable');desc=descriptor(binary)
    need(all(descriptor(work/relative(n))['sha256']==pin for n,pin in expected.items()),'source changed during build');write_json(audit/'copied_source_after_build.json',expected)
    receipt=dict(pass_=True,source_files=332,source_transformations=1,if_coefficient_argument_sites=7,source_manifest_role='Frozen saved Q332 input; copied candidate332 is a separate authority',source_contract_sha256=s['source_contract_sha256'],copied_source_manifest='audit/copied_source_before.json',compile_flags=s['compiler']['flags'],serial=True,result=result,binary=dict(path=str(binary),**desc),binary_descriptor_equal_saved_Q=desc==state['saved_binary_descriptor'])
    write_json(audit/'build_receipt.json',receipt);state.update(new_binary=binary,new_binary_descriptor=desc);return binary


def step_case(s,name,binary,binary_desc):
    need(name in NAMES[5:],'fixed step case required');case=copy.deepcopy(s['step_original_case'])
    case.update(case=name,nstep=1,t_end=case['dt'],exe=str(binary),exe_sha256=binary_desc['sha256'],schema='srmhd-if-partition-one-step-input-v1',spec_sha256=SPEC_SHA256)
    return case


def prepare_step(H,s,state,root,out,index,binary,binary_desc):
    need(type(index) is int and 0<=index<4 and out==root/relative(s['output']),'fixed step index/output required')
    name=NAMES[5+index];run=plain(out/name);need(not run.exists(),'fresh step case required');run.mkdir()
    origin,rule=state['step_provider'];old=origin/relative(rule['case_prefix'])
    for folder in ('ic','restart','out1d','out2d','out3d'):(run/folder).mkdir()
    for leaf,desc in rule['ic_descriptors'].items():
        copy_new(old/'ic'/leaf,run/'ic'/leaf);need(descriptor(run/'ic'/leaf)==normalized(desc),'step IC differs');copy_new(run/'ic'/leaf,run/'restart'/leaf)
    copy_new(old/'calliope.in',run/'original_calliope.in');copy_new(old/'case.json',run/'original_case.json')
    for leaf in ('calliope.in','calliope_run.in'):
        with (run/leaf).open('x') as handle:handle.write(s['step_input_text'])
    case=step_case(s,name,binary,binary_desc);write_json(run/'case.json',case)
    if index:
        with (run/'partition_step.mode').open('x') as handle:handle.write(str(index)+'\n')
    need(not (run/s['component_design']['mode_file']).exists() and not (run/'dt_adjust').exists(),'step mode conflict/adjustment')
    names=['calliope.in','calliope_run.in','original_calliope.in','original_case.json','case.json']+['ic/'+n for n in s['fields']]
    if index:names.append('partition_step.mode')
    return run,case,{n:descriptor(run/relative(n)) for n in names}


def parse_step_metadata(path,enum,alpha,case):
    need(type(enum) is int and enum in (1,2,3) and type(alpha) is float and alpha==(1.,.5,0.)[enum-1],'fixed step enum/alpha required')
    lines=plain(path).read_text().splitlines();need(len(lines)==4 and lines[0]==STEP_METADATA_HEADER,'step header/line count differs')
    rows=[line.split() for line in lines[1:]];need(all(rows),'empty step metadata row');need([r[0] for r in rows]==['CONFIG','COEFF','COMPLETE'] and list(map(len,rows))==[3,5,8],'step metadata row schema differs')
    integer=lambda x:int(x) if re.fullmatch(r'0|[1-9][0-9]*',x) else (_ for _ in ()).throw(ValueError('noncanonical step integer'))
    def real(token):
        value=float(token.replace('D','e').replace('d','e'));need(math.isfinite(value),'nonfinite step metadata');return value
    need(integer(rows[0][1])==enum and real(rows[0][2])==alpha,'CONFIG enum/alpha differs')
    coef=list(map(real,rows[1][1:]));physical=[case['dissip']['lmd'],case['dissip']['lmd_h']]
    need(coef==physical+[alpha*x for x in physical],'physical/effective IF coefficients differ')
    done=rows[2];need(integer(done[1])==enum and real(done[2])==alpha and integer(done[3])==1 and integer(done[4])==15,'one accepted step/four stage markers not established')
    clock=list(map(real,done[5:]));need(clock==[case['dt']]*3 and case['nstep']==1,'step clocks/dt differ')
    return dict(pass_=True,enum=enum,alpha=alpha,physical_coefficients=coef[:2],effective_IF_coefficients=coef[2:],accepted_steps=1,stage_mask=15,clock=clock,observed=descriptor(path),scope='Markers track source cadence; not an independently measured floating point stage state')


def _worker_binding(s,state,run,case,binary,binary_desc,immutable,index):
    return dict(schema='srmhd-if-step-worker-binding-v1',run=str(run),index=index,case=case,case_descriptor=descriptor(run/'case.json'),binary=dict(path=str(binary),**binary_desc),immutable=immutable,observed={n:descriptor(run/relative(n)) for n in s['compatibility']['descriptors']},controls=state['controls'],source_commit=state['commit'],source_manifest_sha256=state['source_pin'],job_id=int(os.environ['JOB_ID']),deadline_monotonic=state['deadline'],spec_sha256=SPEC_SHA256,stdout=descriptor(run/'calliope.out.std'),process=descriptor(run/'calliope.out.std.process.json'),exit_status=descriptor(run/'exit_status'),step_metadata=descriptor(run/STEP_METADATA_FILE) if index else None)


def worker_guard(binding=None):
    root=compute_guard()
    if binding is not None:
        need(binding['job_id']==int(os.environ['JOB_ID']) and type(binding['deadline_monotonic']) in (int,float) and math.isfinite(binding['deadline_monotonic']) and time.monotonic()<binding['deadline_monotonic'],'worker job/deadline differs')
    return root


def check_step_worker(args):
    s=read_spec();root=worker_guard();result=dict(schema='srmhd-if-step-check-v1',pass_=False,notes=[],scientific_verdict='not_assessed',production_adoption=False)
    run=plain(args.run);binding_path=plain(args.binding);target=plain(args.out)
    need(run.parent==root/relative(s['output']) and run.name in NAMES[5:] and binding_path==run/'analysis_binding.json' and target==run/'step_check.json' and not target.exists(),'canonical exclusive worker paths required')
    try:
        b=strict_json(binding_path,args.binding_sha256);worker_guard(b)
        need(b['schema']=='srmhd-if-step-worker-binding-v1' and b['run']==str(run) and b['spec_sha256']==SPEC_SHA256 and type(b['index']) is int and b['index']==NAMES[5:].index(run.name),'worker binding identity differs')
        expected_paths={str(root/'audit/source_sha256.json'),str(root/'audit/authorization.json'),str(root/'audit/official_policy.json')}
        need(set(b['controls'])==expected_paths,'worker external controls differ')
        for path,envkey in ((root/'audit/source_sha256.json','DIFS_SOURCE_SHA256'),(root/'audit/authorization.json','DIFS_AUTH_SHA256'),(root/'audit/official_policy.json','DIFS_POLICY_SHA256')):
            need(b['controls'][str(path)]==os.environ.get(envkey),'worker launcher control pin differs')
        need(b['source_commit']==os.environ.get('DIFS_COMMIT'),'worker launcher commit differs')
        for path,pin in b['controls'].items():strict_json(path,pin)
        source_path=root/'audit/source_sha256.json';need(b['controls'][str(source_path)]==b['source_manifest_sha256'],'worker source tuple differs');source_authority(source_path,b['source_manifest_sha256'])
        auth=strict_json(root/'audit/authorization.json');policy=strict_json(root/'audit/official_policy.json')
        need(auth['approved'] is True and auth['mode']=='density_if_step_probe' and auth['source_commit']==b['source_commit'] and auth['source_manifest_sha256']==b['source_manifest_sha256'] and all(policy[k] is True for k in ('pass_','single_actor','serialized_scheduler')) and 0<=time.time()-policy['checked_unix']<86400,'worker approval/policy differs')
        binary=plain(b['binary']['path']);need(descriptor(binary)==normalized(b['binary']) and os.access(binary,os.X_OK),'worker binary changed')
        expected_binary=plain(s['q_authority']['root'])/relative(s['q_authority']['binary']) if b['index']==0 else root/'build_density_if_step_probe/calliope'
        need(binary==expected_binary,'wrong role binary')
        case=step_case(s,run.name,binary,normalized(b['binary']));need(b['case']==case and strict_json(run/'case.json')==case and descriptor(run/'case.json')==b['case_descriptor'],'worker physical case differs')
        need(set(p.name for p in plain(run/'ic').iterdir())==set(s['fields']),'worker exact IC8 required')
        expected_inputs={'calliope.in','calliope_run.in','original_calliope.in','original_case.json','case.json'}|{'ic/'+n for n in s['fields']}
        if b['index']:expected_inputs.add('partition_step.mode')
        need(set(b['immutable'])==expected_inputs,'worker immutable leaf set differs')
        for name,d in b['immutable'].items():need(descriptor(run/relative(name))==d,'worker immutable leaf changed')
        for name,d in s['step_fixture_authority']['ic_descriptors'].items():need(descriptor(run/'ic'/name)==normalized(d),'worker IC authority differs')
        need((run/'calliope_run.in').read_text()==s['step_input_text'] and (run/'calliope.in').read_bytes()==(run/'calliope_run.in').read_bytes(),'worker executed NML differs')
        need(not (run/'reg.dat').exists() and not (run/'reg.dat').is_symlink() and not (run/'dt_adjust').exists() and not (run/'dt_adjust').is_symlink(),'RJD/adjustment artifact forbidden')
        need(not (run/s['component_design']['mode_file']).exists() and not (run/s['component_design']['mode_file']).is_symlink(),'component mode forbidden in worker')
        for name,key in [('calliope.out.std','stdout'),('calliope.out.std.process.json','process'),('exit_status','exit_status')]:need(descriptor(run/name)==b[key],'worker native observation changed')
        process=strict_json(run/'calliope.out.std.process.json');need(process['status']==0 and process['timed_out'] is False and process['error'] is None and (run/'exit_status').read_text()=='exit 0\n','worker native process failed')
        if b['index']:
            need((run/'partition_step.mode').read_bytes()==(str(b['index'])+'\n').encode() and descriptor(run/STEP_METADATA_FILE)==b['step_metadata'],'worker step mode/proof changed')
            result['step_metadata']=parse_step_metadata(run/STEP_METADATA_FILE,b['index'],(1.,.5,0.)[b['index']-1],case)
        else:
            need(not (run/'partition_step.mode').exists() and not (run/'partition_step.mode').is_symlink() and not (run/STEP_METADATA_FILE).exists() and not (run/STEP_METADATA_FILE).is_symlink(),'saved Q must use normal solve without step metadata')
        need(set(b['observed'])==set(s['compatibility']['descriptors']),'worker exact observed11 set required')
        need({p.name for p in plain(run/'restart').iterdir()}==set(s['fields']),'worker restart exact8 required')
        for name,d in b['observed'].items():need(descriptor(run/relative(name))==d,'worker native output binding changed')
        checked=check_one_step(run,case,s,lambda:worker_guard(b));finite(checked);result.update(checked)
        need(result['checker_result']['pass_'] is True,'one-step physical/schema/clock/CFL/semimass gates failed')
        # Recheck opaque caller inputs and binary after scientific read-only checks.
        for name,d in b['immutable'].items():need(descriptor(run/relative(name))==d,'worker inputs changed during checking')
        for name,d in b['observed'].items():need(descriptor(run/relative(name))==d,'worker outputs changed during checking')
        need(descriptor(binary)==normalized(b['binary']),'worker binary changed during checking');result['pass_']=True
    except (Exception,SystemExit,KeyboardInterrupt) as exc:result['notes'].append(dict(type=type(exc).__name__,message=str(exc)[:240]))
    write_json(target,result);return result


def step_run(H,s,state,root,out,binary,binary_desc,deadline,index):
    r=s['selected_design']['resource'];name=NAMES[5+index];run,case,immutable=prepare_step(H,s,state,root,out,index,binary,binary_desc)
    post=dict(schema=s['result_schema'],case=name,pass_=False,program_complete=False,accepted_steps_established=None,alpha=None if index==0 else (1.,.5,0.)[index-1],notes=[],scientific_verdict='not_assessed',production_adoption=False)
    try:
        admission(deadline,r['step_admissions_s'][index]);_attempt(state,run,name,binary,binary_desc,None if index==0 else index)
        post['process']=H._dipp_run(H._dipp_native(binary),run,run/'calliope.out.std',r['step_cap_s'],r['step_reserves_s'][index],deadline,root,r)
        with (run/'exit_status').open('x') as handle:handle.write('exit 0\n')
        need(re.findall(r'^\s*# of steps advanced\s+(\d+)\s*$',(run/'calliope.out.std').read_text(errors='replace'),re.M)==['1'],'normal one-step native completion not established')
        post.update(program_complete=True,accepted_steps_established=1)
        need(all(descriptor(run/relative(n))==d for n,d in immutable.items()),'step immutable inputs changed')
        observed={n:descriptor(run/relative(n)) for n in s['compatibility']['descriptors']};post['observed']=observed;post['observed_sha256']={n:d['sha256'] for n,d in observed.items()}
        if index:post['step_metadata']=parse_step_metadata(run/STEP_METADATA_FILE,index,(1.,.5,0.)[index-1],case)
        if index==0:state['saved_step_observed']=observed
        if index==1:
            post['primary']=dict(pass_=observed==state['saved_step_observed'],observed=observed,expected=state['saved_step_observed'],reference='saved_Q_n1',all11_exact=True)
        binding=_worker_binding(s,state,run,case,binary,binary_desc,immutable,index);bind=run/'analysis_binding.json';write_json(bind,binding)
        argv=[sys.executable,'-I','-B',str(plain(__file__)),'check-step','--run',str(run),'--binding',str(bind),'--binding-sha256',descriptor(bind)['sha256'],'--out',str(run/'step_check.json')]
        # Each worker is an exclusive process, at once after its native, before any later native.
        post['checker_process']=H._dipp_run(argv,root,run/'step_check.log',r['analysis_per_step_cap_s'],r['analysis_reserves_s'][index],deadline,root,r)
        checked=strict_json(run/'step_check.json');post['step_check']=checked;state['step_checks'][name]=checked
        need(checked['pass_'] is True,'step checker did not pass')
        need(all(descriptor(run/relative(n))==d for n,d in observed.items()),'native observed11 changed during checking')
        need(all(descriptor(run/relative(n))==d for n,d in immutable.items()),'step immutable input changed during checking')
        if index==1:need(post['primary']['pass_'] is True,'clone alpha1 all11 exact compatibility unresolved; nondefaults NOT_ATTEMPTED')
        post['pass_']=True
    except (Exception,SystemExit,KeyboardInterrupt) as error:
        post['notes'].append(dict(type=type(error).__name__,message=str(error)[:240]))
        for log,key in [('calliope.out.std','process'),('step_check.log','checker_process')]:
            path=run/(log+'.process.json')
            if path.is_file():post[key]=strict_json(path)
        if not (run/'exit_status').exists() and 'process' in post and type(post['process'].get('status')) is int:
            with (run/'exit_status').open('x') as handle:handle.write('exit '+str(post['process']['status'])+'\n')
        if (run/'step_check.json').is_file():post['step_check']=strict_json(run/'step_check.json');state['step_checks'][name]=post['step_check']
        write_json(run/POSTCHECK,post);state['postchecks'][name]=post;raise
    write_json(run/POSTCHECK,post);state['postchecks'][name]=post;return post


def workflow(args):
    s=read_spec();root=compute_guard();resource=s['selected_design']['resource'];start=args.started_monotonic;deadline=args.deadline_monotonic
    need(type(start) in (int,float) and type(deadline) in (int,float) and math.isfinite(start) and math.isfinite(deadline) and deadline-start==540 and 0<=time.monotonic()-start<540,'external workflow clock invalid')
    audit=plain(root/'audit');out=plain(root/relative(s['output']));need(audit.is_dir() and not out.exists(),'fresh canonical output required')
    for actual,wanted in ((args.source_manifest,audit/'source_sha256.json'),(args.approval,audit/'authorization.json'),(args.policy,audit/'official_policy.json')):need(plain(actual)==wanted,'canonical authority path required')
    sources=source_authority(args.source_manifest,args.source_sha256);auth=strict_json(args.approval,args.approval_sha256);policy=strict_json(args.policy,args.policy_sha256)
    expected=dict(approved=True,mode='density_if_step_probe',max_jobs=1,resource='cpu_4',slots=4,hosts=1,h_rt_s=600,workflow_timeout_s=540,points_upper=.002,core_h_upper='2/3',build_attempts_max=1,native_solver_runs_max=9,native_advanced_steps_max=132,component_rhs_budget_evaluations_max=12,nondefault_advanced_steps_max=2,hard_file_count=1280,hard_payload_bytes=536870912,retry=False,resume=False,resource_increase=False,source_commit=args.commit,source_manifest_sha256=args.source_sha256)
    need(re.fullmatch('[0-9a-f]{40}',args.commit) and set(auth)==set(expected) and all(type(auth[k]) is type(v) and auth[k]==v for k,v in expected.items()),'exact matching approval required')
    need(all(policy.get(k) is True for k in ('pass_','single_actor','serialized_scheduler')) and policy['source_manifest_sha256']==args.source_sha256,'serialized matching policy required')
    need(all(type(policy.get(k)) is type(expected[k]) and policy[k]==expected[k] for k in ('resource','slots','hosts','h_rt_s','points_upper','core_h_upper')) and type(policy['checked_unix']) in (int,float) and math.isfinite(policy['checked_unix']) and 0<=time.time()-policy['checked_unix']<86400,'policy resource/age differs')
    controls={str(plain(path)):pin for path,pin in ((args.source_manifest,args.source_sha256),(args.approval,args.approval_sha256),(args.policy,args.policy_sha256))}
    out.mkdir();state=dict(native_attempts=[],postchecks={},completed_fixtures=[],step_checks={},copied={},copied_dependencies={},build_attempts=0,source_transformations=0,if_coefficient_argument_sites=0,controls=controls,commit=args.commit,source_pin=args.source_sha256,deadline=deadline)
    snapshot={};H=None;status=1;error=None;outcome='failure_or_incomplete';phase='authenticate';compatibility=None;saved_binary=None;saved_desc=None
    write_json(audit/'job_started.json',dict(job_id=int(os.environ['JOB_ID']),source_commit=args.commit,source_manifest_sha256=args.source_sha256,approval_sha256=args.approval_sha256,policy_sha256=args.policy_sha256,started_monotonic=start,deadline_monotonic=deadline,native_programs_max=9,native_advanced_steps_max=132,component_evaluations_max=12,nondefault_steps_max=2,build_attempts_max=1,physical_analysis_workers_max=4,current_original_replay=False))
    handlers={sig:signal.getsignal(sig) for sig in (signal.SIGTERM,signal.SIGINT)}
    def interrupted(signum,frame):raise SystemExit(128+signum)
    for sig in handlers:signal.signal(sig,interrupted)
    try:
        H=load_helper();H._dipp_inventory(root,resource)
        saved_binary,saved_desc,providers,snapshot=authenticate_Q(s,H);state.update(providers=providers,saved_binary=saved_binary,saved_binary_descriptor=saved_desc)
        authenticate_step(s,H,state,snapshot)
        write_json(audit/'origin_before.json',snapshot);write_json(audit/'runtime_source_before.json',sources)
        need(shutil.disk_usage(root).free>=resource['fresh_free_bytes'],'fresh1GiB required')
        phase='build';binary=_build(H,s,state,root,audit,deadline)
        phase='compatibility';compatibility=compatibility_run(H,s,state,root,out,binary,state['new_binary_descriptor'],deadline)
        if compatibility['pass_'] is not True:outcome='default_compatibility_unresolved'
        need(compatibility['pass_'] is True,'default A11 compatibility unresolved; all successors NOT_ATTEMPTED')
        phase='component'
        for enum,fixture in enumerate(s['component_design']['fixtures'],1):
            post=component_run(H,s,state,root,out,binary,state['new_binary_descriptor'],deadline,enum,fixture)
            need(post['pass_'] is True,'component gate failed')
        phase='step'
        for index in range(4):
            b,d=(saved_binary,saved_desc) if index==0 else (binary,state['new_binary_descriptor'])
            post=step_run(H,s,state,root,out,b,d,deadline,index)
            if index==1 and post['pass_'] is not True:outcome='clone_alpha1_compatibility_unresolved'
            need(post['pass_'] is True,'step/native/checker gate failed; later cases NOT_ATTEMPTED')
        need(len(state['completed_fixtures'])==4 and len(state['step_checks'])==4,'complete component and immediate worker matrix required')
        status=0;outcome='fixed_state_and_one_step_gates_passed'
    except (Exception,SystemExit,KeyboardInterrupt) as exc:
        error=dict(type=type(exc).__name__,message=str(exc)[:240])
        if phase=='component':outcome='component_failure_or_inconclusive'
        elif phase=='step':
            a1=state['postchecks'].get('entry_a1_n1',{})
            outcome='clone_alpha1_compatibility_unresolved' if a1.get('primary',{}).get('pass_') is False else 'one_step_failure_or_inconclusive'
    finally:
        for sig,handler in handlers.items():signal.signal(sig,handler)
    try:origin_after=H._dipp_snapshot_ok(snapshot) if H is not None and snapshot else dict(pass_=False,reason='authentication incomplete')
    except (Exception,SystemExit,KeyboardInterrupt) as exc:origin_after=dict(pass_=False,error=str(exc)[:180])
    write_json(audit/'origin_after.json',origin_after)
    def after_map(mapping,base):
        observed={};changed=[]
        for name,pin in mapping.items():
            try:value=descriptor(base/relative(name))['sha256']
            except (OSError,ValueError):value=None
            observed[name]=value
            if value!=pin:changed.append(name)
        return observed,changed
    runtime_after,changed=after_map(sources,root);copied_after,copy_changed=after_map(state['copied'],state.get('work',root))
    write_json(audit/'runtime_source_after.json',runtime_after)
    if state['copied']:write_json(audit/'copied_source_after.json',copied_after)
    dependency_changed=[]
    for name,d in state['copied_dependencies'].items():
        try:same=descriptor(state['work']/relative(name))==d
        except (OSError,ValueError):same=False
        if not same:dependency_changed.append(name)
    control_changed=[]
    for path,pin in controls.items():
        try:same=descriptor(path)['sha256']==pin
        except (OSError,ValueError):same=False
        if not same:control_changed.append(path)
    def unchanged(path,d):
        if path is None:return None
        try:return descriptor(path)==d
        except (OSError,ValueError):return False
    binary_same=unchanged(state.get('new_binary'),state.get('new_binary_descriptor'));saved_same=unchanged(saved_binary,saved_desc)
    try:inventory=H._dipp_inventory(root,resource) if H is not None else dict(pass_=False)
    except (OSError,ValueError) as exc:inventory=dict(pass_=False,error=str(exc)[:180]);status=1
    decision=time.monotonic();within=decision<deadline-1.
    protection=dict(runtime_sources_unchanged=not changed,copied_sources_unchanged=not copy_changed,copied_dependencies_unchanged=not dependency_changed,external_controls_unchanged=not control_changed,origin_selected_leaves_unchanged=origin_after['pass_'],new_binary_unchanged=binary_same,frozen_Q_binary_unchanged=saved_same)
    if not all(v is True for k,v in protection.items() if k not in ('new_binary_unchanged','frozen_Q_binary_unchanged')) or binary_same is False or saved_same is False or not within:status=1
    if status!=0 and outcome=='fixed_state_and_one_step_gates_passed':
        outcome='integrity_or_deadline_failure'
        if error is None:error=dict(type='PostconditionFailure',message='Final source/dependency/control/binary/inventory/deadline verification did not pass')
    attempts=state['native_attempts'];attempted=[x['name'] for x in attempts];component_attempts=sum(x['name'] in NAMES[1:5] for x in attempts)
    established_steps=sum(p.get('normal_native_steps',0) if name=='compatibility' else p.get('accepted_steps_established') or 0 for name,p in state['postchecks'].items())
    nondefault_attempts=sum(x['name'] in NAMES[7:] for x in attempts);nondefault_established=sum(state['postchecks'].get(n,{}).get('accepted_steps_established') or 0 for n in NAMES[7:])
    common=dict(pass_=status==0,outcome=outcome,source_commit=args.commit,source_manifest_sha256=args.source_sha256,native_programs=len(attempts),native_attempted_cases=attempted,unattempted_cases=[n for n in NAMES if n not in attempted],native_advanced_steps_max=sum(x['advanced_steps_max'] for x in attempts),native_advanced_steps_established=established_steps,nondefault_advanced_steps=nondefault_established,nondefault_advanced_steps_max=nondefault_attempts,component_programs_attempted=component_attempts,component_probes_completed=len(state['completed_fixtures']),component_evaluations_established=3*len(state['completed_fixtures']),component_evaluations_max=3*component_attempts,unvalidated_component_evaluations='NOT_ESTABLISHED' if component_attempts!=len(state['completed_fixtures']) else None,build_attempts=state['build_attempts'],source_transformations=state['source_transformations'],planned_source_transformations=1,if_coefficient_argument_sites=state['if_coefficient_argument_sites'],if_coefficient_argument_sites_max=7,copied_source_count=len(state['copied']),source_copy_completed=len(state['copied'])==332,physical_analysis_workers_completed=len(state['step_checks']),two_strict_compatibility_gates_required=True,current_original_replay=False,historical_Q_default_only_preserved=True,nondefault_integrator_accuracy_assessed=False,within_workflow_deadline=within,scientific_verdict='not_assessed',production_adoption=False,**protection)
    summary=dict(schema=s['result_schema'],compatibility=compatibility,postchecks=state['postchecks'],step_checks=state['step_checks'],native_attempts=attempts,completed_fixtures=state['completed_fixtures'],retained_history=s['retained_history'],scope=s['one_step_scope'],notes=[] if error is None else [error],**common)
    terminal=dict(status=status,error=error,phase=phase,native_solver_runs=len(attempts),changed_runtime_sources=changed,changed_copied_sources=copy_changed,changed_copied_dependencies=dependency_changed,changed_external_controls=control_changed,workflow_elapsed_s=decision-start,inventory=inventory,final_publication_margin_s=1.,deadline_scope='Decision sample before final two JSON writes; not a filesystem write-latency bound',retry=False,resume=False,resource_increase=False,qsub_calls=0,**common)
    write_json(out/SUMMARY,summary);write_json(audit/'workflow_exit.json',terminal);return terminal


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True);w=sub.add_parser('workflow')
    for key in ('source-manifest','approval','policy'):w.add_argument('--'+key,type=Path,required=True)
    for key in ('source-sha256','approval-sha256','policy-sha256','commit'):w.add_argument('--'+key,required=True)
    for key in ('started-monotonic','deadline-monotonic'):w.add_argument('--'+key,type=float,required=True)
    c=sub.add_parser('check-step')
    for key in ('run','binding','out'):c.add_argument('--'+key,type=Path,required=True)
    c.add_argument('--binding-sha256',required=True)
    args=p.parse_args(argv)
    if args.command=='check-step':
        result=check_step_worker(args);print(json.dumps(dict(pass_=result['pass_'],scientific_verdict='not_assessed')));return 0 if result['pass_'] else 1
    result=workflow(args);print(json.dumps({k:result[k] for k in ('status','outcome','native_programs','component_evaluations_max','scientific_verdict')},allow_nan=False));return result['status']

if __name__=='__main__':raise SystemExit(main())
