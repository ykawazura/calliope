#!/usr/bin/env python3
"""Read-only modal/component endpoint differences; never evolve or reclassify."""
import argparse
import copy
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import platform
import re
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
REMOTE_ROOT='/gs/bs/tgh-26IDS/ua07691/calliope_srmhd_modal_order_20261215'
SPEC=HERE/'modal_order_spec.json'
SPEC_SHA256='9d104206db622b84a8d7b4f32fb4fe1e6af3948e5907528017c5a424555f5825'
sp=importlib.util.spec_from_file_location('_modal_metadata',HERE/'density_split_rjd_off_short.py')
O=importlib.util.module_from_spec(sp);sp.loader.exec_module(O)
E=O.E
need,plain,relative,safe=O.need,O.plain,O.relative,O.safe
descriptor,strict_json,pinned=O.descriptor,O.strict_json,O.pinned
write_json,write_new,copy_new=O.write_json,O.write_new,O.copy_new
FIELDS=O.FIELDS
CONTEXT='modal_order_context.json'
SUMMARY='summary_modal_order.json'
SELFTEST='selftest_modal_order.json'
SCHEMA='srmhd-modal-order-result-v1'
RESOLUTION='unclassified_no_certified_primitive_error_bound'


def read_spec():return pinned(SPEC,SPEC_SHA256)
def verify_origin_snapshot(snapshot):return E.verify_origin_snapshot(snapshot)


def locations(runs=None,context=None):
    wanted=plain(ROOT/read_spec()['output'])
    if runs is not None:need(plain(runs)==wanted,'canonical modal output required')
    if context is not None:need(plain(context)==wanted/CONTEXT,'canonical modal context required')
    return wanted


def compute_guard(environ=None,system=None,isolated=None,no_bytecode=None,root=None,cwd=None):
    e=os.environ if environ is None else environ;r=plain(ROOT if root is None else root)
    need((sys.flags.isolated if isolated is None else isolated)==1 and bool(sys.dont_write_bytecode if no_bytecode is None else no_bytecode),'compute requires -I -B')
    need((platform.system() if system is None else system)=='Linux' and str(r)==REMOTE_ROOT and plain(Path.cwd() if cwd is None else cwd)==r,'dedicated modal root/cwd required')
    need(e.get('NSLOTS')=='4' and e.get('NHOSTS')=='1' and re.fullmatch('[1-9][0-9]*',e.get('JOB_ID','')),'allocated4slots/1host required')


def source_authority(path,pin):
    s=read_spec();need(s['remote_root']==REMOTE_ROOT,'spec root differs');d=pinned(path,pin);previous=s['previous_runtime_sources'];new=s['new_exact_paths']
    need(len(previous)==356 and len(new)==4 and not set(previous)&set(new) and set(s['runtime_source_paths'])==set(previous)|set(new),'356+4 source partition differs')
    need(type(d) is dict and len(d)==360 and set(d)==set(s['runtime_source_paths']),'exact360 source map required')
    for n,h in d.items():relative(n);need(type(h) is str and re.fullmatch('[0-9a-f]{64}',h) and descriptor(safe(ROOT,n))['sha256']==h,'runtime source changed')
    need(all(d[n]==h for n,h in previous.items()),'frozen356 source changed')
    return d


def case_rules():return [copy.deepcopy(c) for d in read_spec()['data_authorities'] for c in d['cases']]


def pair_plan():
    return {family:[(family+'_n'+str(a),family+'_n'+str(b)) for a,b in zip(steps,steps[1:])]
        for family,steps in read_spec()['selected']['endpoint_cases'].items()}


def observed_binding(post,case,manifest):
    need(post['pass_'] is True and post['case']==case and post['scientific_verdict']=='not_assessed'
         and post['production_adoption'] is False,'old postcheck verdict differs')
    maps=[post['observed_sha256'],post.get('implementation_check',{}).get('observed_sha256',{})]
    for observed in maps:
        for leaf,h in observed.items():relative(leaf);need(manifest['files'][leaf]['sha256']==h,'old observed hash/MF differs')
    return True


def selected_snapshot(root,manifest,leaves):
    rows=[]
    for leaf in leaves:
        p=safe(root,leaf);d=descriptor(p);need(d==E.normalized_descriptor(manifest['files'][leaf]),'selected bytes differ');rows.append(dict(path=str(p),**d))
    return rows


def claim_attempt(out,kind,pin):
    need(kind in ('selftest','analysis'),'unknown one-shot phase')
    write_json(out/(kind+'_attempt.json'),dict(executions=1,context_sha256=pin))


def validate_case(cj,rule):
    s=read_spec();physics=s['physics'];n=rule['nstep'];div=n//128 if rule['family']=='long' else n*8
    need(cj['case']==rule['case'] and cj['nstep']==n and cj['dt']==physics['dt']/div
         and cj['t_end']==rule['terminal_time']==n*cj['dt'],'case own time/step differs')
    need(all(cj[k]==v for k,v in physics.items() if k!='dt') and cj['N']==64 and cj['grid']==[64]*3
         and cj['nproc']==4 and cj['dims']==[2,2] and cj['reg_on'] is False and cj['forcing'] is False
         and cj['density_diffusion_form']=='split_D' and cj['budget_columns']==22 and cj['exe_sha256']==s['binary']['sha256'], 'case physical/reader/binary controls differ')
    return True


def data_origins():
    """Hash selected leaves; unselected observed/IC leaves are MF checks only."""
    s=read_spec();origins={};snapshot={};anchor=None
    def retain(path):snapshot[str(path)]=dict(path=str(path),**descriptor(path))
    for rule in s['data_authorities']:
        root=plain(rule['root']);mf=safe(root,rule['manifest']);data=pinned(mf,rule['manifest_sha256']);retain(mf)
        need(data['schema']==rule['schema'] and data['job_id']==rule['job_id'] and data['source_commit']==rule['source_commit']
             and data['source_manifest_sha256']==rule['source_manifest_sha256'] and data['control_files']==rule['control_files'],'data MF identity differs')
        source=pinned(safe(root,rule['source_manifest']),rule['source_manifest_sha256']);need(len(source)==rule['source_count'],'data source count differs')
        for row in selected_snapshot(root,data,rule['selected_leaves']):snapshot[row['path']]=row
        for name,pin in rule['control_files'].items():
            leaf='audit/'+name;need(leaf in rule['selected_leaves'] and descriptor(safe(root,leaf))['sha256']==pin,'control binding differs')
        summary=pinned(safe(root,rule['summary']),rule['summary_sha256']);context=strict_json(safe(root,rule['context']))
        need(summary['pass_'] is True and summary['scientific_verdict']=='not_assessed' and summary['production_adoption'] is False
             and summary['RJD_disabled'] is True and summary['forcing'] is False,'producer verdict differs')
        need(summary['context_sha256']==descriptor(safe(root,rule['context']))['sha256'] and context['source_manifest_sha256']==rule['source_manifest_sha256']
             and context['checker_sha256']==s['reader_authority']['checker_sha256'],'context/source/checker binding differs')
        workflow=strict_json(safe(root,'audit/workflow_exit.json'))
        need(workflow['status']==0 and workflow['source_commit']==rule['source_commit'] and workflow['source_manifest_sha256']==rule['source_manifest_sha256']
             and all(workflow[k] is True for k in ('runtime_sources_unchanged','original_binary_unchanged','origin_selected_leaves_unchanged')),'producer program terminal proof differs')
        if rule['role']=='oldoff':need(data['scheduler_completion_confirmed'] is False and data['accounting_collected'] is False,'old accounting uncertainty changed')
        cases={}
        for c in rule['cases']:
            run=root/c['run'];cj=pinned(safe(run,'case.json'),c['case_sha256']);validate_case(cj,c)
            need(context['initials'][c['case']]==cj['initial'],'context initial annotation differs')
            postleaf=next(n for n in rule['selected_leaves'] if n.startswith(c['run']+'/postcheck_'))
            post=pinned(safe(root,postleaf),c['postcheck_sha256'])
            observed_binding(post,c['case'],dict(files={n[len(c['run'])+1:]:v for n,v in data['files'].items() if n.startswith(c['run']+'/')}))
            ic={}
            for field in FIELDS+('time',):
                ic[field]=E.normalized_descriptor(data['files'][c['run']+'/ic/'+field+'.dat'])
                need(ic[field]==E.normalized_descriptor(c['IC8_descriptors'][field]),'case IC MF annotation differs')
            if rule['role']=='oldoff' and c['case']=='off_n512':anchor=ic
            cases[c['id']]=dict(rule=c,cj=cj,run=run,ic=ic)
        origins[rule['role']]=dict(root=root,rule=rule,manifest=data,summary=summary,context=context,cases=cases)
    need(anchor is not None and all(c['ic']==anchor for d in origins.values() for c in d['cases'].values()),'common IC8 descriptors differ')
    return origins,[snapshot[k] for k in sorted(snapshot)]


def provenance_origins():
    s=read_spec();snapshot=[];reader=s['reader_authority'];root=plain(reader['root']);mf=safe(root,reader['manifest']);data=pinned(mf,reader['manifest_sha256'])
    need(data['operational_success'] is True and all(data[k]==v for k,v in reader['identity'].items()),'reader MF identity differs')
    sources=pinned(safe(root,reader['source_manifest']),reader['source_manifest_sha256']);need(len(sources)==344,'reader344 map differs')
    for leaf in reader['selected_leaves']:
        p=safe(root,leaf);d=descriptor(p);need(d==E.normalized_descriptor(data['files'][leaf]),'reader bytes differ')
        if leaf in sources:need(d['sha256']==sources[leaf],'reader source differs')
        snapshot.append(dict(path=str(p),**d))
    snapshot.append(dict(path=str(mf),**descriptor(mf)))
    b=s['compiled_authority'];br=plain(b['root']);bm=safe(br,b['manifest']);bd=pinned(bm,b['manifest_sha256'])
    need(all(bd[k]==v for k,v in b['identity'].items()),'compiled provenance MF differs')
    for leaf in b['selected_leaves']:
        p=safe(br,leaf);d=descriptor(p);need(d==E.normalized_descriptor(bd['files'][leaf]),'compiled provenance bytes differ');snapshot.append(dict(path=str(p),**d))
    need(len(pinned(safe(br,s['binary']['source_manifest']),s['binary']['compiled_source_sha256']))==332,'compiled332 source map differs')
    build=strict_json(safe(br,s['binary']['build_receipt']));need(build['pass_'] is True and descriptor(safe(br,s['binary']['path']))['sha256']==s['binary']['sha256'],'compiled build/binary differs')
    snapshot.append(dict(path=str(bm),**descriptor(bm)))
    return dict(root=root,rule=reader,sources=sources,manifest=data),snapshot


def authenticate_origins():
    _,a=data_origins();_,b=provenance_origins();d={r['path']:r for r in a+b};return [d[k] for k in sorted(d)]


def prepare(source_manifest,source_sha256,out_dir):
    compute_guard();out=locations(runs=out_dir);need(not out.exists() and out.parent.is_dir(),'fresh modal output required')
    source_authority(source_manifest,source_sha256);snapshot=authenticate_origins();out.mkdir()
    copy_new(source_manifest,out/'runtime_source_manifest.json');write_json(out/'origin_snapshot.json',snapshot)
    c=dict(schema='srmhd-modal-order-input-v1',spec_sha256=SPEC_SHA256,source_manifest_sha256=source_sha256,
        origin_snapshot=snapshot,native_solver_runs=0,build_executions=0,scientific_verdict='not_assessed',production_adoption=False)
    write_json(out/CONTEXT,c);return dict(pass_=True,context=str(out/CONTEXT),sha256=descriptor(out/CONTEXT)['sha256'],native_solver_runs=0,build_executions=0)


def verify(runs,context,pin,fresh=False):
    compute_guard();out=locations(runs=runs,context=context);d=pinned(context,pin)
    need(d['schema']=='srmhd-modal-order-input-v1' and d['spec_sha256']==SPEC_SHA256 and d['native_solver_runs']==d['build_executions']==0
         and d['scientific_verdict']=='not_assessed' and d['production_adoption'] is False,'modal context differs')
    source_authority(safe(out,'runtime_source_manifest.json'),d['source_manifest_sha256'])
    need(d['origin_snapshot']==strict_json(safe(out,'origin_snapshot.json'))==authenticate_origins(),'origin snapshot differs')
    need(verify_origin_snapshot(d['origin_snapshot'])['pass_'],'origin bytes changed')
    names={CONTEXT,'runtime_source_manifest.json','origin_snapshot.json'}
    if not fresh:names|={'selftest_attempt.json',SELFTEST,'analysis_attempt.json',SUMMARY}
    need({p.name for p in out.iterdir()}<=names and all(p.is_file() and not p.is_symlink() for p in out.iterdir()),'unexpected modal artifact')
    return d


def packages(runs,context,pin):
    compute_guard();d=verify(runs,context,pin);on,_=provenance_origins();path=safe(on['root'],on['rule']['checker_path'])
    sp=importlib.util.spec_from_file_location('_modal_frozen_Q',path);Q=importlib.util.module_from_spec(sp);sp.loader.exec_module(Q)
    need(plain(Q.ROOT)==on['root'] and plain(Q.HERE)==path.parent,'canonical reader root changed');q=Q.packages()
    imports=O.verify_project_imports(on)
    for key,name in dict(G='gen_ic',C='srmhd_case',S3='srmhd_rhs3d',R='srmhd_reg',K='check_driven_perf').items():need(plain(getattr(q,key).__file__)==path.parent/(name+'.py') and name in imports,'canonical scientific import differs')
    return Q,q,d,dict(project_imports=imports,python_version=list(sys.version_info[:3]),numpy_version=q.np.__version__)


def ratio_order(a,b):
    r=a/b if b>0 else None
    return dict(ratio=r,p=math.log2(r) if r is not None and r>0 else None)


def identity(lhs,rhs):
    compute_guard();need(all(type(x) in (int,float) and math.isfinite(x) and x>=0 for x in (lhs,rhs)),'finite nonnegative accounting values required')
    delta=abs(lhs-rhs);allowance=4096*sys.float_info.epsilon*max(abs(lhs),abs(rhs))
    return dict(lhs=lhs,rhs=rhs,absolute_discrepancy=delta,allowance=allowance,pass_=delta<=allowance,scope='linear transform/sum integrity only; no field-error bound')


def coefficient_report(g,coefficients,np,real_delta=None,gate=False):
    compute_guard();a=np.asarray(coefficients);need(a.ndim==4 and a.shape[1:]==(g.nkx,g.nkz,g.nky) and a.shape[0] in (1,3) and np.isfinite(a).all(),'coefficient shape/finite failed')
    shell=np.maximum(np.maximum(np.abs(g.ikx)[:,None,None],np.abs(g.ikz)[None,:,None]),g.iky[None,None,:]);weight=np.ones(a.shape[1:]);weight[:,:,1:-1]=2
    power=np.abs(a)**2*weight;need(np.isfinite(power).all() and (power>=0).all(),'invalid coefficient power')
    shellpowers=np.asarray([np.bincount(shell.ravel(),weights=c.ravel(),minlength=g.nlx//2+1) for c in power]);count=len(a)
    labels=['scalar'] if count==1 else ['x','y','z'];checks=[]
    def node(p,full):
        bands=[dict(bounds=[lo,hi],power=float(np.sum(p[lo:hi+1]))) for lo,hi in read_spec()['selected']['bands']]
        partitions=dict(full=float(full),zero=float(p[0]),nonzero=float(np.sum(p[1:])))
        checks.extend([identity(float(np.sum(p)),float(full)),identity(sum(x['power'] for x in bands),float(full)),identity(partitions['zero']+partitions['nonzero'],float(full))])
        for b in bands:b.update(L2=math.sqrt(b['power']),fraction=b['power']/full if full>0 else None)
        return dict(shell_power=p.tolist(),shell_L2=np.sqrt(p).tolist(),shell_fraction=(p/full).tolist() if full>0 else [None]*len(p),bands=bands,
            partitions={k:dict(power=v,L2=math.sqrt(v),fraction=v/full if full>0 else None) for k,v in partitions.items()})
    components={lab:node(p,float(np.sum(power[i]))) for i,(lab,p) in enumerate(zip(labels,shellpowers))}
    aggregate_power=np.mean(shellpowers,axis=0);full=float(np.sum(power)/count);aggregate=node(aggregate_power,full)
    checks.append(identity(sum(components[k]['partitions']['full']['power'] for k in labels)/count,full))
    checks.extend(identity(sum(components[k]['shell_power'][j] for k in labels)/count,float(v)) for j,v in enumerate(aggregate_power))
    if real_delta is not None:
        need(real_delta.shape==(count,g.nlx,g.nlz,g.nly) and np.isfinite(real_delta).all(),'real difference shape/finite failed')
        realpowers=np.mean(real_delta**2,axis=(1,2,3))
        checks.extend(identity(float(realpowers[i]),components[lab]['partitions']['full']['power']) for i,lab in enumerate(labels))
        checks.append(identity(float(np.mean(realpowers)),full))
    if gate:need(all(c['pass_'] for c in checks),'canonical Parseval/sum identity failed')
    return dict(components=components,aggregate=aggregate,signed_zero_real=a[:,0,0,0].real.tolist(),zero_imaginary_reference=a[:,0,0,0].imag.tolist(),
        integrity=dict(required=gate,checks=checks,classification='implementation_accounting_only' if gate else 'reported_only'),
        normalization='component powers scalar; aggregate power averages components before sqrt; normalized FFT and half-y weights',classification='reported_only',resolution_status=RESOLUTION)


def pair_fields(g,left,right,np,raw_left=None,raw_right=None):
    compute_guard();delta=np.asarray(left)-np.asarray(right)
    if delta.ndim==3:delta=delta[None,...]
    coefficients=np.asarray([g.fft(c) for c in delta]);canonical=coefficient_report(g,coefficients,np,delta,True)
    result=dict(canonical_real_delta_first=canonical)
    if raw_left is not None:
        raw=np.asarray(raw_left)-np.asarray(raw_right)
        if raw.ndim==3:raw=raw[None,...]
        result.update(raw_stored_coefficient_route=coefficient_report(g,raw,np),
            route_weighted_discrepancy=coefficient_report(g,raw-coefficients,np),
            raw_route_scope='Distinct native coefficient subtraction; reference only, no real-IFFT Parseval requirement')
    return result


def observables(p,cj,np):
    compute_guard()
    return dict(primitive=dict(lnrho=np.log(p['rho']),velocity=p['v'],magnetic_over_fixed_donor_B0=p['B']/cj['B0']),
        stored=dict(lnD=p['w'][0],momentum_code_units=p['w'][1:4],magnetic_over_fixed_donor_B0=p['w'][4:7]/cj['B0']))


def raw_observables(u,cj):
    compute_guard();return dict(lnD=u[0],momentum_code_units=u[1:4],magnetic_over_fixed_donor_B0=u[4:7]/cj['B0'])


def endpoint(c, Q,q):
    compute_guard();g,u=q.K.read_state(c['run'],c['cj']);p=Q.make_map(c['cj'],g).prim(u);np=q.np
    need(all(np.isfinite(p[k]).all() for k in ('w','rho','W','v','D')) and np.max(np.abs(p['w'][0]))<=c['cj']['s_abort'] and (p['rho']>0).all() and (p['D']>0).all()
         and (p['W']>=1).all() and (np.sum(p['v']**2,axis=0)<1).all(),'endpoint physical recovery failed')
    values=observables(p,c['cj'],np);raw=raw_observables(u,c['cj']);roundtrip={}
    for field,real in values['stored'].items():
        components=real[None,...] if real.ndim==3 else real;fk=np.asarray([g.fft(x) for x in components]);rk=raw[field]
        if rk.ndim==3:rk=rk[None,...]
        roundtrip[field]=coefficient_report(g,rk-fk,np)
    return g,values,raw,dict(case=c['rule']['id'],source_case=c['cj']['case'],raw_to_real_to_FFT_discrepancy=roundtrip,
        raw_zero_imaginary={k:(a[0,0,0].imag.item() if a.ndim==3 else a[:,0,0,0].imag.tolist()) for k,a in raw.items()},
        scope='One unchanged prim per endpoint; no endpoint filter. Raw roundtrip is reference only, not an error bound.')


def metric_triplet(lo,hi):
    """JSON scalar ratios only; retain numerator0 -> ratio0, undefined p."""
    compute_guard()
    result={}
    for label in lo['components']:
        result[label]=metric_scopes(lo['components'][label],hi['components'][label])
    return dict(components=result,aggregate=metric_scopes(lo['aggregate'],hi['aggregate']),classification='reported_only',resolution_status=RESOLUTION)


def metric_scopes(lo,hi):
    compute_guard()
    def row(a,b):return dict(coarse_half_L2=a,half_quarter_L2=b,**ratio_order(a,b))
    return dict(shells=[dict(q=i,**row(a,b)) for i,(a,b) in enumerate(zip(lo['shell_L2'],hi['shell_L2']))],
        bands=[dict(bounds=a['bounds'],**row(a['L2'],b['L2'])) for a,b in zip(lo['bands'],hi['bands'])],
        partitions={k:row(lo['partitions'][k]['L2'],hi['partitions'][k]['L2']) for k in ('full','zero','nonzero')})


def original_bridge(data, triples):
    compute_guard();out=[]
    mappings={'long_original':('oldoff','self_convergence_off',None),'long_middle':('fine','self_convergence_off_fine','secondary'),
        'long_fine':('fine','self_convergence_off_fine','primary'),'short_secondary':('short','self_convergence_off_short','secondary'),
        'short_middle':('short','self_convergence_off_short','middle'),'short_primary':('short','self_convergence_off_short','primary')}
    for name,triple in triples.items():
        role,key,sub=mappings[name];original=data[role]['summary'][key]
        for representation,fields in triple['fields'].items():
            quoted=None if sub is None and representation=='stored' else original if sub is None else original[sub][representation]
            for field,metric in fields.items():
                old=None if quoted is None else quoted['fields'].get(field);new=metric['canonical_real_delta_first']['aggregate']['partitions']['full']
                entries={}
                for leaf in ('coarse_half_L2','half_quarter_L2'):
                    v=None if old is None else old.get(leaf)
                    entries[leaf]=dict(original=v,new=new[leaf],signed_discrepancy=None if v is None else new[leaf]-v,new_over_original=None if v in (None,0) else new[leaf]/v)
                out.append(dict(triple=name,representation=representation,field=field,values=entries,original_record=copy.deepcopy(old),
                    original_summary_sha256=data[role]['rule']['summary_sha256'],classification='quoted_reference_and_reported_difference_only',original_decision_changed=False))
    return out


def selftest(runs,context,pin):
    compute_guard();out=locations(runs=runs,context=context);claim_attempt(out,'selftest',pin)
    result=dict(schema=SCHEMA,phase='selftest',context_sha256=pin,spec_sha256=SPEC_SHA256,pass_=False,tests=0,expected_tests=8,skips=0,notes=[],fixtures=[],native_solver_runs=0,build_executions=0,scientific_verdict='not_assessed',production_adoption=False)
    try:
        Q,q,d,env=packages(runs,context,pin);np=q.np;g=q.G.Grid(8,8,8);x,z,y=np.indices((8,8,8));zero=np.zeros((8,8,8));sign=lambda index:(-1.)**index
        fixtures=[('constant',np.full_like(zero,2.),4.,0),('mean_lowcos',1.+np.cos(2*np.pi*y/8),1.5,None),
            ('vector_average',np.asarray([np.ones_like(zero),zero,zero]),1./3.,0),('half_y_Nyquist',sign(y),1.,4),
            ('full_x_Nyquist',sign(x),1.,4),('full_z_Nyquist',sign(z),1.,4),('corner',sign(x+y+z),1.,4),
            ('near_equal_delta_first',np.full_like(zero,1.)+2**-40*np.cos(2*np.pi*x/8),None,None)]
        for name,real,expected,shell in fixtures:
            a=real if real.ndim==4 else real[None,...]
            if name=='near_equal_delta_first':a=a-np.ones_like(a)
            fk=np.asarray([g.fft(c) for c in a])
            r=pair_fields(g,real,np.ones_like(real),np)['canonical_real_delta_first'] if name=='near_equal_delta_first' else coefficient_report(g,fk,np,a,True)
            if name=='near_equal_delta_first':
                need(r==coefficient_report(g,fk,np,a,True),'production real-delta-first route differs from prescribed delta fixture')
            if expected is not None:need(identity(r['aggregate']['partitions']['full']['power'],expected)['pass_'],'analytic fixture power failed')
            if shell is not None:need(identity(r['aggregate']['shell_power'][shell],r['aggregate']['partitions']['full']['power'])['pass_'],'analytic fixture shell failed')
            if name=='mean_lowcos':need(identity(r['aggregate']['shell_power'][0],1.)['pass_'] and identity(r['aggregate']['shell_power'][1],.5)['pass_'],'mean/cosine partition failed')
            detail=dict(name=name,report=r)
            if name=='near_equal_delta_first':
                separate=np.asarray([g.fft(real)])-np.asarray([g.fft(np.ones_like(real))]);detail['separate_FFT_route_reference']=coefficient_report(g,separate-fk,np)
                need(r['aggregate']['partitions']['full']['power']>0,'near-equal fixture lost its actual difference')
            detail=E.json_finite_record(detail);result['fixtures'].append(detail);result['tests']+=1
        need(verify_origin_snapshot(d['origin_snapshot'])['pass_'],'origin changed during selftest');result.update(pass_=True,environment=env)
    except Exception as e:result['notes'].append(type(e).__name__+': '+str(e)[:160])
    write_json(out/SELFTEST,result);return result


def analyze(runs,context,pin):
    compute_guard();out=locations(runs=runs,context=context);claim_attempt(out,'analysis',pin)
    result=dict(schema=SCHEMA,phase='analysis',spec_sha256=SPEC_SHA256,pass_=False,context_sha256=pin,analysis_executions=1,cases_decoded=0,pair_count=0,triple_count=0,
        endpoints=[],pairs={},triples={},notes=[],native_solver_runs=0,build_executions=0,scientific_verdict='not_assessed',production_adoption=False,
        classification='reported_only',resolution_status=RESOLUTION,oldoff_scheduler_completion_confirmed=False,oldoff_accounting_collected=False,old_job_queries=0,
        observed_map_scope='Direct and nested implementation observed maps match pinned MF records; actual byte authentication covers selected leaves only, not every unselected table.')
    try:
        fixture=strict_json(safe(out,SELFTEST));need(fixture['pass_'] is True and fixture['tests']==fixture['expected_tests']==8 and fixture['skips']==0
            and fixture['native_solver_runs']==fixture['build_executions']==0 and fixture['context_sha256']==pin and fixture['spec_sha256']==SPEC_SHA256,'all eight bound fixtures must pass before analysis')
        Q,q,d,environment=packages(runs,context,pin);data,_=data_origins();allcases={k:c for role in data.values() for k,c in role['cases'].items()}
        selected=read_spec()['selected']
        result['definitions']={k:copy.deepcopy(selected[k]) for k in ('primary_route','components','shell_definition','bands','partitions','weights','normalization','parseval_accounting','secondary_raw_stored_route','direct_route_parseval','ratios','means','preserved_derived_high_modes','classification','old128_scope')}
        for family,steps in read_spec()['selected']['endpoint_cases'].items():
            previous=None
            for n in steps:
                key=family+'_n'+str(n);c=allcases[key];g,values,raw,detail=endpoint(c,Q,q);detail=E.json_finite_record(detail);result['endpoints'].append(detail);result['cases_decoded']+=1
                if previous is not None:
                    oldkey,oldvalues,oldraw=previous;fields={}
                    for representation,group in values.items():
                        fields[representation]={f:pair_fields(g,oldvalues[representation][f],value,q.np,oldraw[f] if representation=='stored' else None,raw[f] if representation=='stored' else None) for f,value in group.items()}
                    pairkey=oldkey+'__'+key;candidate=E.json_finite_record(dict(cases=[oldkey,key],family=family,fields=fields,classification='reported_only'));result['pairs'][pairkey]=candidate;result['pair_count']+=1
                previous=(key,values,raw)
        for name,steps in read_spec()['selected']['triples'].items():
            family=name.split('_')[0];a,b,c=[family+'_n'+str(n) for n in steps];lo=result['pairs'][a+'__'+b];hi=result['pairs'][b+'__'+c];fields={}
            for rep,group in lo['fields'].items():
                fields[rep]={}
                for f,paths in group.items():
                    fields[rep][f]={route:metric_triplet(paths[route],hi['fields'][rep][f][route]) for route in ('canonical_real_delta_first','raw_stored_coefficient_route') if route in paths}
            candidate=E.json_finite_record(dict(cases=[a,b,c],fields=fields,shared_pairs_nonindependent=True));result['triples'][name]=candidate;result['triple_count']+=1
        result['original_global_RMS_bridge']=E.json_finite_record(original_bridge(data,result['triples']))
        need(result['cases_decoded']==10 and result['pair_count']==8 and result['triple_count']==6,'complete fixed matrix required')
        need(verify_origin_snapshot(d['origin_snapshot'])['pass_'],'origin bytes changed during analysis')
        result.update(E.json_finite_record(dict(environment=environment,source_manifest_sha256=d['source_manifest_sha256'],spec_sha256=SPEC_SHA256,
            limitations=read_spec()['selected']['limits'],integrity_tolerance='4096*float64eps*max(abs(lhs),abs(rhs)); no unit floor; bookkeeping only, not primitive-error bound')
        ));result['pass_']=True
    except Exception as e:result['notes'].append(type(e).__name__+': '+str(e)[:180])
    write_json(out/SUMMARY,result);return result


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True);a=sub.add_parser('prepare')
    for k in ('source-manifest','out-dir'):a.add_argument('--'+k,type=Path,required=True)
    a.add_argument('--source-sha256',required=True)
    for cmd in ('verify','selftest','analyze'):
        a=sub.add_parser(cmd)
        for k in ('runs','context'):a.add_argument('--'+k,type=Path,required=True)
        a.add_argument('--sha256',required=True)
        if cmd=='verify':a.add_argument('--fresh',action='store_true')
    a=p.parse_args(argv)
    if a.command=='prepare':r=prepare(a.source_manifest,a.source_sha256,a.out_dir)
    elif a.command=='verify':verify(a.runs,a.context,a.sha256,a.fresh);r=dict(pass_=True)
    elif a.command=='selftest':r=selftest(a.runs,a.context,a.sha256)
    else:r=analyze(a.runs,a.context,a.sha256)
    print(json.dumps(r if a.command=='prepare' else {k:r[k] for k in ('pass_','cases_decoded','pair_count','triple_count') if k in r},allow_nan=False))
    return 0 if r['pass_'] else 1


if __name__=='__main__':raise SystemExit(main())
