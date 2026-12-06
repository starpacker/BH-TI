"""Absolute full-source D2 N42 pairing on the unchanged exact8sigma core.

The conjugate chart has carriers(.15,-.50,.35), angles(2,4,4),m(2,-4,2).
All uncomputed cells retain positive bounds. This module never awards a gate.
"""
import argparse,concurrent.futures,gzip,hashlib,json,os,subprocess,sys,time
from pathlib import Path
from flint import acb,arb,ctx
from p5_campaign import ROOT
from p5_frequency_taylor_model import TM
from p5_frequency_profile_campaign import request_is_covered


def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text())


def dimensionless_interval(index):
    if not isinstance(index,int) or not -20<=index<=20:raise ValueError('outside the intended exact8sigma rectangle')
    step=arb.pi()/8
    return max(arb(-8),(index-arb(1)/2)*step),min(arb(8),(index+arb(1)/2)*step)


def cell_geometry(j,k):
    a,b=dimensionless_interval(j);c,d=dimensionless_interval(k)
    hx=(b-a)/192;hy=(d-c)/192
    fs=[TM(arb('.15')+(a+b)/192)+TM(hx)*TM.variable(0),TM(arb('-.50')+(c+d)/192)+TM(hy)*TM.variable(1)]
    fs.append(-fs[0]-fs[1])
    return fs,hx,hy


def select_cells(rows,budget):
    rows=sorted(rows,key=lambda r:float(arb(r['H_modulus_upper']).upper()),reverse=True)
    selected=[];remaining=list(rows)
    total=sum((arb(r['H_modulus_upper']).upper() for r in remaining),arb(0)).upper()
    for row in list(rows):
        if total<=budget:break
        if not row.get('selectable',True):continue
        selected.append(row);remaining.remove(row)
        total=sum((arb(r['H_modulus_upper']).upper() for r in remaining),arb(0)).upper()
    return selected,total


def prepare(base):
    ctx.prec=384;base=Path(base).resolve();base.mkdir(parents=True,exist_ok=False)
    prior=ROOT/'data/raw/p5/D2_main_gauss_campaign_v1';old=read(prior/'manifest.json')['cases'][0]
    oldres=read(prior/'profile_resources.json');entries={r['id']:r for r in oldres['results'] if r['returncode']==0}
    H=arb.pi()/1536;step=arb.pi()/768;requests=[];ids={s:{} for s in ['u','v','w']}
    for slot,ell,carrier,wide,indices in [('u',2,'.15',1,range(-20,21)),('v',4,'-.50',1,range(-20,21)),('w',4,'.35',2,range(-40,41))]:
        for index in indices:
            key=f'{slot}:{index}';ids[slot][str(index)]=key
            request=dict(id=key,ell=ell,center=(arb(carrier)+index*step).str(100,more=True),scale=(wide*H*arb('1.0000001')).str(100,more=True),degree=28,radius=256)
            entry=None
            if slot=='u' and str(index) in old['profile_ids']['u']:entry=entries[old['profile_ids']['u'][str(index)]]
            elif slot=='v':entry=entries[old['profile_ids']['w'][str(index)]]
            elif slot=='w' and index==0:
                path=ROOT/'data/raw/p5/D2_N42_B_core_pilot_v1/target_profile/attempt1/profile.json.gz'
                entry=dict(directory=str(path.parent.relative_to(ROOT)),profile_sha256=digest(path),returncode=0)
            if entry:
                path=ROOT/entry['directory']/'profile.json.gz'
                if digest(path)!=entry['profile_sha256']:raise ValueError('reused normalized field changed')
                with gzip.open(path,'rt') as h:record=json.load(h)
                if not request_is_covered(record,request):raise ValueError('reused field fails exact requested coverage')
                request['reuse']=dict(entry,path=str(path.relative_to(ROOT)),source_resources_sha256=digest(prior/'profile_resources.json') if slot!='w' else None)
            requests.append(request)
    manifest=dict(status='FROZEN_FULL_SOURCE_SINGLE_OUTPUT_CORE_CERTIFICATION_REQUESTS',carriers=['.15','-.50','.35'],ells=[2,4,4],magnetic=[2,-4,2],width=96,
        intended_dimensionless_parent_rectangle=[-8,8],cell_indices=[-20,20],profile_ids=ids,profiles=requests,
        physical_scope='Full exact8sigma core including clipped partial boundary cells. All outside frequencies are separately bounded by the reviewed full-spectrum certificate. No physical cutoff.',scientific_gate_awarded=False)
    (base/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps(dict(profiles=len(requests),new=sum('reuse' not in r for r in requests),cells=41**2)),flush=True)


def profiles(base,workers):
    ctx.prec=256;base=Path(base).resolve();manifest=read(base/'manifest.json');started=time.monotonic()
    if manifest['status']!='FROZEN_FULL_SOURCE_SINGLE_OUTPUT_CORE_CERTIFICATION_REQUESTS':raise ValueError('unfrozen output core request')
    if not 1<=workers<=16:raise ValueError('at most16one-thread field workers')
    code=ROOT/'src/p5_main_frequency_profiles.py'
    executed=Path(__file__).read_bytes();(base/'executed_profile_dispatch.py').write_bytes(executed)
    claim=dict(manifest_sha256=digest(base/'manifest.json'),pid=os.getpid(),workers=workers,builder_sha256=digest(code),dispatcher_sha256=hashlib.sha256(executed).hexdigest(),source_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip())
    with (base/'profile_dispatch.json').open('x') as h:json.dump(claim,h,indent=2)
    def job(request):
        if 'reuse' in request:
            return dict(request['reuse'],id=request['id'],reused_original_id=request['reuse'].get('id'),elapsed_seconds=0)
        parent=base/'profiles'/hashlib.sha256(request['id'].encode()).hexdigest()[:16];parent.mkdir(parents=True,exist_ok=False)
        directory=parent/'attempt1';log=parent/'attempt1.log'
        argv=[sys.executable,str(code),'--center',request['center'],'--scale',request['scale'],'--ell',str(request['ell']),'--degree','28','--radius','256','--compressed','--outdir',str(directory)]
        (parent/'request.json').write_text(json.dumps(dict(request,argv=argv),indent=2)+'\n');before=time.monotonic()
        with log.open('x') as h:p=subprocess.run(argv,cwd=ROOT,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'),stdout=h,stderr=subprocess.STDOUT)
        r=dict(id=request['id'],directory=str(directory.relative_to(ROOT)),returncode=p.returncode,elapsed_seconds=time.monotonic()-before,log=str(log.relative_to(ROOT)))
        if p.returncode==0:
            path=directory/'profile.json.gz'
            with gzip.open(path,'rt') as h:record=json.load(h)
            if not request_is_covered(record,request):raise ValueError('new normalized field fails exact real coverage')
            r['profile_sha256']=digest(path)
        return r
    results=[]
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        for f in concurrent.futures.as_completed([pool.submit(job,r) for r in manifest['profiles']]):
            results.append(f.result());progress=dict(completed=len(results),total=len(manifest['profiles']),failures=sum(r['returncode']!=0 for r in results),elapsed_seconds=time.monotonic()-started)
            (base/'profile_progress.json').write_text(json.dumps(progress)+'\n')
            if len(results)%16==0:print(json.dumps(progress),flush=True)
    resource=dict(claim,status='TERMINAL_NORMALIZED_FIELD_PROFILES_NOT_A_PAIRING',results=results,elapsed_seconds=time.monotonic()-started)
    with (base/'profile_resources.json').open('x') as h:json.dump(resource,h,indent=2)
    if any(r['returncode']!=0 for r in results):raise RuntimeError('failed fields preserved; no core certificate')


def convolve_output_cell(kernel,fs,hx,hy,j,k):
    from p5_packet_input_models import packet_news_model
    integrand=kernel
    for w,c,index in zip(fs,['.15','-.50','.35'],[j,k,-j-k]):integrand*=packet_news_model(w,c,96,index)
    return integrand.integral()*hx*hy/(4*arb.pi()**2),integrand


def recover_profile_ledger(base):
    """Validate completed artifacts after the documented dispatcher exception.

    Child return codes lost with the failed dispatcher remain UNKNOWN.
    Independent artifact/dependency/domain validation is recorded explicitly.
    """
    ctx.prec=256;base=Path(base).resolve();m=read(base/'manifest.json');results=[]
    for request in m['profiles']:
        if 'reuse' in request:
            entry=dict(request['reuse'],id=request['id'],reused_original_id=request['reuse'].get('id'))
            path=ROOT/entry['directory']/'profile.json.gz'
            if digest(path)!=entry['profile_sha256']:raise ValueError('reused field changed during campaign')
        else:
            parent=base/'profiles'/hashlib.sha256(request['id'].encode()).hexdigest()[:16];path=parent/'attempt1/profile.json.gz'
            if not path.exists():
                log=(parent/'attempt1.log').read_text()
                if 'actual complex Ain disk enclosure does not exclude zero' not in log:raise ValueError('unexpected missing/failed profile')
                results.append(dict(id=request['id'],directory=str(path.parent.relative_to(ROOT)),returncode=None,artifact_verified=False,retained_failure='Auxiliary complex Ain lower bound unresolved; no field bound inferred. Every affected physical cell retains its complete global source bound.',log=str((parent/'attempt1.log').relative_to(ROOT))));continue
            entry=dict(id=request['id'],directory=str(path.parent.relative_to(ROOT)),returncode=None,returncode_scope='UNKNOWN: dispatcher failed in an unrelated reused-record merge. No inferred child process exit code.',profile_sha256=digest(path),log=str((parent/'attempt1.log').relative_to(ROOT)))
            log=(parent/'attempt1.log').read_text()
            if 'normalized_gauss_profile_complete' not in log or 'Traceback' in log:raise ValueError('new field producer log incomplete')
        with gzip.open(path,'rt') as h:r=json.load(h)
        if r['status']!='ACTUAL_NORMALIZED_CANONICAL_FREQUENCY_TAYLOR_GAUSS_FIELDS_NOT_PACKET_COEFFICIENT' or not request_is_covered(r,request):raise ValueError('completed field certificate/domain invalid')
        for name,sha in r['dependencies_sha256'].items():
            if digest(path.parent/(sha+'.py'))!=sha:raise ValueError('completed field producer archive changed')
        previous=arb(r['horizon_endpoint']);previous_text=None
        for panel in r['panels']:
            joined=(arb(panel['left'])==previous) if previous_text is None else (panel['left']==previous_text)
            if not joined or not arb(panel['right'])>previous or len(panel['nodes'])!=r['gauss_order']:raise ValueError('incomplete certified radial coverage')
            previous=arb(panel['right']);previous_text=panel['right']
        if previous!=r['exterior_radius']:raise ValueError('missing radial endpoint')
        entry['artifact_verified']=True;results.append(entry)
    resource=dict(status='INDEPENDENTLY_VERIFIED_COMPLETE_FIELD_ARTIFACTS_AFTER_DISPATCHER_FAILURE',manifest_sha256=digest(base/'manifest.json'),failed_dispatch_claim_sha256=digest(base/'profile_dispatch.json'),failed_dispatch_source_sha256=digest(base/'executed_profile_dispatch.py'),verification_source_sha256=digest(__file__),results=results,
        no_child_exit_codes_fabricated=True,scientific_gate_awarded=False)
    with (base/'profile_resources_recovered_v1.json').open('x') as h:json.dump(resource,h,indent=2)
    print('Verified field artifacts:',len(results),flush=True)


def load_core_profiles(base):
    base=Path(base).resolve();manifest=read(base/'manifest.json');resource_path=base/'profile_resources_recovered_v1.json'
    r=read(resource_path)
    if r['manifest_sha256']!=digest(base/'manifest.json'):raise ValueError('core manifest changed')
    requests={q['id']:q for q in manifest['profiles']};paths={}
    if len(requests)!=len(r['results']):raise ValueError('incomplete field ledger')
    for entry in r['results']:
        key=entry['id'];path=ROOT/entry['directory']/'profile.json.gz'
        if key in paths:raise ValueError('duplicate field')
        if not entry['artifact_verified']:
            paths[key]=None;continue
        if digest(path)!=entry['profile_sha256']:raise ValueError('field hash or coverage ledger invalid')
        with gzip.open(path,'rt') as h:record=json.load(h)
        if not request_is_covered(record,requests[key]):raise ValueError('field does not cover its exact requested domain')
        paths[key]=str(path)
    return manifest,paths,resource_path


def global_H_cell_bound(j,k):
    """Entire-cell positive source bound, also for unresolved canonical fields."""
    from fractions import Fraction as F
    from p5_compact_complement import old
    import p5_d2_cross_coefficient_bounds as cross
    saved=ctx.prec;ctx.prec=256
    r=read(ROOT/'data/raw/p5/D2_N42_main_fractional_complement_v1/certificate.json')
    chi=F(r['source_bound']['chi_exact_rational']);P,_=cross.polynomial([2,4,4],[2,-4,2])
    fd=read(ROOT/'data/raw/p4/input_fourier_envelope/fourier_attempt2/fourier.json')
    B=[old.quantize_upper(arb(x['Fourier_modulus_ball_upper']),128) for x in fd['records']]
    step=arb.pi()/8;H=step/2;cs=[old.ball(F(3,20))+j*step/96,old.ball(F(-1,2))+k*step/96,old.ball(F(7,20))-(j+k)*step/96]
    hs=[H/96,H/96,step/96];Q=[F(old.quantize_upper(abs(c)+h,40),2**40) for c,h in zip(cs,hs)]
    poly=sum((v*Q[0]**a*Q[1]**b*Q[2]**c for (a,b,c),v in P.items()),F(0))
    coefficient=chi*F(B[abs(j)]*B[abs(k)]*max(B[abs(j+k+d)] for d in [-1,0,1]),2**384)*poly
    result=(4*arb.pi()*step**2*old.ball(coefficient)).upper();ctx.prec=saved
    return result


def norm_job(task):
    from p5_main_parent_norm import parent_kernel_modulus
    from p5_taylor_signed_tail import real_frequency_box
    ctx.prec=384;TM.DEGREE=6;TM.STRIDE=13
    j,k,paths=task;fs,hx,hy=cell_geometry(j,k)
    if any(p is None for p in paths):return dict(j=j,k=k,paths=paths,selectable=False,H_modulus_upper=global_H_cell_bound(j,k).str(100,more=True),scope='Unresolved auxiliary normalization, complete global source majorant retained on the entire cell. No omitted physical contribution.')
    result=parent_kernel_modulus(paths,[real_frequency_box(f) for f in fs],[2,4,4],[2,-4,2])
    _,integrand=convolve_output_cell(TM(1),fs,hx,hy,j,k)
    mass=(hx*hy*integrand.abs_bound()/arb.pi()**2).upper()
    # The old routine bounds the raw normalized overlap BEFORE reflection,
    # so its target2 positive bound applies directly to B as well as -R*B.
    target=next(c for c in result['channels'] if c['target']==2)
    bound=(mass*arb(target['C_modulus_upper']).upper()).upper()
    return dict(j=j,k=k,paths=paths,selectable=True,H_modulus_upper=bound.str(100,more=True),physical_input_L1_mass_upper=mass.str(100,more=True),kernel=result,
        scope='Target2 R-free source overlap bound; no division by reflection. All radial endpoints included.')


def norms(base,outdir,workers,budget='1e-7'):
    ctx.prec=384;base=Path(base).resolve();outdir=Path(outdir).resolve();outdir.mkdir(parents=True,exist_ok=False)
    manifest,paths,resource_path=load_core_profiles(base);ctx.prec=384;started=time.monotonic();tasks=[]
    for j in range(-20,21):
        for k in range(-20,21):
            ids=[manifest['profile_ids'][slot][str(index)] for slot,index in [('u',j),('v',k),('w',-j-k)]]
            tasks.append((j,k,[paths[key] for key in ids]))
    (outdir/'cells').mkdir();answers=[]
    claim=dict(status='RUNNING_SINGLE_OUTPUT_CORE_POSITIVE_BOUNDS',pid=os.getpid(),workers=workers,manifest_sha256=digest(base/'manifest.json'),profile_resources_sha256=digest(resource_path),implementation_sha256=digest(__file__),computational_uncomputed_budget=budget,scientific_gate_awarded=False)
    (outdir/'claim.json').write_text(json.dumps(claim,indent=2)+'\n')
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
        for future in concurrent.futures.as_completed([pool.submit(norm_job,t) for t in tasks]):
            r=future.result();answers.append(r)
            (outdir/'cells'/f"{r['j']+20:02d}_{r['k']+20:02d}.json").write_text(json.dumps(r,indent=2)+'\n')
            if len(answers)%32==0 or len(answers)==len(tasks):
                progress=dict(completed=len(answers),total=len(tasks),elapsed_seconds=time.monotonic()-started)
                (outdir/'progress.json').write_text(json.dumps(progress)+'\n');print(json.dumps(progress),flush=True)
    selected,remaining=select_cells(answers,arb(budget));chosen={(r['j'],r['k']) for r in selected}
    for row in answers:row['selected']=(row['j'],row['k']) in chosen
    result=dict(status='FROZEN_SINGLE_OUTPUT_CORE_SELECTION_WITH_FULL_POSITIVE_REMAINDER',claim_sha256=digest(outdir/'claim.json'),rows=answers,selected_cells=len(selected),total_cells=len(answers),uncomputed_H_modulus_upper=remaining.str(100,more=True),scientific_gate_awarded=False)
    (outdir/'selection_manifest.json').write_text(json.dumps(result,indent=2)+'\n');print('Selected cells:',len(selected),'uncomputed bound:',remaining,flush=True)


def complex_job(task):
    from p5_taylor_packet_kernel import kernel_taylor
    ctx.prec=384;degree,row=task;TM.DEGREE=degree;TM.STRIDE=2*degree+1;started=time.monotonic();j=row['j'];k=row['k']
    fs,hx,hy=cell_geometry(j,k)
    B,meta=kernel_taylor(row['paths'],fs,[2,4,4],[2,-4,2],response_target=2)
    value,integrand=convolve_output_cell(B,fs,hx,hy,j,k)
    if not value.is_finite():raise ArithmeticError('nonfinite full-source cell enclosure')
    return dict(status='RIGOROUS_ACTUAL_SINGLE_OUTPUT_PAIRING_CELL',j=j,k=k,real=value.real.str(100,more=True),imag=value.imag.str(100,more=True),
        uniform_integrand_remainder=integrand.error.str(100,more=True),physical_jacobian=str(hx*hy/(4*arb.pi()**2)),kernel=meta,degree=degree,elapsed_seconds=time.monotonic()-started)


def integrate(selection,outdir,workers,degree=8):
    ctx.prec=384;outdir=Path(outdir).resolve();outdir.mkdir(parents=True,exist_ok=False);selection=Path(selection).resolve();s=read(selection)
    if s['status']!='FROZEN_SINGLE_OUTPUT_CORE_SELECTION_WITH_FULL_POSITIVE_REMAINDER' or s['total_cells']!=1681:raise ValueError('incomplete intended core partition')
    rows=[r for r in s['rows'] if r['selected']];rows.sort(key=lambda r:float(arb(r['H_modulus_upper']).upper()),reverse=True)
    (outdir/'cells').mkdir();started=time.monotonic();total=acb(0);errors=[];done=0;fallback=arb(0)
    claim=dict(status='RUNNING_ACTUAL_SINGLE_OUTPUT_COMPLEX_CORE',selection_path=str(selection),selection_sha256=digest(selection),workers=workers,degree=degree,pid=os.getpid(),implementation_sha256=digest(__file__),scientific_gate_awarded=False)
    (outdir/'claim.json').write_text(json.dumps(claim,indent=2)+'\n')
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
        pending={pool.submit(complex_job,(degree,row)):row for row in rows}
        for f in concurrent.futures.as_completed(pending):
            row=pending[f]
            try:
                r=f.result();total+=acb(arb(r['real']),arb(r['imag']))
            except Exception as error:
                r=dict(status='FAILED_CELL_RETAINS_RIGOROUS_POSITIVE_BOUND',j=row['j'],k=row['k'],exception=repr(error),H_modulus_upper=row['H_modulus_upper']);errors.append(r);fallback+=arb(row['H_modulus_upper']).upper()
            (outdir/'cells'/f"{row['j']+20:02d}_{row['k']+20:02d}.json").write_text(json.dumps(r,indent=2)+'\n');done+=1
            if done%16==0 or done==len(rows):
                progress=dict(completed=done,total=len(rows),failed=len(errors),partial_real=total.real.str(35,more=True),partial_imag=total.imag.str(35,more=True),elapsed_seconds=time.monotonic()-started)
                (outdir/'progress.json').write_text(json.dumps(progress)+'\n');print(json.dumps(progress),flush=True)
    remainder=(arb(s['uncomputed_H_modulus_upper']).upper()+fallback).upper()
    total+=acb(arb(0,remainder),arb(0,remainder));physical=total.conjugate()
    native=read(ROOT/'results/phase05/D2_N42_projection_main_fine_v1.json')['H_V1a_core'];native=acb(str(native[0]),str(native[1]));E=abs(physical-native).upper()
    result=dict(status='RIGOROUS_COMPLETE_INTENDED_CORE_SINGLE_OUTPUT_PAIRING',H_V1a_core_real=physical.real.str(100,more=True),H_V1a_core_imag=physical.imag.str(100,more=True),
        native_fine_core_absolute_error_upper=E.str(100,more=True),uncomputed_and_failed_cell_modulus_upper=remainder.str(100,more=True),selected_cells=len(rows),failed_cells=errors,
        core_scope='Exact intended parent8sigma rectangle. Complete published source, canonical physical news, zero-past solution, horizon and all infinity sign sectors; all field, source, radial/frequency model, quadrature and arithmetic errors charged.',
        complements_scope='Entire outside-frequency contribution separately retained in D2_N42_main_fractional_complement_v1, not set to zero.',
        phase_scope='Conjugate even-m chart, H_actual=conj(H_chart); no phase seed used in the phase-independent basis integral.',selection_sha256=digest(selection),claim_sha256=digest(outdir/'claim.json'),elapsed_seconds=time.monotonic()-started,scientific_gate_awarded=False)
    (outdir/'certificate.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k not in ['failed_cells']},indent=2),flush=True)


def bootstrap(action,base,outdir,workers,degree,budget,selection):
    import shutil
    outdir=Path(outdir).resolve();snapshot=outdir.parent/(outdir.name+'_implementation');snapshot.mkdir(parents=True,exist_ok=False);(snapshot/'src').mkdir()
    for path in (ROOT/'src').glob('*.py'):shutil.copyfile(path,snapshot/'src'/path.name)
    for name in ['data','external','reports','configs','theory','results']:(snapshot/name).symlink_to(ROOT/name,target_is_directory=True)
    files={p.name:digest(p) for p in (snapshot/'src').glob('*.py')};(snapshot/'source_sha256.json').write_text(json.dumps(files,indent=2)+'\n')
    command=[sys.executable,str(snapshot/'src'/Path(__file__).name),action,'--base',str(Path(base).resolve()),'--outdir',str(outdir),'--workers',str(workers),'--degree',str(degree),'--budget',budget,'--snapshot-execution']
    if selection:command+=['--selection',str(Path(selection).resolve())]
    subprocess.run(command,cwd=ROOT,env=dict(os.environ,PYTHONPATH=str(snapshot/'src')+os.pathsep+os.environ.get('PYTHONPATH',''),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'),check=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('action',choices=['prepare','profiles','recover','norms','integrate']);p.add_argument('--base',required=True,type=Path);p.add_argument('--workers',type=int,default=16);p.add_argument('--outdir',type=Path);p.add_argument('--selection',type=Path);p.add_argument('--degree',type=int,default=8);p.add_argument('--budget',default='1e-7');p.add_argument('--snapshot-execution',action='store_true');a=p.parse_args()
    if not 1<=a.workers<=16:raise ValueError('at most16certification workers')
    if a.action=='prepare':prepare(a.base)
    elif a.action=='profiles':profiles(a.base,a.workers)
    elif a.action=='recover':recover_profile_ledger(a.base)
    elif not a.snapshot_execution:bootstrap(a.action,a.base,a.outdir,a.workers,a.degree,a.budget,a.selection)
    elif a.action=='norms':norms(a.base,a.outdir,a.workers,a.budget)
    else:integrate(a.selection,a.outdir,a.workers,a.degree)
