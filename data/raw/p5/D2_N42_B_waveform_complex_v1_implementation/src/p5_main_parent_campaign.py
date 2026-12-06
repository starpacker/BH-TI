"""Complete parent-cell norms and conservative selection for exact D2 coefficients."""
import argparse,concurrent.futures,gzip,hashlib,json,time
from pathlib import Path
from flint import arb,ctx
from p5_campaign import ROOT
from p5_frequency_taylor_model import TM
from p5_taylor_signed_tail import real_frequency_box
from p5_main_parent_norm import parent_kernel_modulus
from p5_packet_input_models import packet_news_model
from p5_frequency_profile_campaign import request_is_covered


def physical_cell(case,j,k):
    step=arb.pi()/8;width=case['width'];H=step/(2*width);carriers=case['carriers']
    fs=[TM(arb(carriers[0])+j*step/width)+TM(H)*TM.variable(0),
        TM(arb(carriers[1])+k*step/width)+TM(H)*TM.variable(1)]
    fs.append(-fs[0]-fs[1])
    return fs,H


def norm_job(task):
    case_index,case,j,k,paths=task;ctx.prec=384
    fs,H=physical_cell(case,j,k);boxes=[real_frequency_box(w) for w in fs]
    result=parent_kernel_modulus(paths,boxes,[2,2,4],[2,2,-4])
    weight=TM(1)
    for w,c,index in zip(fs,case['carriers'],[j,k,-j-k]):weight*=packet_news_model(w,c,case['width'],index)
    mass=(4*H**2/(16*arb.pi()**3)*weight.abs_bound()).upper()
    contribution=(mass*arb(result['K_modulus_upper']).upper()).upper()
    return case_index,j,k,dict(kernel=result,physical_input_L1_cell_mass_upper=str(mass),
        original_absolute_Gamma_cell_bound=str(contribution),paths=list(map(str,paths)))


def run(base,outdir,workers=16,budget='0.0000002'):
    ctx.prec=384;base=Path(base).resolve();outdir=Path(outdir).resolve();outdir.mkdir(parents=True,exist_ok=False)
    start=time.monotonic();mpath=base/'manifest.json';rpath=base/'profile_resources.json'
    data=mpath.read_bytes();manifest=json.loads(data);resource=json.loads(rpath.read_text())
    if resource['manifest_sha256']!=hashlib.sha256(data).hexdigest():raise ValueError('main field manifest changed')
    requests={r['id']:r for r in manifest['profiles']};profiles={}
    if len(resource['results'])!=len(requests):raise ValueError('incomplete main field resource ledger')
    for result in resource['results']:
        if result['returncode']!=0:raise ValueError('main Gauss field profile failed')
        path=ROOT/result['directory']/'profile.json.gz'
        if hashlib.sha256(path.read_bytes()).hexdigest()!=result['profile_sha256']:raise ValueError('main field profile changed')
        with gzip.open(path,'rt') as h:record=json.load(h)
        if not request_is_covered(record,requests[result['id']]):raise ValueError('main field domain coverage failed')
        profiles[result['id']]=str(path)
    ctx.prec=384;tasks=[]
    for case_index,case in enumerate(manifest['cases']):
        for j in range(-17,18):
            for k in range(-17,18):
                ids=[case['profile_ids']['u'][str(j)],case['profile_ids']['v'][str(k)],case['profile_ids']['w'][str(-j-k)]]
                tasks.append((case_index,case,j,k,[profiles[key] for key in ids]))
    bindings={}
    for name in ['src/p5_main_parent_campaign.py','src/p5_main_parent_norm.py','src/p5_packet_kernel_boxes.py',
        'src/p5_regular_source_matrix.py','src/p5_raw_source_matrix.py','src/p5_packet_input_models.py',
        'src/p5_frequency_taylor_model.py','src/p5_taylor_signed_tail.py']:
        payload=(ROOT/name).read_bytes();digest=hashlib.sha256(payload).hexdigest();bindings[name]=digest;(outdir/(digest+'.py')).write_bytes(payload)
    (outdir/'claim.json').write_text(json.dumps(dict(status='RUNNING_PARENT_REAL_NORMS_NOT_COEFFICIENTS',workers=workers,
        manifest_sha256=hashlib.sha256(data).hexdigest(),profile_resources_sha256=hashlib.sha256(rpath.read_bytes()).hexdigest(),
        dependencies_sha256=bindings),indent=2)+'\n')
    answers={i:[] for i in range(len(manifest['cases']))};completed=0;cellsdir=outdir/'cells';cellsdir.mkdir()
    for i in answers:(cellsdir/f'case{i}').mkdir()
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as executor:
        pending=[executor.submit(norm_job,task) for task in tasks]
        for future in concurrent.futures.as_completed(pending):
            case_index,j,k,result=future.result();answers[case_index].append(dict(j=j,k=k,**result))
            path=cellsdir/f'case{case_index}'/f'{j+17:02d}_{k+17:02d}.json'
            with path.open('x') as h:json.dump(result,h,indent=2);h.write('\n')
            completed+=1
            if completed%32==0 or completed==len(tasks):
                progress=dict(completed=completed,total=len(tasks),elapsed_seconds=time.monotonic()-start)
                (outdir/'progress.json').write_text(json.dumps(progress)+'\n');print(json.dumps(progress),flush=True)
    cases=[]
    for i,case in enumerate(manifest['cases']):
        rows=answers[i];rows.sort(key=lambda r:float(arb(r['original_absolute_Gamma_cell_bound']).upper()),reverse=True)
        remaining=sum((arb(r['original_absolute_Gamma_cell_bound']).upper() for r in rows),arb(0));selected=0
        for row in rows:
            row['selected']=False
            if not remaining>arb(budget):break
            row['selected']=True;selected+=1;remaining-=arb(row['original_absolute_Gamma_cell_bound']).upper()
        # Re-sum positively; no subtraction roundoff is used as a proof.
        remainder=sum((arb(r['original_absolute_Gamma_cell_bound']).upper() for r in rows if not r.get('selected',False)),arb(0)).upper()
        for row in rows:row.setdefault('selected',False)
        cases.append(dict(specification=case,selected_cells=selected,total_cells=len(rows),
            uncomputed_parent_Gamma_modulus_upper=str(remainder),cells=rows))
        print(json.dumps(dict(case=case['label'],selected_cells=selected,remainder=str(remainder))),flush=True)
    result=dict(status='FROZEN_PARENT_CELL_SELECTION_WITH_COMPLETE_REAL_REMAINDER',cases=cases,
        computational_uncomputed_parent_budget=budget,dependencies_sha256=bindings,
        main_manifest_sha256=hashlib.sha256(data).hexdigest(),main_profile_resources_sha256=hashlib.sha256(rpath.read_bytes()).hexdigest(),
        scope='Only numerical work ordering/refinement changes. Every uncomputed parent cell retains its complete actual GR modulus times actual input L1 mass; nonparent regions are certified separately.',
        elapsed_seconds=time.monotonic()-start,D2_coefficient_certified=False)
    with (outdir/'selection_manifest.json').open('x') as h:json.dump(result,h,indent=2);h.write('\n')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--base',required=True,type=Path);p.add_argument('--outdir',required=True,type=Path)
    p.add_argument('--workers',type=int,default=16);p.add_argument('--budget',default='0.0000002');a=p.parse_args()
    run(a.base,a.outdir,a.workers,a.budget)
