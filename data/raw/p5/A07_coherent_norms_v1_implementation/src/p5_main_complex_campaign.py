"""Actual full parent-cell complex convolutions with immutable implementation snapshots."""
import argparse,concurrent.futures,hashlib,json,os,sys,time,traceback
from pathlib import Path
from flint import acb,arb,ctx
from p5_campaign import ROOT
from p5_frequency_taylor_model import TM
from p5_main_parent_campaign import physical_cell
from p5_packet_input_models import convolve_kernel_cell
from p5_taylor_packet_kernel import kernel_taylor


def job(task):
    ci,case,row,degree=task;ctx.prec=384;TM.DEGREE=degree;TM.STRIDE=2*degree+1
    started=time.monotonic();j=row['j'];k=row['k'];fs,H=physical_cell(case,j,k)
    model,metadata=kernel_taylor(row['paths'],fs,[2,2,4],[2,2,-4])
    value,integrand=convolve_kernel_cell(model,fs,case['carriers'],case['width'],[j,k,-j-k],H)
    if not value.is_finite():raise ArithmeticError('nonfinite cell coefficient')
    return dict(status='RIGOROUS_COMPLEX_PARENT_GAMMA_CELL',case_index=ci,j=j,k=k,
        real=value.real.str(100,more=True),imag=value.imag.str(100,more=True),
        actual_input_weighted_model_positive_error=str((4*H**2*integrand.error/(16*arb.pi()**3)).upper()),
        degree=degree,kernel=metadata,elapsed_seconds=time.monotonic()-started)


def run(selection,outdir,workers,degree):
    ctx.prec=384;selection=Path(selection).resolve();outdir=Path(outdir).resolve();outdir.mkdir(parents=True,exist_ok=False)
    data=selection.read_bytes();manifest=json.loads(data);tasks=[]
    # Immutable complete source snapshot is supplied by the bootstrap below.
    bindings={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in Path(__file__).parent.glob('*.py')}
    snapshot_root=Path(__file__).resolve().parents[1]
    claim=dict(status='RUNNING_ACTUAL_COMPLEX_D2_PARENT_CELLS',selection_path=str(selection),
        selection_sha256=hashlib.sha256(data).hexdigest(),workers=workers,degree=degree,bits=384,
        snapshot_directory=str(snapshot_root),implementation_sha256=bindings)
    (outdir/'claim.json').write_text(json.dumps(claim,indent=2)+'\n');(outdir/'cells').mkdir()
    for ci,c in enumerate(manifest['cases']):
        rows=[r for r in c['cells'] if r['selected']]
        rows.sort(key=lambda r:(abs(r['j']),r['j'],abs(r['k']),r['k']))
        for row in rows:tasks.append((ci,c['specification'],row,degree))
    started=time.monotonic();done=0;failures=[];sums=[acb(0),acb(0)]
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
        futures={pool.submit(job,t):t for t in tasks}
        for f in concurrent.futures.as_completed(futures):
            task=futures[f];ci,case,row,_=task;j=row['j'];k=row['k']
            try:
                result=f.result();sums[ci]+=acb(arb(result['real']),arb(result['imag']))
            except Exception as error:
                result=dict(status='FAILED_CELL_RETAINS_ORIGINAL_COMPLETE_BOUND',case_index=ci,j=j,k=k,
                    exception=repr(error),traceback=traceback.format_exc(),original_Gamma_modulus_upper=row['original_absolute_Gamma_cell_bound'])
                failures.append(result)
            path=outdir/'cells'/f'{ci}_{j+17:02d}_{k+17:02d}.json';path.write_text(json.dumps(result,indent=2)+'\n');done+=1
            progress=dict(completed=done,total=len(tasks),failed=len(failures),elapsed_seconds=time.monotonic()-started,
                partial_sums=[dict(real=x.real.str(35,more=True),imag=x.imag.str(35,more=True)) for x in sums])
            (outdir/'progress.json').write_text(json.dumps(progress,indent=2)+'\n');print(json.dumps(progress),flush=True)
    result=dict(status='COMPLETED_COMPLEX_PARENT_CELLS' if not failures else 'PARENT_CELLS_WITH_FAILED_BOUND_FALLBACKS',
        cells=len(tasks),failures=failures,partial_sums=[dict(real=x.real.str(100,more=True),imag=x.imag.str(100,more=True)) for x in sums],
        claim_sha256=hashlib.sha256((outdir/'claim.json').read_bytes()).hexdigest(),elapsed_seconds=time.monotonic()-started,
        D2_coefficient_certified=False,scope='Parent core only; complete positive remainders and repeated/nonparent terms must be added before any D2 coefficient claim.')
    (outdir/'result.json').write_text(json.dumps(result,indent=2)+'\n')


def bootstrap(args):
    import shutil,subprocess
    destination=Path(args.outdir).resolve();snapshot=destination.parent/(destination.name+'_implementation')
    snapshot.mkdir(exist_ok=False);(snapshot/'src').mkdir()
    for p in (ROOT/'src').glob('*.py'):shutil.copyfile(p,snapshot/'src'/p.name)
    for name in ['data','external','reports','configs','theory']:(snapshot/name).symlink_to(ROOT/name,target_is_directory=True)
    env=os.environ.copy();env['PYTHONPATH']=str(snapshot/'src')+os.pathsep+env.get('PYTHONPATH','')
    subprocess.run([sys.executable,str(snapshot/'src'/Path(__file__).name),'--selection',str(Path(args.selection).resolve()),
        '--outdir',str(destination),'--workers',str(args.workers),'--degree',str(args.degree),'--snapshot-execution'],env=env,check=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--selection',required=True);p.add_argument('--outdir',required=True)
    p.add_argument('--workers',type=int,default=16);p.add_argument('--degree',type=int,default=6);p.add_argument('--snapshot-execution',action='store_true');a=p.parse_args()
    if a.snapshot_execution:run(a.selection,a.outdir,a.workers,a.degree)
    else:bootstrap(a)
