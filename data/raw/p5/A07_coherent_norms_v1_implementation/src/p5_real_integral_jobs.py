"""Run an immutable snapshot of each actual real-source integral refinement."""
import argparse,hashlib,json,os,resource,time,types
from pathlib import Path
from flint import arb,acb,ctx
from p5_campaign import ROOT,claim_attempt


def main():
    p=argparse.ArgumentParser();p.add_argument('--part',choices=['finite','horizon','tail','linear'],required=True)
    p.add_argument('--outdir',type=Path,required=True);p.add_argument('--bits',type=int,default=384)
    p.add_argument('--gauss',type=int,default=16);p.add_argument('--linear',type=Path);a=p.parse_args();ctx.prec=a.bits
    path=ROOT/'src/p5_real_integral_refinement.py';payload=path.read_bytes();digest=hashlib.sha256(payload).hexdigest()
    start=time.monotonic();out=a.outdir.resolve()
    claim_attempt(out,dict(status='RUNNING_NOT_VALIDATED',part=a.part,pid=os.getpid(),bits=a.bits,
        implementation_sha256=digest,scope='Actual complete-source radial component, not a D2 coefficient or gate'))
    (out/'executed_integral_source.py').write_bytes(payload)
    (out/'executed_runner.py').write_bytes(Path(__file__).read_bytes())
    dependencies={}
    dependency_names=['src/p5_certified_real_kernel.py','src/p3_v9_overlap.py','src/p3_v9_source.py','src/p3_v9_jost_certificate.py','src/p5_raw_source_matrix.py']
    dependency_names += [f'data/raw/p5/raw_source_matrices/{angles}/attempt1/matrix.json' for angles in ['224','242','422','244','424','442','444']]
    for name in dependency_names:
        data=(ROOT/name).read_bytes();h=hashlib.sha256(data).hexdigest();dependencies[name]=h
        (out/(h+Path(name).suffix)).write_bytes(data)
    module=types.ModuleType('_p5_immutable_real_integral_attempt');module.__file__=str(path)
    exec(compile(payload,str(path),'exec'),module.__dict__)
    ctx.prec=a.bits
    rad=arb('1e-30');u=acb(arb('.23',rad));v=acb(arb('.41',rad));freqs=[u,v,-(u+v)]
    if a.part=='linear':values=[];meta=module.certify_linear(freqs)
    elif a.part=='finite':values,meta=module.finite_gauss(freqs,gauss=a.gauss)
    elif a.part=='horizon':values,meta=module.integrated_horizon(freqs)
    else:
        linear=None
        if a.linear:
            binding=json.loads(a.linear.read_text())
            if binding['part']!='linear' or binding['parameter_radius']!='1e-30':raise ValueError('wrong linear certificate domain')
            if hashlib.sha256((a.linear.parent/'executed_integral_source.py').read_bytes()).hexdigest()!=binding['implementation_sha256']:
                raise ValueError('linear executed source binding differs')
            (out/'linear_input_result.json').write_bytes(a.linear.read_bytes())
            linear=binding['metadata']
        values,meta=module.signed_exterior(freqs,linear=linear)
    usage=resource.getrusage(resource.RUSAGE_SELF)
    r=dict(status='CERTIFIED_RADIAL_COMPONENT_NOT_FULL_KERNEL_OR_PACKET',part=a.part,
        integrals=list(map(str,values)),metadata=meta,frequencies=list(map(str,freqs)),
        parameter_radius='1e-30',closure='freqs[2]=-(freqs[0]+freqs[1])',bits=ctx.prec,requested_bits=a.bits,
        implementation_sha256=digest,dependencies_sha256=dependencies,
        elapsed_seconds=time.monotonic()-start,user_seconds=usage.ru_utime,max_rss_KiB=usage.ru_maxrss,
        D2_coefficient_certified=False,scientific_gate_awarded=False)
    if a.linear:r['linear_input_sha256']=hashlib.sha256(a.linear.read_bytes()).hexdigest()
    with (out/'result.json').open('x') as f:json.dump(r,f,indent=2);f.write('\n')
    print(json.dumps(dict(part=a.part,integrals=r['integrals'],elapsed_seconds=r['elapsed_seconds'])),flush=True)


if __name__=='__main__':main()
