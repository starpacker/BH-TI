"""Merge only actual completed, matching disjoint global contour windows."""
import argparse,hashlib,json,time
from pathlib import Path
import mpmath as mp
from p5_campaign import claim_attempt
from p5_complex_absorption import load_attempt,merge_payloads,assemble_values,pair,contour_residue


def merge(directories,outdir):
    start=time.monotonic();outdir=Path(outdir)
    if outdir.exists():raise FileExistsError('preserve previous assembly')
    with mp.workdps(150):
        payloads=[load_attempt(p) for p in directories]
        claim,rows,tails=merge_payloads(payloads)
        channels,points=assemble_values(rows,tails,claim['spec'])
        rho='5e-25';resK=contour_residue([mp.mpc(*p['K']) for p in points],rho)
        resC=[contour_residue([mp.mpc(*p['C'][k]) for p in points],rho) for k in range(3)]
        lineage=[]
        for directory in directories:
            p=Path(directory);lineage.append(dict(directory=str(p.resolve()),sha256={f:hashlib.sha256((p/f).read_bytes()).hexdigest() for f in ['claim.json','resources.json','data_metadata.txt','data_channels.csv','data_tails.csv']}))
        result=dict(status='ASSEMBLED_ACTUAL_COMPLETE_CONTOUR_NO_TOTAL_ERROR_CERTIFICATE',a=claim['a'],profile=claim['profile'],preregistration=claim['preregistration'],points=points,channels=channels,residue_K=pair(resK),residue_C=[pair(z) for z in resC],node_count=claim['spec']['nodes'],lineage=lineage,target_identity_used_to_build_K=False,direct_gravitational_residue_input=False,error_status='hierarchy/endpoint/tail/precision ledger still required; no uniform numerical interval enclosure claimed',assembly_seconds=time.monotonic()-start,assembler_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),analysis_sha256=hashlib.sha256(Path(__file__).with_name('p5_complex_absorption.py').read_bytes()).hexdigest())
    claim_attempt(outdir,dict(scope='ACTUAL_DISJOINT_RAW_PARTS_ASSEMBLY_NOT_NEW_NATIVE_EXECUTION',a=claim['a'],profile=claim['profile'],lineage=lineage))
    with (outdir/'evaluated.json').open('x') as f:json.dump(result,f,indent=2);f.write('\n')
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--parts',nargs='+',required=True,type=Path);p.add_argument('--outdir',required=True,type=Path);a=p.parse_args();r=merge(a.parts,a.outdir)
    print(json.dumps({k:r[k] for k in ['status','a','profile','node_count','residue_K']}))
