"""Exact source compiler extension to the registered244/444 cross sectors.

Approved modules remain byte-identical. A private namespace changes ONLY
the former software angular allowlist; every published source operation and
KS algebraic identity is then recomputed, never assumed by analogy.
"""
import argparse,csv,hashlib,json,time
from pathlib import Path
import sympy as sp
from p5_campaign import ROOT
from p3_v9_source import source_sha256,PINNED_SHA256
from p4_complete_time_source_inventory import polynomial

ALLOWED=((2,4,4),(4,2,4),(4,4,2),(4,4,4))


def compile_sector(angles,directory):
    angles=tuple(angles);directory=Path(directory)
    if angles not in ALLOWED:raise ValueError('registered missing cross sectors only')
    if source_sha256()!=PINNED_SHA256:raise ValueError('published Einstein source changed')
    directory.mkdir(parents=True,exist_ok=False);started=time.monotonic()
    baseline=json.loads((ROOT/'reports/phase_05/approved_baseline_sha256.json').read_text())['files']
    names=['src/p4_time_radial_source.py','src/p4_ks_source.py']
    originals={}
    for name in names:
        data=(ROOT/name).read_bytes();digest=hashlib.sha256(data).hexdigest()
        if digest!=baseline[name]:raise ValueError('approved compiler changed')
        originals[name]=digest
        (directory/(digest+'.py')).write_bytes(data)
    radial_source=(ROOT/names[0]).read_text()
    old='if angles not in ((2,2,4),(2,4,2),(4,2,2)):'
    new='if angles not in ((2,4,4),(4,2,4),(4,4,2),(4,4,4)):'
    if radial_source.count(old)!=1:raise ValueError('unexpected compiler source; no implicit rewrite')
    transformed=radial_source.replace(old,new)
    (directory/'private_radial_compiler.py').write_text(transformed)
    radial={'__file__':str(ROOT/names[0]),'__name__':'_p5_private_cross_radial'}
    exec(compile(transformed,'_p5_private_cross_radial','exec'),radial)
    ks={'__file__':str(ROOT/names[1]),'__name__':'_p5_private_cross_ks'}
    exec(compile((ROOT/names[1]).read_text(),'_p5_private_cross_ks','exec'),ks)
    ks['compile_radial']=radial['compile_radial']
    result=ks['compile_ks'](angles)
    certificate=result['certificate'];ops=result['operators']
    if any(certificate['regularized_r2_pole_orders']):raise ArithmeticError('cross-source horizon poles remain')
    x=radial['RADIAL'];rows=[]
    for op in ops:
        n,d=polynomial(str(op['coefficient']),x)
        row=dict(basis1=op['basis1'],basis2=op['basis2'],parent1_order=op['parent1_order'],parent2_order=op['parent2_order'],
                 horizon1=op['parent1_horizon_filter'],horizon2=op['parent2_horizon_filter'],primitive=op['output_primitive'],numerator=n,denominator=d)
        # These are prerequisites for the same fixed-input majorant argument,
        # not extra restrictions imposed on the physical GR source.
        num=list(map(sp.Rational,n.split(';')));den=list(map(sp.Rational,d.split(';')))
        row['radial_integrability_e']=len(den)-len(num)-2
        row['positive_denominator_verified']=bool(den[0]>0 and all(v>=0 for v in den))
        rows.append(row)
    path=directory/'complete_time_source_KS.csv'
    with path.open('x',newline='') as f:
        f.write('# BH_TI_COMPLETE_SOURCE,KS,'+','.join(map(str,angles))+','+PINNED_SHA256+'\n')
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
    ready=all(r['radial_integrability_e']>=0 and r['positive_denominator_verified'] and min(r['parent1_order'],r['parent2_order'])>=-1 and r['primitive'] in (0,1) for r in rows)
    r=dict(status='EXACT_CROSS_SOURCE_KS_INVENTORY',angles=angles,operator_count=len(rows),certificate=certificate,
           same_forward_majorant_prerequisites_met=ready,source_sha256=source_sha256(),
           source_csv_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),approved_compiler_sha256=originals,
           private_radial_sha256=hashlib.sha256(transformed.encode()).hexdigest(),
           only_radial_compiler_semantic_change=dict(before=old,after=new),
           implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),elapsed_seconds=time.monotonic()-started,
           scope='Exact full source and zero-past KS algebra only. No numerical GR coefficient, spectral bound or admissible-response-class obstruction claimed.')
    (directory/'certificate.json').write_text(json.dumps(r,indent=2)+'\n')
    print(json.dumps(r),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--angles',required=True,nargs=3,type=int);p.add_argument('--outdir',required=True,type=Path)
    a=p.parse_args();compile_sector(a.angles,a.outdir)
