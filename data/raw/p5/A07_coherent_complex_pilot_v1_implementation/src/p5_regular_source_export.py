"""Export exact complete-source matrices in the horizon regular KS basis."""
import argparse,hashlib,json,time
from pathlib import Path
import sympy as sp
from p5_campaign import ROOT
from p5_raw_source_export import ALLOWED
from p3_v9_source import PINNED_SHA256,source_sha256


def export(angles,out):
    angles=tuple(angles);out=Path(out)
    if angles not in ALLOWED or source_sha256()!=PINNED_SHA256:raise ValueError('unapproved source/multipoles')
    out.mkdir(parents=True,exist_ok=False);started=time.monotonic()
    directory=ROOT/f"data/raw/p5/raw_source_matrices/{''.join(map(str,angles))}/attempt1"
    original=json.loads((directory/'matrix.json').read_text())
    if original['source_sha256']!=PINNED_SHA256:raise ValueError('source lineage mismatch')
    namespaces=[];dependencies={}
    for name in ['private_radial_source.py','private_ks_source.py']:
        path=directory/name;data=path.read_bytes();digest=hashlib.sha256(data).hexdigest()
        dependencies[str(path.relative_to(ROOT))]=digest;(out/name).write_bytes(data)
        ns={'__file__':str(ROOT/('src/p4_time_radial_source.py' if 'radial' in name else 'src/p4_ks_source.py')),'__name__':'_p5_regular_'+name[:-3]}
        exec(compile(data,str(path),'exec'),ns);namespaces.append(ns)
    radial,ks=namespaces;ks['compile_radial']=radial['compile_radial'];record=ks['compile_ks'](angles)
    t=record['_algebra'];rows=[]
    for basis,value in record['_localized'].items():
        exponents=list(value.exponents)
        if exponents[4]:raise ArithmeticError('KS horizon pole did not cancel exactly')
        terms=[]
        for powers,c in sorted(value.numer.items()):
            a=t.ALG.to_sympy(c);re=sp.simplify(sp.re(a));im=sp.simplify(sp.im(a))
            if not re.is_Rational or not im.is_Rational:raise ArithmeticError('nonrational source')
            terms.append(dict(powers=list(powers),real=str(re),imag=str(im)))
        gap=sum(exponents[3:7])-max(row['powers'][2] for row in terms)
        if gap<2:raise ArithmeticError('regular source lacks integrable infinity decay')
        rows.append(dict(basis=list(basis),denominator_exponents=exponents,numerator=terms,radial_degree_gap=gap))
    data=Path(__file__).read_bytes();(out/'executed_source.py').write_bytes(data)
    result=dict(status='EXACT_COMPLETE_REGULAR_KS_SOURCE_MATRICES',angles=angles,records=rows,
        source_sha256=source_sha256(),implementation_sha256=hashlib.sha256(data).hexdigest(),
        dependencies_sha256=dependencies,ks_certificate=record['certificate'],
        stripped_basis='n, zeta=(n_r-2*UH*n/(1-4*i*omega))/f',
        source_scope='Complete S/f after physical canonical phase stripping; angular factor restored exactly once',
        elapsed_seconds=time.monotonic()-started)
    with (out/'matrix.json').open('x') as h:json.dump(result,h,indent=2);h.write('\n')
    print(json.dumps(dict(angles=angles,gaps=[r['radial_degree_gap'] for r in rows],elapsed_seconds=result['elapsed_seconds'])),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--angles',required=True,nargs=3,type=int);p.add_argument('--outdir',required=True,type=Path)
    a=p.parse_args();export(a.angles,a.outdir)
