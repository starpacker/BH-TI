"""Evaluate exact, cancellation-preserving full-source S/f matrices."""
import hashlib,json
from fractions import Fraction
from pathlib import Path
from flint import acb,arb
from p5_campaign import ROOT
from p3_v9_source import angular_symbols,_algebraic,PINNED_SHA256


def scalar(real,imag):
    a=Fraction(real);b=Fraction(imag)
    return acb(arb(a.numerator)/a.denominator,arb(b.numerator)/b.denominator)


class RawSourceMatrix:
    def __init__(self,angles,magnetic,u,v,convert=acb):
        self.path=ROOT/f"data/raw/p5/raw_source_matrices/{''.join(map(str,angles))}/attempt1/matrix.json"
        self.record=json.loads(self.path.read_text());self.convert=convert
        if self.record['source_sha256']!=PINNED_SHA256 or self.record['angles']!=list(angles):raise ValueError('wrong complete source')
        if hashlib.sha256((self.path.parent/'executed_source.py').read_bytes()).hexdigest()!=self.record['implementation_sha256']:
            raise ValueError('source compiler archive changed')
        angular,js=angular_symbols(*angles,*magnetic)
        alpha=_algebraic(angular*js[0],convert,lambda x:x.sqrt())
        alpha*= (convert((2*angles[0]+1)*(2*angles[1]+1)*(2*angles[2]+1))/(4*convert(arb.pi()))).sqrt()
        self.rows=[]
        for row in self.record['records']:
            exps=row['denominator_exponents']
            if exps[-2:]!=[0,0] or row['radial_degree_gap']<2:raise ValueError('unproved raw matrix structure')
            groups={}
            for term in row['numerator']:
                p,q,r=term['powers'];groups.setdefault(r,{}).setdefault(p,{})[q]=convert(scalar(term['real'],term['imag']))
            coeff={}
            for r,poly in groups.items():
                value=convert(0)
                for p in range(max(poly),-1,-1):
                    sub=poly.get(p,{})
                    inner=convert(0)
                    for q in range(max(sub,default=0),-1,-1):inner=inner*v+sub.get(q,convert(0))
                    value=value*u+inner
                value*=alpha
                for base,e in zip([u,v,u+v],exps[:3]):
                    for _ in range(e):value/=base
                coeff[r]=value
            degree=sum(exps[3:7])
            zcoeff={degree-r:value for r,value in coeff.items()}
            self.rows.append((row['basis'],zcoeff,exps[4:7]))

    def entries_z(self,z):
        result=[]
        for basis,coeff,exps in self.rows:
            value=self.convert(0)
            for n in range(max(coeff),-1,-1):value=value*z+coeff.get(n,self.convert(0))
            for base,e in zip([1-2*z,2+3*z,3+z],exps):
                for _ in range(e):value/=base
            result.append(value)
        return result

    def source(self,phi1,psi1,phi2,psi2,r):
        entries=self.entries_z(1/r);left=[phi1,psi1];right=[phi2,psi2]
        return sum((value*left[basis[0]]*right[basis[1]] for (basis,_,_),value in zip(self.rows,entries)),self.convert(0))
