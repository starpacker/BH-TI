"""Cancellation-preserving complete KS source, regular at the horizon."""
import hashlib,json
from flint import acb,arb
from p5_raw_source_matrix import scalar
from p5_campaign import ROOT
from p3_v9_source import angular_symbols,_algebraic,PINNED_SHA256


class RegularSourceMatrix:
    def __init__(self,angles,magnetic,u,v,convert=acb):
        self.convert=convert
        self.path=ROOT/f"data/raw/p5/regular_source_matrices/{''.join(map(str,angles))}/attempt1/matrix.json"
        self.record=json.loads(self.path.read_text())
        if self.record['source_sha256']!=PINNED_SHA256 or self.record['angles']!=list(angles):raise ValueError('wrong complete source')
        if hashlib.sha256((self.path.parent/'executed_source.py').read_bytes()).hexdigest()!=self.record['implementation_sha256']:raise ValueError('compiler archive changed')
        for path,digest in self.record['dependencies_sha256'].items():
            if hashlib.sha256((ROOT/path).read_bytes()).hexdigest()!=digest:raise ValueError('compiler dependency changed')
        angular,js=angular_symbols(*angles,*magnetic)
        alpha=_algebraic(angular*js[0],convert,lambda x:x.sqrt())
        alpha*=(convert((2*angles[0]+1)*(2*angles[1]+1)*(2*angles[2]+1))/(4*convert(arb.pi()))).sqrt()
        self.rows=[]
        for row in self.record['records']:
            exps=row['denominator_exponents']
            if exps[4] or row['radial_degree_gap']<2:raise ValueError('unproved regular matrix structure')
            groups={}
            for term in row['numerator']:
                p,q,r=term['powers'];groups.setdefault(r,{}).setdefault(p,{})[q]=convert(scalar(term['real'],term['imag']))
            coefficients={}
            for r,poly in groups.items():
                value=convert(0)
                for p in range(max(poly),-1,-1):
                    sub=poly.get(p,{});inner=convert(0)
                    for q in range(max(sub,default=0),-1,-1):inner=inner*v+sub.get(q,convert(0))
                    value=value*u+inner
                value*=alpha
                for base,e in zip([u,v,u+v,1-4*acb(0,1)*u,1-4*acb(0,1)*v],exps[:3]+exps[-2:]):value/=base**e
                coefficients[sum(exps[3:7])-r]=value
            self.rows.append((row['basis'],coefficients,exps[4:7]))

    def entries_z(self,z):
        result=[]
        for basis,coefficients,exps in self.rows:
            value=self.convert(0)
            for n in range(max(coefficients),-1,-1):value=value*z+coefficients.get(n,self.convert(0))
            for base,e in zip([1-2*z,2+3*z,3+z],exps):value/=base**e
            result.append(value)
        return result

    def source(self,n1,zeta1,n2,zeta2,r):
        left=[n1,zeta1];right=[n2,zeta2]
        return sum((value*left[basis[0]]*right[basis[1]] for (basis,_,_),value in zip(self.rows,self.entries_z(1/r))),self.convert(0))
