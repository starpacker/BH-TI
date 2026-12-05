"""Exploratory positive stationary-integral majorant, NOT a physical error certificate.

Finite-box sums below use ordinary binary64 and are explicitly uncertified.
The exact far expression is a candidate conditional on the stated source
majorant; physical retarded/soft identification is a separate proof obligation.
"""
from pathlib import Path
from fractions import Fraction as F
import argparse,csv,json,hashlib,itertools,math,time
import numpy as np
from flint import arb,ctx
ROOT=Path(__file__).resolve().parents[4]

def polynomial():
    source=ROOT/'data/raw/p4/radial_coefficient_integrability/attempt1/certificate.json'
    records=json.loads(source.read_text())['records'];out={};L=[6,6,20];UH=[F(27,28),F(27,28),F(121,28)]
    for (i,j,k),angles in [((0,1,2),'224'),((1,2,0),'242'),((2,0,1),'422')]:
        for r in records:
            if r['angles']!=angles:continue
            op=r['operator'];base=F(r['absolute_integral_bound'])*8381*(12 if k<2 else 180)*F(27,80)/1728
            options=[]
            for slot,b in [(i,int(op['basis1'])),(j,int(op['basis2']))]:
                options.append([(0,F(1))] if not b else [(0,UH[slot]*(39+9*L[slot])/4),(1,9*UH[slot])])
            for (di,ci),(dj,cj) in itertools.product(*options):
                exponents=[0]*3;exponents[i]=int(op['parent1_order'])+1+di;exponents[j]=int(op['parent2_order'])+1+dj;exponents[k]=2-int(op['primitive'])
                assert min(exponents)>=0
                key=tuple(exponents);out[key]=out.get(key,F(0))+base*ci*cj
    assert max(map(sum,out))==11
    return out

def parameters(case):
    with (ROOT/'data/processed/p4/packet_input_parameters.csv').open() as f:rs=sorted((r for r in csv.DictReader(f) if r['case']==case),key=lambda r:int(r['slot']))
    assert len(rs)==3 and all(float(r['width'])==64 for r in rs)
    ws=[F(float(r['omega'])) for r in rs];factor=F(64)
    for r in rs:factor*=F(float(r['A']))/F(float(r['g']))
    return ws,factor

def far_bound(poly,ws,chi,M,T):
    T=F(T);a=max(map(abs,ws))+abs(sum(ws));b=F(1,32);assert T>6*64*abs(sum(ws))
    grouped={}
    for exponents,c in poly.items():grouped[sum(exponents)]=grouped.get(sum(exponents),F(0))+c
    result=F(0);choices=[]
    for degree,c in grouped.items():
        candidates=[]
        for p in range(13):
            for q in range(13):
                if p+q<=degree+2:continue
                value=M[p]*M[q]*3**q*sum((F(math.comb(degree,h))*a**(degree-h)*b**h*T**(h+2-p-q)/(p+q-h-2) for h in range(degree+1)),F(0))
                candidates.append((value,p,q))
        value,p,q=min(candidates);result+=c*value;choices.append(dict(degree=degree,p=p,q=q))
    return 8*M[0]*chi*result,choices

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--out',required=True,type=Path);a=parser.parse_args();a.out.mkdir(parents=True,exist_ok=False);ctx.prec=192;start=time.monotonic()
    poly=polynomial();fpath=ROOT/'data/raw/p4/input_fourier_envelope/fourier_attempt1/fourier.json';dpath=ROOT/'data/raw/p4/input_fourier_envelope/attempt2/derivatives.json'
    fd=json.loads(fpath.read_text());ds=json.loads(dpath.read_text());B=np.array([float(arb(r['Fourier_modulus_ball_upper'])) for r in fd['records']]);M=[r['strict_integer_bound'] for r in ds['bounds']]
    J=(len(B)-3)//2;ii=np.arange(-J,J+1);ss=ii[:,None]+ii[None,:];step=np.pi/8
    b3=np.maximum.reduce([B[np.abs(ss-1)],B[np.abs(ss)],B[np.abs(ss+1)]]);weight=B[np.abs(ii)][:,None]*B[np.abs(ii)][None,:]*b3
    records=[]
    for case in ['packet_T2_generic','packet_T1_cancellation']:
        native,chi=parameters(case);ws=list(map(float,native));q=[np.abs(ws[0]+ii*step/64)+step/128,np.abs(ws[1]+ii*step/64)+step/128,np.abs(-ws[0]-ws[1]-ss*step/64)+step/64]
        values=np.zeros_like(weight)
        powers=[[np.ones_like(v)] for v in q]
        for slot in range(3):
            for j in range(1,12):powers[slot].append(powers[slot][-1]*q[slot])
        for (p,q,r),c in poly.items():values+=float(c)*powers[0][p][:,None]*powers[1][q][None,:]*powers[2][r]
        density=values*weight;finite=[]
        for band in [6,7,8,10,12,16,24,32]:
            mask=(np.abs(ii[:,None])*step+step/2>=band)|(np.abs(ii[None,:])*step+step/2>=band)
            finite.append(dict(half_width_sigma=band,uncertified_finite_box_majorant=float(chi)*step**2*float(np.sum(density[mask]))))
        far=[]
        for T in [255,511,1023,2047]:
            bound,choice=far_bound(poly,native,chi,M,T);far.append(dict(T=T,exact_candidate_far_bound=str(bound),float_value=float(bound),choices=choice))
        records.append(dict(case=case,finite_box_index=J,finite_box_radius=(J+.5)*step,finite=finite,far=far))
        print(json.dumps(dict(case=case,finite=finite,far=[dict(T=r['T'],bound=r['float_value']) for r in far],elapsed=time.monotonic()-start)),flush=True)
    result=dict(status='UNCERTIFIED_POSITIVE_MAJORANT_RECONNAISSANCE_NOT_PHYSICAL_ERROR_BOUND',polynomial_monomials=len(poly),degree=11,records=records,reproducer_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),dependencies={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [fpath,dpath]})
    with (a.out/'reconnaissance.json').open('x') as f:json.dump(result,f,indent=2)
if __name__=='__main__':main()
