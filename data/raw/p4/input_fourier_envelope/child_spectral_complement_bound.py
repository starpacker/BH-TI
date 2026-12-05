"""Exact positive fixed-output child Fourier complement sums, not total FD/TD errors."""
from pathlib import Path
from fractions import Fraction as F
from flint import arb,ctx
from functools import lru_cache
import argparse,csv,json,hashlib,itertools,math,time
from spectral_complement_bound import ROOT,GLOW,ball,quantize_upper
GUP={2:F('3.46410161513776'),4:F('13.41640786499874')}

@lru_cache(None)
def source_terms(angles):
    with (ROOT/f'data/raw/p4/complete_time_source_KS_{angles}.csv').open() as f:next(f);rows=list(csv.DictReader(f))
    assert len(rows)==115;out=[]
    for r in rows:
        n=list(map(F,r['numerator'].split(';')));d=list(map(F,r['denominator'].split(';')));e=len(d)-len(n)-2;assert e>=0 and d[0]>0 and all(v>=0 for v in d)
        radial=sum((abs(c)/(d[0]*(e+j+1)*2**(e+j+1)) for j,c in enumerate(n)),F(0));out.append((r,radial))
    return out

def child_poly(i,j,k,s):
    ell=[2,2,4];L=[6,6,20];UH=[F(27,28),F(27,28),F(121,28)];angles=f'{ell[i]}{ell[j]}{ell[k]}';poly={}
    assert GUP[ell[k]]**2>(12 if k<2 else 180)
    for row,radial in source_terms(angles):
        base=radial*8381*GUP[ell[k]]*F(27,80)/(12*abs(s)**int(row['primitive']));options=[]
        for slot,b in [(i,int(row['basis1'])),(j,int(row['basis2']))]:options.append([(0,F(1))] if not b else [(0,UH[slot]*(39+9*L[slot])/4),(1,9*UH[slot])])
        for (a,ca),(b,cb) in itertools.product(*options):
            key=(int(row['parent1_order'])+1+a,int(row['parent2_order'])+1+b);assert min(key)>=0
            poly[key]=poly.get(key,F(0))+base*ca*cb
    assert max(map(sum,poly))<=10
    return poly

def far(poly,omega,s,chi,M,T):
    T=F(T);a=max(abs(omega),abs(s-omega));b=F(1,64);group={}
    for powers,c in poly.items():group[sum(powers)]=group.get(sum(powers),F(0))+c
    total=F(0);choices=[]
    for d,c in sorted(group.items()):
        options=[]
        for p in range(13):
            for q in range(13):
                if p+q<=d+1:continue
                value=M[p]*M[q]*2**q*sum((F(math.comb(d,h))*a**(d-h)*b**h*T**(h+1-p-q)/(p+q-h-1) for h in range(d+1)),F(0));options.append((value,p,q))
        value,p,q=min(options);total+=c*value;choices.append(dict(degree=d,p=p,q=q))
    return 2*chi*total,choices

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False);ctx.prec=192;start=time.monotonic();directory=ROOT/'data/raw/p4/input_fourier_envelope'
    fpath=directory/'fourier_attempt2/fourier.json';dpath=directory/'attempt3/derivatives.json';fd=json.loads(fpath.read_text());ds=json.loads(dpath.read_text());assert fd['derivatives_sha256']==hashlib.sha256(dpath.read_bytes()).hexdigest()
    M=[r['strict_integer_bound'] for r in ds['bounds']];Fbits=128;Qbits=40;B=[quantize_upper(arb(r['Fourier_modulus_ball_upper']),Fbits) for r in fd['records']];delta=arb.pi()/8;H=delta/2;records=[]
    with (ROOT/'data/processed/p4/packet_input_parameters.csv').open() as f:inputs=list(csv.DictReader(f))
    for case in ['packet_T2_generic','packet_T1_cancellation']:
        rows=sorted((r for r in inputs if r['case']==case),key=lambda r:int(r['slot']));ws=[F(float(r['omega'])) for r in rows]
        for k,(i,j) in enumerate([(1,2),(2,0),(0,1)]):
            for offset in [-1/64,0.,1/64]:
                s=F(float(-float(ws[k])+offset));t=64*(s-ws[i]-ws[j]);nearest=int(round(float(ball(t)/delta)));assert abs(ball(t)-nearest*delta)<H
                J=len(B)-1-(abs(nearest)+1);inds=list(range(-J,J+1));R=(arb(J)+arb(1)/2)*delta;T=int(R.lower().floor().unique_fmpz());assert T>2*abs(t)
                chi=F(64)*F(float(rows[i]['A']))*F(float(rows[j]['A']))/(GLOW[int(rows[i]['ell'])]*GLOW[int(rows[j]['ell'])])
                poly=child_poly(i,j,k,s);q1=[quantize_upper(abs(ball(ws[i])+n*delta/64)+H/64,Qbits) for n in inds];q2=[quantize_upper(abs(ball(s-ws[i])-n*delta/64)+H/64,Qbits) for n in inds]
                weights=[B[abs(n)]*max(B[abs(-n+nearest+d)] for d in [-1,0,1]) for n in inds];outside=[not (arb(abs(n))+arb(1)/2)*delta<=8 for n in inds]
                powers1=[[v**p for v in q1] for p in range(11)];powers2=[[v**p for v in q2] for p in range(11)];total=F(0)
                for (p,q),c in poly.items():
                    value=sum(w*x*y for w,x,y,keep in zip(weights,powers1[p],powers2[q],outside) if keep)
                    total+=c*F(value,2**(2*Fbits+Qbits*(p+q)))
                finite=ball(chi*total)*delta;tail,choices=far(poly,ws[i],s,chi,M,T);bound=finite+ball(tail)
                record=dict(case=case,reference_slot=k+1,offset=offset,output_frequency=float(s),finite_box_index=J,far_start=T,finite_bound=str(finite.upper()),far_bound=str(ball(tail).upper()),total_complement_bound=str(bound.upper()),far_choices=choices)
                records.append(record);print(json.dumps({key:value for key,value in record.items() if key!='far_choices'}),flush=True)
    result=dict(status='CERTIFIED_FIXED_OUTPUT_POSITIVE_SPECTRAL_SUM_NOT_TOTAL_ERROR',band_definition='abs(64*(omega_first_parent-carrier_first_parent))<=8; remaining parent frequency fixed by output closure',physical_scope='Actual full-source n2_mixed=2B at nine nonsoft output frequencies per case, not full time-waveform L2, core solver uncertainty or P4 gate.',records=records,dependencies={str(fpath.relative_to(ROOT)):hashlib.sha256(fpath.read_bytes()).hexdigest(),str(dpath.relative_to(ROOT)):hashlib.sha256(dpath.read_bytes()).hexdigest()},reproducer_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),elapsed=time.monotonic()-start)
    with (a.out/'child_complement.json').open('x') as f:json.dump(result,f,indent=2)
    print('COMPLETED_FIXED_OUTPUT_COMPLEMENT_SUM',flush=True)
if __name__=='__main__':main()
