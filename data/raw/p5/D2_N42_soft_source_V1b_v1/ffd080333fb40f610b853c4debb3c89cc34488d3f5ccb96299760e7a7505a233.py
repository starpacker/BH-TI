"""Exact positive source-majorant sums for the prescribed packet spectra.

Integer polynomial convolution replaces floating two-dimensional accumulation.
Physical identification is proved separately in STATIONARY_PACKET_MAJORANT.md.
No source calls or physical-class/threshold changes occur in this script.
"""
from pathlib import Path
from fractions import Fraction as F
from flint import arb,ctx,fmpz_poly
import argparse,json,csv,hashlib,itertools,math,time
ROOT=Path(__file__).resolve().parents[4]
GLOW={2:F('3.46410161513775'),4:F('13.41640786499873')}

def ball(q):return arb(q.numerator)/q.denominator

def quantize_upper(v,bits):
    n=int((v*2**bits).upper().ceil().unique_fmpz())+1
    assert arb(n)/2**bits>v
    return n

def polynomial():
    poly={};L=[6,6,20];UH=[F(27,28),F(27,28),F(121,28)]
    assert (5/(14*arb.pi())).sqrt()<ball(F(27,80)) and arb.pi()>3
    source_hashes={}
    for (i,j,k),angles in [((0,1,2),'224'),((1,2,0),'242'),((2,0,1),'422')]:
        path=ROOT/f'data/raw/p4/complete_time_source_KS_{angles}.csv';source_hashes[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest()
        with path.open() as f:
            assert next(f).strip().endswith('f3e87b816478b8a540a6caf3668fb827cd205917623ff62be4f462c409045327')
            rows=list(csv.DictReader(f))
        assert len(rows)==115
        for row in rows:
            n=list(map(F,row['numerator'].split(';')));d=list(map(F,row['denominator'].split(';')));e=len(d)-len(n)-2
            assert e>=0 and d[0]>0 and all(q>=0 for q in d)
            radial=sum((abs(c)/(d[0]*(e+h+1)*2**(e+h+1)) for h,c in enumerate(n)),F(0))
            assert all(int(row[key]) in (0,1) for key in ['basis1','basis2','horizon1','horizon2','primitive'])
            base=radial*8381*(12 if k<2 else 180)*F(27,80)/1728;options=[]
            for slot,b in [(i,int(row['basis1'])),(j,int(row['basis2']))]:
                options.append([(0,F(1))] if not b else [(0,UH[slot]*(39+9*L[slot])/4),(1,9*UH[slot])])
            for (di,ci),(dj,cj) in itertools.product(*options):
                p=[0]*3;p[i]=int(row['parent1_order'])+1+di;p[j]=int(row['parent2_order'])+1+dj;p[k]=2-int(row['primitive']);assert min(p)>=0
                key=tuple(p);poly[key]=poly.get(key,F(0))+base*ci*cj
    assert len(poly)==146 and max(map(sum,poly))==11
    return poly,source_hashes

def case_parameters(case):
    with (ROOT/'data/processed/p4/packet_input_parameters.csv').open() as f:rows=sorted((r for r in csv.DictReader(f) if r['case']==case),key=lambda r:int(r['slot']))
    assert len(rows)==3 and all(float(r['width'])==64 for r in rows)
    ws=[F(float(r['omega'])) for r in rows];chi=F(64)
    for r in rows:
        ell=int(r['ell']);g=GLOW[ell];assert g*g<(12 if ell==2 else 180) and g<F(float(r['g']))
        chi*=F(float(r['A']))/g
    return ws,chi

def far_bound(poly,ws,chi,M,T):
    T=F(T);a=max(map(abs,ws))+abs(sum(ws));b=F(1,32);assert T>6*64*abs(sum(ws));grouped={}
    for powers,c in poly.items():grouped[sum(powers)]=grouped.get(sum(powers),F(0))+c
    result=F(0);choices=[]
    for degree,c in sorted(grouped.items()):
        candidates=[]
        for p in range(13):
            for q in range(13):
                if p+q<=degree+2:continue
                value=M[p]*M[q]*3**q*sum((F(math.comb(degree,h))*a**(degree-h)*b**h*T**(h+2-p-q)/(p+q-h-2) for h in range(degree+1)),F(0))
                candidates.append((value,p,q))
        value,p,q=min(candidates);result+=c*value;choices.append(dict(degree=degree,p=p,q=q))
    return 8*M[0]*chi*result,choices

def weighted_convolution(a,b,c):
    product=fmpz_poly(a)*fmpz_poly(b)
    return int(sum(value*weight for value,weight in zip(product,c)))

def fixture():
    a=[1,2,4,3,1];b=[2,1,5,2,3];c=[j*j+3 for j in range(9)]
    total=weighted_convolution(a,b,c);direct=sum(x*y*c[i+j] for i,x in enumerate(a) for j,y in enumerate(b));assert total==direct
    core=weighted_convolution(a[1:4],b[1:4],c[2:7]);outside=sum(x*y*c[i+j] for i,x in enumerate(a) for j,y in enumerate(b) if i not in range(1,4) or j not in range(1,4));assert total-core==outside

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False);ctx.prec=192;fixture();start=time.monotonic()
    directory=ROOT/'data/raw/p4/input_fourier_envelope';fpath=directory/'fourier_attempt2/fourier.json';dpath=directory/'attempt3/derivatives.json'
    fd=json.loads(fpath.read_text());ds=json.loads(dpath.read_text());assert fd['derivatives_sha256']==hashlib.sha256(dpath.read_bytes()).hexdigest()
    assert ds['central_remainder_derivative_order']==20 and len(ds['bounds'])==13
    M=[r['strict_integer_bound'] for r in ds['bounds']];Fbits=128;Qbits=40;B=[quantize_upper(arb(r['Fourier_modulus_ball_upper']),Fbits) for r in fd['records']]
    poly,source_hashes=polynomial();step=arb.pi()/8;H=step/2;J=(len(B)-3)//2;indices=list(range(-J,J+1));qindices=list(range(-2*J,2*J+1));R=(arb(J)+arb(1)/2)*step
    T=int(R.lower().floor().unique_fmpz());assert arb(T)<R
    B1=[B[abs(j)] for j in indices];B3=[max(B[abs(q-1)],B[abs(q)],B[abs(q+1)]) for q in qindices]
    inside={}
    for band in [6,7,8]:
        b=0
        while (arb(b+1)+arb(1)/2)*step<=band:b+=1
        assert (arb(b)+arb(1)/2)*step<=band and (arb(b+1)+arb(1)/2)*step>band
        inside[band]=b
    results=[]
    for case in ['packet_T2_generic','packet_T1_cancellation']:
        ws,chi=case_parameters(case);assert ball(64*abs(sum(ws)))<H
        q1=[quantize_upper(abs(ball(ws[0])+j*step/64)+H/64,Qbits) for j in indices]
        q2=[quantize_upper(abs(ball(ws[1])+j*step/64)+H/64,Qbits) for j in indices]
        q3=[quantize_upper(abs(-ball(ws[0])-ball(ws[1])-q*step/64)+step/64,Qbits) for q in qindices]
        powers=[]
        for values in [q1,q2,q3]:powers.append([[v**p for v in values] for p in range(12)])
        arrays1=[[b*v for b,v in zip(B1,powers[0][p])] for p in range(12)];arrays2=[[b*v for b,v in zip(B1,powers[1][p])] for p in range(12)];arrays3=[[b*v for b,v in zip(B3,powers[2][p])] for p in range(12)]
        convolutions={};sums={band:F(0) for band in inside}
        for count,((p,q,r),coefficient) in enumerate(sorted(poly.items())):
            key=(p,q)
            if key not in convolutions:
                convolutions[key]=list(fmpz_poly(arrays1[p])*fmpz_poly(arrays2[q]))
            total=int(sum(x*y for x,y in zip(convolutions[key],arrays3[r])))
            for band,b in inside.items():
                core=weighted_convolution(arrays1[p][J-b:J+b+1],arrays2[q][J-b:J+b+1],arrays3[r][2*J-2*b:2*J+2*b+1])
                outside=total-core;assert outside>=0
                sums[band]+=coefficient*F(outside,2**(3*Fbits+Qbits*(p+q+r)))
            if count%32==0:print(json.dumps(dict(case=case,monomial=count,total=len(poly),elapsed=time.monotonic()-start)),flush=True)
        far,choices=far_bound(poly,ws,chi,M,T);bounds=[]
        for band,total in sums.items():
            finite=ball(chi*total)*step**2;combined=finite+ball(far)
            bounds.append(dict(band_sigma=band,finite_box_bound=str(finite.upper()),far_bound=str(ball(far).upper()),total_complement_bound=str(combined.upper()),finite_weighted_sum_exact=str(total)))
        results.append(dict(case=case,far_start=T,far_exact=str(far),far_choices=choices,bounds=bounds))
        print(json.dumps(dict(case=case,bounds=[{k:v for k,v in r.items() if k!='finite_weighted_sum_exact'} for r in bounds],elapsed=time.monotonic()-start)),flush=True)
    result=dict(status='CERTIFIED_POSITIVE_MAJORANT_SUM_NOT_PHASE4_GATE',physical_scope='Prescribed strong compact packets; physical source/soft identification under original perturbative assumptions is proved separately and pending independent review.',normalization='Gamma3=-Re integral sum n1*n2_mixed/(8pi), n2_mixed=2B',integer_convolution_fixture=True,Fourier_quantization_bits=Fbits,frequency_quantization_bits=Qbits,monomials=len(poly),degree=11,finite_box_index=J,finite_box_radius=str(R),records=results,inputs_sha256=source_hashes|{str(fpath.relative_to(ROOT)):hashlib.sha256(fpath.read_bytes()).hexdigest(),str(dpath.relative_to(ROOT)):hashlib.sha256(dpath.read_bytes()).hexdigest()},reproducer_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    with (a.out/'spectral_complement.json').open('x') as f:json.dump(result,f,indent=2)
    print('COMPLETED_EXACT_POSITIVE_MAJORANT_SUM',flush=True)
if __name__=='__main__':main()
