"""Full continuum absolute bounds for the two registered D2 cross harmonics.

All frequencies, including soft strips and noncompact packet spectra, are
integrated by positive exact sums. Zero-centered disks are NOT exact zeros.
"""
import argparse,csv,hashlib,itertools,json,math,time
from fractions import Fraction as F
from pathlib import Path
import sympy as sp
from flint import arb,ctx,fmpz_poly
from p5_campaign import ROOT,load_registration
from p5_input_bounds import normalization_interval
from p3_v9_source import angular_symbols,PINNED_SHA256
from p5_compact_complement import far_bound,upper_rational
import importlib.util


def polynomial(ells,ms):
    result={};lineage=[];C={2:17,4:29};UH={2:F(27,28),4:F(121,28)}
    for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
        angles=tuple(ells[s] for s in [i,j,k]);name=''.join(map(str,angles))
        directory=ROOT/f'data/raw/p5/D2_cross_sources/{name}/attempt1'
        cert=json.loads((directory/'certificate.json').read_text());path=directory/'complete_time_source_KS.csv'
        if cert['angles']!=list(angles) or cert['source_sha256']!=PINNED_SHA256 or not cert['same_forward_majorant_prerequisites_met']:
            raise ValueError('cross source identity/integrability not proved')
        digest=hashlib.sha256(path.read_bytes()).hexdigest()
        if digest!=cert['source_csv_sha256']:raise ValueError('exact source inventory changed')
        angular,js=angular_symbols(*angles,ms[i],ms[j])
        alpha2=sp.simplify(angular**2*js[0]**2*sp.Rational(math.prod(2*l+1 for l in angles),4))
        if not alpha2.is_Rational or not alpha2>0:raise ValueError('nonzero angular normalization required')
        angular_upper=upper_rational((arb(int(alpha2.p))/int(alpha2.q)/arb.pi()).sqrt())
        with path.open() as f:
            if not next(f).strip().endswith(PINNED_SHA256):raise ValueError('unpublished source')
            rows=list(csv.DictReader(f))
        for row in rows:
            ns=list(map(F,row['numerator'].split(';')));ds=list(map(F,row['denominator'].split(';')))
            e=len(ds)-len(ns)-2
            if e<0 or ds[0]<=0 or any(c<0 for c in ds):raise ArithmeticError('radial L1 majorant unavailable')
            radial=sum((abs(v)/(ds[0]*(e+h+1)*2**(e+h+1)) for h,v in enumerate(ns)),F(0))
            gout=12 if ells[k]==2 else 180
            base=radial*math.prod(C[l] for l in ells)*gout*angular_upper/1728
            options=[]
            for slot,key in [(i,'basis1'),(j,'basis2')]:
                ell=ells[slot]
                options.append([(0,F(1))] if int(row[key])==0 else [(0,UH[ell]*(39+9*ell*(ell+1))/4),(1,9*UH[ell])])
            for (di,ci),(dj,cj) in itertools.product(*options):
                powers=[0,0,0];powers[i]=int(row['parent1_order'])+1+di
                powers[j]=int(row['parent2_order'])+1+dj;powers[k]=2-int(row['primitive'])
                if min(powers)<0 or max(map(int,[row['horizon1'],row['horizon2'],row['primitive']]))>1:raise ArithmeticError('unsupported physical primitive/filter')
                key=tuple(powers);result[key]=result.get(key,F(0))+base*ci*cj
        lineage.append(dict(angles=angles,slots=[i,j,k],source_csv_sha256=digest,
            source_certificate_sha256=hashlib.sha256((directory/'certificate.json').read_bytes()).hexdigest(),
            angular_modulus_square_times_pi=str(alpha2),angular_modulus_rational_upper=str(angular_upper)))
    if max(map(sum,result))>11:raise ArithmeticError('more input derivative orders required')
    return result,lineage


def bound_case(ells,ms,carrier_strings,width,old,fd,ds,polynomial_override=None,inner_union=None):
    centers=list(map(F,carrier_strings));delta=width*sum(centers);step=arb.pi()/8;H=step/2
    M=[r['strict_integer_bound'] for r in ds['bounds']]
    nearest=int((old.ball(delta)/step+arb(1)/2).floor().unique_fmpz())
    if not abs(old.ball(delta)-nearest*step)<H:raise ArithmeticError('Fourier shift cell not certified')
    B=[old.quantize_upper(arb(r['Fourier_modulus_ball_upper']),128) for r in fd['records']]
    J=(len(B)-3-abs(nearest))//2
    while int(((arb(J)+arb(1)/2)*step).lower().floor().unique_fmpz())<=6*abs(delta):J+=32
    need=2*J+abs(nearest)+2
    old_length=len(B)
    for index in range(len(B),need):
        lo=(arb(index)-arb(1)/2)*step
        envelope=min(arb(v)/lo**k for k,v in enumerate(M))
        B.append(old.quantize_upper(envelope,128))
    indices=list(range(-J,J+1));qindices=list(range(-2*J,2*J+1));Qbits=40
    f1=[B[abs(j)] for j in indices]
    f3=[max(B[abs(q+nearest+d)] for d in [-1,0,1]) for q in qindices]
    freq=[[old.quantize_upper(abs(old.ball(centers[s])+j*step/width)+H/width,Qbits) for j in indices] for s in [0,1]]
    freq.append([old.quantize_upper(abs(-old.ball(centers[0])-old.ball(centers[1])-q*step/width)+step/width,Qbits) for q in qindices])
    powers=[[[v**n for v in values] for n in range(12)] for values in freq]
    A=[[b*v for b,v in zip(f1,powers[0][n])] for n in range(12)]
    C=[[b*v for b,v in zip(f1,powers[1][n])] for n in range(12)]
    D=[[b*v for b,v in zip(f3,powers[2][n])] for n in range(12)]
    if inner_union is not None:
        core=[abs(j*step)+H<=inner_union for j in indices]
        safe=[[abs(old.ball(centers[s])+j*step/width)-H/width>arb(1)/100 for j in indices] for s in [0,1]]
        safe3=[abs(-old.ball(centers[0])-old.ball(centers[1])-q*step/width)-step/width>arb(1)/100 for q in qindices]
        core3=[abs(q*step+old.ball(delta))+step<=inner_union for q in qindices]
        Ac=[[v if yes and ss else 0 for v,yes,ss in zip(row,core,safe[0])] for row in A]
        Cc=[[v if yes and ss else 0 for v,yes,ss in zip(row,core,safe[1])] for row in C]
        Ae=[[v if not yes and ss else 0 for v,yes,ss in zip(row,core,safe[0])] for row in A]
        Ce=[[v if not yes and ss else 0 for v,yes,ss in zip(row,core,safe[1])] for row in C]
        covered_cache={}
    P,lineage=polynomial(ells,ms) if polynomial_override is None else (polynomial_override,[])
    sums={};total=F(0)
    for (p,q,r),coefficient in sorted(P.items()):
        if (p,q) not in sums:sums[p,q]=list(fmpz_poly(A[p])*fmpz_poly(C[q]))
        value=int(sum(x*y for x,y in zip(sums[p,q],D[r])))
        if inner_union is not None:
            if (p,q) not in covered_cache:
                cc=list(fmpz_poly(Ac[p])*fmpz_poly(Cc[q]))
                extra=list(fmpz_poly(Ae[p])*fmpz_poly(Cc[q])+fmpz_poly(Ac[p])*fmpz_poly(Ce[q]))
                covered_cache[p,q]=(cc,extra)
            cc,extra=covered_cache[p,q]
            covered=int(sum(x*y for x,y,s in zip(cc,D[r],safe3) if s))
            covered+=int(sum(x*y for x,y,s,c in zip(extra,D[r],safe3,core3) if s and c))
            value-=covered
            if value<0:raise ArithmeticError('overlapping or invalid inner-core coverage')
        total+=coefficient*F(value,2**(384+Qbits*(p+q+r)))
    chi=F(width)
    for ell,omega in zip(ells,carrier_strings):chi*=upper_rational(normalization_interval(omega,width))/old.GLOW[ell]
    T=int(((arb(J)+arb(1)/2)*step).lower().floor().unique_fmpz())
    far,choices=far_bound(P,centers,width,chi,M,T)
    finite=old.ball(chi*total)*step**2;complete=(finite+old.ball(far)).upper()
    return dict(ells=ells,magnetic=ms,exact_decimal_carriers=carrier_strings,width=width,
        Gamma_complex_phase_modulus_bound=str(complete),finite_box_bound=str(finite.upper()),far_bound=str(old.ball(far).upper()),
        source_lineage=lineage,monomials=len(P),degree=max(map(sum,P)),dimensionless_mismatch=str(delta),
        nearest_Fourier_shift=nearest,finite_box_index=J,far_start=T,far_choices=choices,
        original_Fourier_cells=old_length,extended_cells=len(B)-old_length,
        inner_union=inner_union,soft_exclusion='All three physical frequencies must exceed1/100 on each subtracted cell; all other cells remain charged',
        extension='Certified derivative L1 envelopes min_k M_k/|tau|^k; entire cells, upward quantization. No missing far Fourier cells assigned zero.',
        input_arithmetic_scope='Exact registered decimal carrier/continuum normalization. Any native floating input comparison requires its separate rounding bound.')


def build(directory):
    started=time.monotonic();ctx.prec=256;load_registration(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02')
    directory=Path(directory);directory.mkdir(parents=True,exist_ok=False)
    payload=Path(__file__).read_bytes();(directory/'executed_source.py').write_bytes(payload)
    path=ROOT/'data/raw/p4/input_fourier_envelope/spectral_complement_bound.py'
    spec=importlib.util.spec_from_file_location('_approved_cross_bound',path);old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
    fpath=ROOT/'data/raw/p4/input_fourier_envelope/fourier_attempt2/fourier.json'
    dpath=ROOT/'data/raw/p4/input_fourier_envelope/attempt3/derivatives.json'
    baseline=json.loads((ROOT/'reports/phase_05/approved_baseline_sha256.json').read_text())['files']
    for p in [path,fpath,dpath]:
        if hashlib.sha256(p.read_bytes()).hexdigest()!=baseline[str(p.relative_to(ROOT))]:raise ValueError('approved Fourier evidence changed')
    fd=json.loads(fpath.read_text());ds=json.loads(dpath.read_text())
    if fd['derivatives_sha256']!=hashlib.sha256(dpath.read_bytes()).hexdigest():raise ValueError('input envelope dependency changed')
    cases=[]
    for carrier in ['0.15','0.35']:
        row=bound_case([2,4,4],[2,-4,2],[carrier,'-0.50','0.64'],96,old,fd,ds);cases.append(row)
        print(json.dumps(dict(carriers=row['exact_decimal_carriers'],bound=row['Gamma_complex_phase_modulus_bound'])),flush=True)
    row=bound_case([4,4,4],[-4,2,2],['-0.50','0.64','0.64'],96,old,fd,ds);cases.append(row)
    from p3_v9_overlap import parse_acb_ball
    bounds=[arb(r['Gamma_complex_phase_modulus_bound']) for r in cases]
    f12=(bounds[0]+bounds[1])/2;f122=bounds[2]/4
    result=dict(status='RIGOROUS_CROSS_COEFFICIENT_MODULUS_BOUNDS_UNDER_ORIGINAL_PHYSICAL_HYPOTHESES',
        cases=cases,f12_modulus_upper=str(f12.upper()),f122_modulus_upper=str(f122.upper()),
        coefficient_scope='Zero-centered enclosures, not exact zero responses. f12=(G_case1+G_case2)/2; f122=G_repeat/4 from actual signed inventory multiplicities.',
        physical_scope='Fixed complete Einstein source, original H1/past-data/physical-news hypotheses, same real-frequency linear bounds17/29. No inverse-class norm prior or constraint relaxation.',
        all_four_D2_coefficients_completed=False,implementation_sha256=hashlib.sha256(payload).hexdigest(),
        dependency_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [path,fpath,dpath,ROOT/'src/p5_compact_complement.py',ROOT/'src/p5_input_bounds.py']},elapsed_seconds=time.monotonic()-started)
    with (directory/'certificate.json').open('x') as f:json.dump(result,f,indent=2);f.write('\n')
    print(json.dumps({k:result[k] for k in ['f12_modulus_upper','f122_modulus_upper','elapsed_seconds']}),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--outdir',type=Path,required=True);a=p.parse_args();build(a.outdir)
