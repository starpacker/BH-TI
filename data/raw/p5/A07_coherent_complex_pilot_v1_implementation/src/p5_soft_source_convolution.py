"""Complete physical source/parent constants for the proved soft news bound.

Positive exact Fourier sums and unbounded tails. No inverse-response prior,
missing source rows, parent-frequency cutoff, or numerical zero assumption.
"""
import argparse,csv,hashlib,itertools,json,math,time
from fractions import Fraction as F
from pathlib import Path
import sympy as sp
from flint import arb,ctx,fmpq
from p5_campaign import ROOT
from p5_compact_complement import old,upper_rational
from p5_input_bounds import normalization_interval
from p5_soft_output_bound import verify_constants,logarithmic_square_moment
from p3_v9_source import angular_symbols,PINNED_SHA256


def ball(x):
    x=F(x);return arb(fmpq(x.numerator,x.denominator))

def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text())


def shift_cover(c1,c2,width,delta):
    step=arb.pi()/8;t=-width*ball(F(c1)+F(c2))
    nearest=int((t/step+arb(1)/2).floor().unique_fmpz())
    if not abs(t-nearest*step)<step/2:raise ArithmeticError('input closure-shift cell unresolved')
    band=int((width*ball(delta)/step).ceil().unique_fmpz())+2
    if not abs(t-nearest*step).upper()+width*ball(delta)+step/2<(band+arb(1)/2)*step:raise ArithmeticError('second spectrum not covered')
    return nearest,band


def source_polynomials(ells,ms):
    directory=ROOT/f"data/raw/p5/D2_cross_sources/{''.join(map(str,ells))}/attempt1"
    certificate=read(directory/'certificate.json');path=directory/'complete_time_source_KS.csv'
    if certificate['angles']!=ells or certificate['source_sha256']!=PINNED_SHA256 or not certificate['same_forward_majorant_prerequisites_met'] or digest(path)!=certificate['source_csv_sha256']:raise ValueError('complete source inventory not certified')
    with path.open() as h:
        if not next(h).strip().endswith(PINNED_SHA256):raise ValueError('unpublished source')
        rows=list(csv.DictReader(h))
    P={0:{},1:{}};UH={2:F(27,28),4:F(121,28)}
    for row in rows:
        ns=list(map(F,row['numerator'].split(';')));ds=list(map(F,row['denominator'].split(';')));e=len(ds)-len(ns)-2
        if e<0 or ds[0]<=0 or any(x<0 for x in ds):raise ValueError('global radial coefficient bound unavailable')
        A=sum((abs(n)*F(2)**(-e-h)/ds[0] for h,n in enumerate(ns)),F(0));v=int(row['primitive'])
        if v not in (0,1) or max(int(row['horizon1']),int(row['horizon2']))>1:raise ValueError('unproved primitive/filter')
        options=[]
        for ell,key in zip(ells[:2],['basis1','basis2']):
            L=ell*(ell+1)
            options.append([(0,F(1))] if int(row[key])==0 else [(0,UH[ell]*F(39+9*L,4)),(1,9*UH[ell])])
        for (di,ci),(dj,cj) in itertools.product(*options):
            a=int(row['parent1_order'])+1+di;b=int(row['parent2_order'])+1+dj
            if min(a,b)<0:raise ValueError('parent primitive not absorbed in actual chi')
            P[v][a,b]=P[v].get((a,b),F(0))+A*ci*cj
    angular,js=angular_symbols(*ells,ms[0],ms[1]);alpha2=sp.simplify(angular**2*js[0]**2*sp.Rational(math.prod(2*l+1 for l in ells),4))
    if not alpha2.is_Rational or not alpha2>0:raise ValueError('requires nonzero proved angular coefficient')
    alpha=(arb(int(alpha2.p))/int(alpha2.q)/arb.pi()).sqrt().upper()
    return P,dict(complete_source_rows=len(rows),source_csv_sha256=digest(path),source_certificate_sha256=digest(directory/'certificate.json'),source_sha256=PINNED_SHA256,angular_modulus_upper=alpha.str(100,more=True))


def far_parent_moment(degree,c1,delta,width,M,T):
    a=abs(F(c1))+F(delta);T=F(T);choices=[]
    for p in range(13):
        for q in range(13):
            if p+q<=degree+1:continue
            value=F(2,width)*M[p]*M[q]*2**q*sum((F(math.comb(degree,h))*a**(degree-h)*F(1,width)**h*T**(h+1-p-q)/(p+q-h-1) for h in range(degree+1)),F(0))
            choices.append((value,p,q))
    value,p,q=min(choices)
    return value,dict(degree=degree,p=p,q=q)


def certify(c1,c2,ells,ms,delta,outdir):
    ctx.prec=384;start=time.monotonic();c1,c2,delta=map(F,[c1,c2,delta]);width=96;outdir=Path(outdir);outdir.mkdir(parents=True,exist_ok=False)
    if not 0<delta<=F(1,64):raise ValueError('original soft-lemma domain required')
    verify_constants();P,lineage=source_polynomials(ells,ms);nearest,band=shift_cover(c1,c2,width,delta)
    fdpath=ROOT/'data/raw/p4/input_fourier_envelope/fourier_attempt2/fourier.json';dpath=ROOT/'data/raw/p4/input_fourier_envelope/attempt3/derivatives.json';fd=read(fdpath);ds=read(dpath)
    baseline=read(ROOT/'reports/phase_05/approved_baseline_sha256.json')['files']
    for p in [fdpath,dpath]:
        if digest(p)!=baseline[str(p.relative_to(ROOT))]:raise ValueError('approved Fourier envelope changed')
    B=[old.quantize_upper(arb(r['Fourier_modulus_ball_upper']),128) for r in fd['records']];J=651;T=255;step=arb.pi()/8;half=step/2
    if J+abs(nearest)+band>=len(B) or not (J+arb(1)/2)*step>T or not T>2*width*(abs(ball(c1+c2))+ball(delta)):raise ValueError('finite/far coverage not proved')
    moments={key:F(0) for poly in P.values() for key in poly}
    for index in range(-J,J+1):
        fprod=F(B[abs(index)]*max(B[abs(nearest-index+d) ] for d in range(-band,band+1)),2**256)
        center=ball(c1)+index*step/width
        Q1=F(old.quantize_upper(abs(center)+half/width,40),2**40)
        Q2=F(old.quantize_upper(abs(center)+half/width+ball(delta),40),2**40)
        for a,b in moments:moments[a,b]+=fprod*Q1**a*Q2**b
    M=[int(r['strict_integer_bound']) for r in ds['bounds']];tails={};choices=[]
    for degree in {a+b for a,b in moments}:
        tails[degree],choice=far_parent_moment(degree,c1,delta,width,M,T);choices.append(choice)
    totals={};finite={};far={}
    for v,poly in P.items():
        finite[v]=(step/width*ball(sum((coefficient*moments[key] for key,coefficient in poly.items()),F(0)))).upper()
        far[v]=ball(sum((coefficient*tails[a+b] for (a,b),coefficient in poly.items()),F(0))).upper();totals[v]=(finite[v]+far[v]).upper()
    gs=[arb(12 if ell==2 else 180).sqrt() for ell in ells]
    pref=gs[2]/(8*arb.pi())*arb(lineage['angular_modulus_upper'])*math.prod(17 if ell==2 else 29 for ell in ells[:2])*normalization_interval(ball(c1),width)*normalization_interval(ball(c2),width)*width**2/(gs[0]*gs[1])
    K={v:(576*pref*totals[v]).upper() for v in [0,1]};soft_M=(K[1]+ball(delta)*K[0]).upper();norm=(soft_M*(2*logarithmic_square_moment(ball(delta))/arb.pi()).sqrt()).upper()
    result=dict(status='RIGOROUS_COMPLETE_SOURCE_SOFT_WAVEFORM_NORM_UPPER_BOUND',parent_carriers=list(map(str,[c1,c2])),width=width,ells=ells,magnetic=ms,soft_radius=str(delta),
        K0=K[0].str(100,more=True),K1=K[1].str(100,more=True),single_B_physical_real_pair_soft_L2_upper=norm.str(100,more=True),finite_parent_source_sums={str(v):finite[v].str(100,more=True) for v in [0,1]},far_parent_source_sums={str(v):far[v].str(100,more=True) for v in [0,1]},
        nearest_shift=nearest,neighbor_band=band,finite_parent_cells=2*J+1,far_start=T,far_choices=choices,source_lineage=lineage,dependency_sha256={str(p.relative_to(ROOT)):digest(p) for p in [fdpath,dpath,ROOT/'src/p5_soft_output_bound.py',ROOT/'theory/phase5/SOFT_OUTPUT_TRANSFER_BOUND.md']},implementation_sha256=digest(__file__),elapsed_seconds=time.monotonic()-start,
        physical_scope='Entire parent-frequency line including both parent soft axes and infinity. Full115-row published source and physical retarded output; the physical soft region is bounded, never discarded. Single B, real signed pair; mixed and phase factors not yet applied.',scientific_gate_awarded=False)
    (outdir/'executed_source.py').write_bytes(Path(__file__).read_bytes());(outdir/'certificate.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:result[k] for k in ['status','K0','K1','single_B_physical_real_pair_soft_L2_upper']},indent=2),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--carriers',nargs=2,required=True);p.add_argument('--ells',nargs=3,type=int,default=[2,4,4]);p.add_argument('--magnetic',nargs=3,type=int,default=[2,-4,2]);p.add_argument('--delta',default='1/64');p.add_argument('--outdir',required=True,type=Path);a=p.parse_args();certify(*a.carriers,a.ells,a.magnetic,a.delta,a.outdir)
