"""Independent exact input/source/index/normalization checks; reviewer-owned output only."""
from pathlib import Path
from fractions import Fraction as F
import json,csv,hashlib,subprocess,importlib.util,sys,math,random
import sympy as s
from flint import arb,arb_series,ctx
ROOT=Path.cwd();OUT=ROOT/'data/raw/p4/input_envelope_independent_review';DIR=ROOT/'data/raw/p4/input_fourier_envelope';ctx.prec=192
# Fresh complete reproducibility checks, including the expected timing-only child difference.
pairs=[('attempt3/derivatives.json','derivative_replay/derivatives.json'),('fourier_attempt2/fourier.json','fourier_replay/fourier.json'),('complement_attempt1/spectral_complement.json','gamma_replay/spectral_complement.json'),('child_complement_attempt1/child_complement.json','child_replay/child_complement.json')]
replays=[]
for old,new in pairs:
 a=json.loads((DIR/old).read_text());b=json.loads((OUT/new).read_text())
 a.pop('elapsed',None);b.pop('elapsed',None);assert a==b
 replays.append(dict(original=old,review=new,exact_non_timing_JSON_match=True))
ds=json.loads((DIR/'attempt3/derivatives.json').read_text());fd=json.loads((DIR/'fourier_attempt2/fourier.json').read_text());M=[x['strict_integer_bound'] for x in ds['bounds']]
assert M==[4,4,4,8,16,32,128,512,16384,2097152,268435456,68719476736,17592186044416]
assert fd['derivatives_sha256']==hashlib.sha256((DIR/'attempt3/derivatives.json').read_bytes()).hexdigest()
# Explicit cap guard and outward uncertain-radius constructor behavior.
ctx.cap=10;low=arb_series([1,1],prec=21).exp();assert low.prec<21
ctx.cap=21;high=arb_series([1,1],prec=21).exp();assert high.prec>=21 and not high[20].contains(0)
radius=arb('1 +/- 0.1');assert arb(0,radius).contains(arb('1.1'))
# Independent symbolic endpoint recurrence, Gaussian Hermite moment normalization and physical constants.
y=s.Symbol('y');P=s.Integer(1)
for j in range(13):
 assert s.degree(P,y)<=2*j and 1024>2*j
 if j<12:P=s.expand(y*y*(P-s.diff(P,y)))
assert sum(F(4)**j/F(math.factorial(j)) for j in range(5))>32
from p4_time_source import angular_symbols
for angle,ms in [((2,2,4),(2,2)),((2,4,2),(2,-4)),((4,2,2),(-4,2))]:
 kk,js=angular_symbols(*angle,*ms);l1,l2,L=angle
 alpha=kk*js[0]*s.sqrt(s.Rational((2*L+1)*(2*l1+1)*(2*l2+1),4)/s.pi)
 assert s.simplify(alpha**2-5/(14*s.pi))==0
assert 17*17*29==8381
pi,g=s.symbols('pi g',positive=True)
assert s.simplify((1/(8*pi))*(g*g/2)*(1/(2*pi))**2-g*g/(64*pi**3))==0
assert s.simplify((g/2)/(2*pi)-g/(4*pi))==0
# Authentic approved exact source files and physical packet constants, missing from some author deps.
index=list(csv.DictReader((ROOT/'data/raw/p4/complete_time_source_index.csv').open()));trusted={}
for row in index:
 if row['domain']!='KS':continue
 name=row['file'];data=(ROOT/name).read_bytes();assert hashlib.sha256(data).hexdigest()==row['sha256']
 assert data==subprocess.check_output(['git','show','2e49f69485bca4075fdcbbb7839217b8269ba8cc:'+name],cwd=ROOT)
 trusted[name]=hashlib.sha256(data).hexdigest()
parameter='data/processed/p4/packet_input_parameters.csv';assert (ROOT/parameter).read_bytes()==subprocess.check_output(['git','show','2e49f69485bca4075fdcbbb7839217b8269ba8cc:'+parameter],cwd=ROOT)
# Import author sum kernels without executing their main functions.
sys.path.insert(0,str(DIR));import spectral_complement_bound as spec;import child_spectral_complement_bound as child
poly={};ells=(2,2,4);UH=(F(27,28),F(27,28),F(121,28));Ls=(6,6,20)
for i,j,k,angle in [(0,1,2,'224'),(1,2,0,'242'),(2,0,1,'422')]:
 with (ROOT/f'data/raw/p4/complete_time_source_KS_{angle}.csv').open() as stream:
  header=next(stream).strip();rows=list(csv.DictReader(stream))
 assert header.split(',')[1]=='KS' and header.endswith(spec.ROOT.joinpath('external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl').is_file() and 'f3e87b816478b8a540a6caf3668fb827cd205917623ff62be4f462c409045327')
 assert len(rows)==115
 for row in rows:
  nums=list(map(F,row['numerator'].split(';')));dens=list(map(F,row['denominator'].split(';')));e=len(dens)-len(nums)-2
  assert e>=0 and dens[0]>0 and min(dens)>=0
  Ac=sum((abs(n)/dens[0]*F(1,(e+h+1)*2**(e+h+1)) for h,n in enumerate(nums)),F(0))
  terms=[{0:F(1)} if int(row['basis'+str(t)])==0 else {0:UH[slot]*F(39+9*Ls[slot],4),1:9*UH[slot]} for t,slot in [(1,i),(2,j)]]
  for di,ci in terms[0].items():
   for dj,cj in terms[1].items():
    powers=[0,0,0];powers[i]=int(row['parent1_order'])+1+di;powers[j]=int(row['parent2_order'])+1+dj;powers[k]=2-int(row['primitive'])
    assert min(powers)>=0
    key=tuple(powers);poly[key]=poly.get(key,F(0))+Ac*F(8381*(12 if k<2 else 180),5120)*ci*cj
computed,_=spec.polynomial();assert poly==computed and len(poly)==146 and max(map(sum,poly))==11
# Independently asymmetric exact convolution and central subtraction, not just a constant kernel.
random.seed(731)
for J in (1,2,4):
 A=[random.randint(1,9) for _ in range(2*J+1)];B=[random.randint(1,9) for _ in A];C=[random.randint(1,9) for _ in range(4*J+1)]
 direct=sum(A[i+J]*B[j+J]*C[i+j+2*J] for i in range(-J,J+1) for j in range(-J,J+1))
 assert spec.weighted_convolution(A,B,C)==direct
 b=J-1;core=spec.weighted_convolution(A[J-b:J+b+1],B[J-b:J+b+1],C[2*J-2*b:2*J+2*b+1])
 outside=sum(A[i+J]*B[j+J]*C[i+j+2*J] for i in range(-J,J+1) for j in range(-J,J+1) if abs(i)>b or abs(j)>b)
 assert direct-core==outside
# Native closure offsets and all fixed nonsoft child targets/shift coverage.
params=list(csv.DictReader((ROOT/parameter).open()));shift_checks=[];delta=arb.pi()/8;H=delta/2
for case in ('packet_T2_generic','packet_T1_cancellation'):
 rr=sorted([r for r in params if r['case']==case],key=lambda r:int(r['slot']));ws=[F(float(r['omega'])) for r in rr]
 assert spec.ball(64*abs(sum(ws)))<H
 for r in rr:
  ell=int(r['ell']);exact=12 if ell==2 else 180
  assert spec.GLOW[ell]**2<exact<child.GUP[ell]**2 and spec.GLOW[ell]<F(float(r['g']))<child.GUP[ell]
 frozen=list(csv.DictReader((ROOT/f'data/raw/p4/fd_child_grid_{case}_n13.csv').open()))
 targets={(int(r['reference_slot']),F(float(r['offset']))):F(float(r['output_frequency'])) for r in frozen}
 for k,(i,j) in enumerate([(1,2),(2,0),(0,1)]):
  for offset in (-1/64,0,1/64):
   output=F(float(-float(ws[k])+offset));assert output==targets[k+1,F(offset)] and output!=0
   t=64*(output-ws[i]-ws[j]);nearest=round(float(spec.ball(t)/delta));assert abs(spec.ball(t)-nearest*delta)<H
   assert H+abs(spec.ball(t)-nearest*delta)<3*H
   shift_checks.append(dict(case=case,slot=k+1,first_parent=i+1,second_parent=j+1,output_frequency=float(output),shift=nearest))
# Existing independent numerical values: verify current coefficient balls actually contain them.
probe=json.loads((DIR/'independent_input_probe.json').read_text());contained=[]
for r in probe['records']:
 b=arb(fd['records'][r['index']]['coefficient_balls'][0]);value=arb(r['value_at90']);assert b.contains(value)
 contained.append(r['index'])
# Complete external review binding, including the dependencies omitted in author certificates.
files=['theory/phase4/COMPACT_INPUT_FOURIER_ENVELOPE.md','theory/phase4/STATIONARY_PACKET_MAJORANT.md',parameter,'data/raw/p4/complete_time_source_index.csv']+[str((DIR/name).relative_to(ROOT)) for name in ['derivative_bounds.py','fourier_envelope.py','spectral_complement_bound.py','child_spectral_complement_bound.py','attempt3/derivatives.json','fourier_attempt2/fourier.json','complement_attempt1/spectral_complement.json','child_complement_attempt1/child_complement.json']]+list(trusted)
bindings={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in files};(OUT/'reviewed_inputs.json').write_text(json.dumps(bindings,indent=2)+'\n')
result=dict(status='SCOPED_INPUT_ENVELOPE_AND_COMPLETE_SOURCE_COMPLEMENT_CHECKS_PASS',exact_replays=replays,cap10_fails_required_precision=True,cap21_preserves_derivative20=True,Arb_uncertain_radius_is_outward=True,source_polynomial_independently_matches=True,source_terms=345,positive_monomials=146,total_degree=11,physical_normalizations='Gamma g²/(64pi³), child g/(4pi)',asymmetric_integer_convolution_and_subtraction=True,child_shifts=shift_checks,independent_numerical_center_probes_contained=contained,approved_source_and_parameter_bytes_match=True,scope='Conditional actual-GR fixed-input spectral complements only; core numerical/TD errors and inverse norms separate')
(OUT/'checks.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
