"""Independent exact forward-envelope and bounded-grid checks; no physical production."""
from pathlib import Path
import re,csv,json,hashlib,subprocess,shutil,copy,math
import sympy as s
import numpy as np
from p4_packet_frequency_grid import bounded_grid,packets
from p4_packet_reference_analysis import analyze_fd
from p4_packet_fd_jobs import BOUNDED_PROFILE
root=Path.cwd();out=root/'data/raw/p4/bounded_envelope_independent_review'
r,l,y=s.symbols('r l y',positive=True);source=(root/'external/BlackHoleNonlinearities.jl/jl/HomogeneousSolutions.jl').read_text()
body=source.split('function VZ(r,l)',1)[1].split('\nend',1)[0]
num=s.sympify(re.search(r'numerator = @\. (.+)',body)[1],locals={'r':r,'l':l});den=s.sympify(re.search(r'denominator = @\. (.+)',body)[1],locals={'r':r,'l':l});Vliteral=num/den
potential=[]
for ell,C in [(2,17),(4,29)]:
 L=ell*(ell+1);lam=s.Rational((ell-1)*(ell+2),2);f=1-2/r
 U=2*lam**2*(2*lam+3)/(3*(lam*r+3)**2)+2*lam/(3*r*r)+2/r**3;V=s.cancel(f*U)
 assert s.cancel(V-Vliteral.subs(l,ell))==0
 for expression in (L/r**2-U,U-L/(2*r**2),-s.diff(U,r),3*U/r+s.diff(U,r)):
  n,d=s.fraction(s.cancel(expression));nc=s.Poly(n.subs(r,y+2),y).all_coeffs();dc=s.Poly(d.subs(r,y+2),y).all_coeffs();assert min(nc+dc)>=0 and nc[-1]>0 and dc[-1]>0
 n,d=s.fraction(s.cancel(s.diff(V,r)));poly=s.Poly(n.subs(r,y+2),y)
 assert poly.count_roots(0,s.oo)==1 and s.degree(s.gcd(poly,poly.diff()))==0
 assert n.subs(r,3)>0 and n.subs(r,4)<0
 assert (C-3)**2>32*L and C>3
 UH=U.subs(r,2);near=UH*(39+9*L)/4;far=s.Rational(3,2)*L+6*UH;assert near>far
 potential.append(dict(ell=ell,literal_published_potential_identity=True,Sturm_positive_critical_points=1,positive_critical_point_simple=True,peak_bracket=[3,4],C=C,UH=str(UH),near_zeta_constant=str(near)))
# Energy identity with independent real/imaginary components.
a,b,ax,bx,V,Vx,k=s.symbols('a b ax bx V Vx k',real=True)
E=ax**2+bx**2+(k*k-V)*(a*a+b*b)
Ex=s.diff(E,a)*ax+s.diff(E,b)*bx+s.diff(E,ax)*(V-k*k)*a+s.diff(E,bx)*(V-k*k)*b+s.diff(E,V)*Vx
assert s.expand(Ex+Vx*(a*a+b*b))==0
assert s.expand(2*(ax*ax+bx*bx)+2*(V-k*k)*(a*a+b*b)-2*(ax*ax+bx*bx+(V-k*k)*(a*a+b*b)))==0
# Exact KS derivative/Volterra cancellation and constants.
Y,rho,z,omega,UH,Phi,I=s.symbols('Y rho z omega UH Phi I',positive=True)
# 2x(r)-r differences give r-rho+4log((r-2)/(rho-2)).
phase=lambda rr:rr+4*s.log((rr-2)/2)
assert s.simplify(s.diff(phase(r),r)-(1+4/(r-2)))==0
Areg=(r/Y)*(UH*Phi*Y/(1-4*s.I*omega)+I)
zeta=(Areg-2*UH*Phi/(1-4*s.I*omega))/(Y/r)
assert s.cancel((zeta-r*UH*Phi/(1-4*s.I*omega)-r*r*I/(Y*Y)).subs(Y,r-2))==0
L=s.symbols('L',positive=True)
assert s.expand(3+ s.Rational(9,2)*(s.Rational(3,2)+L/2+2*omega)-(39+9*L)/4-9*omega)==0
# Exact original certificate replay, without altering original output.
old=json.loads((root/'data/raw/p4/real_frequency_envelope/attempt1/certificate.json').read_text());fresh=json.loads((out/'envelope_replay/certificate.json').read_text());assert old==fresh
# All six frozen bounded input grids, exact coordinates and measures.
with (root/BOUNDED_PROFILE).open() as f:profiles={r['label']:r for r in csv.DictReader(f)}
assert (root/BOUNDED_PROFILE).read_bytes()==subprocess.check_output(['git','show','1037d0c1bcc194c3943028ad7fe0d229c07d480e:'+BOUNDED_PROFILE],cwd=root)
grids=[]
for case in ('packet_T2_generic','packet_T1_cancellation'):
 p=packets(case)
 for label,profile in profiles.items():
  n=int(profile['order']);half=float(profile['half_width']);name=f'data/raw/p4/fd_bounded_grid_{case}_n{n}.csv';path=root/name
  assert path.read_bytes()==subprocess.check_output(['git','show','1037d0c1bcc194c3943028ad7fe0d229c07d480e:'+name],cwd=root)
  with path.open() as f:saved=list(csv.DictReader(f))
  made=bounded_grid(case,label);assert len(saved)==len(made)==n*n
  for original,actual in zip(saved,made):
   for key,value in actual.items():assert original[key]==value if isinstance(value,str) else float(original[key])==value
  x,w=np.polynomial.legendre.leggauss(n);assert abs((half*sum(w))**2-(2*half)**2)<1e-15
  # Closed rectangular domains exclude all three exact soft lines for these fixed cases.
  assert p[0].omega-half>0 and p[1].omega-half>0 and p[0].omega+p[1].omega-2*half>0
  grids.append(dict(case=case,label=label,nodes=n*n,input_order=int(profile['input_order']),half_width=half,sigma_half_width=64*half,radial_method=profile['radial_method']))
# Admit only terminal0 resources observed at this snapshot.
terminal=[];pending=[]
for tag in ('T2','T1'):
 for label in profiles:
  prefix=root/f'data/raw/p4/packet_fd_bounded_{tag}_{label}_attempt1';p=Path(str(prefix)+'_resources.json')
  if not p.exists():pending.append(prefix.name);continue
  res=json.loads(p.read_text())
  if res.get('returncode')!=0:pending.append(dict(prefix=prefix.name,returncode=res.get('returncode')));continue
  terminal.append(analyze_fd(prefix))
# Legacy Hermite and child operations remain admitted after the new selector.
legacy=[analyze_fd(root/'data/raw/p4/packet_fd_T2_coarse_attempt2'),analyze_fd(root/'data/raw/p4/packet_fd_children_T2_coarse_attempt1')]
# Portable replay of a completed coarse candidate, with obsolete archive path prefixes.
prefix=root/'data/raw/p4/packet_fd_bounded_T2_band_coarse_attempt1';copy_prefix=out/'portable_copy'/prefix.name;copy_prefix.parent.mkdir(parents=True,exist_ok=True)
for suffix in ('_nodes.csv','_metadata.txt','.log'):shutil.copyfile(str(prefix)+suffix,str(copy_prefix)+suffix)
for suffix in ('_claim.json','_resources.json'):
 record=json.loads(Path(str(prefix)+suffix).read_text())
 record['archived_inputs']={name:'/obsolete/check-out/data/raw/p4/packet_fd_source_versions/'+Path(path).name for name,path in record['archived_inputs'].items()}
 Path(str(copy_prefix)+suffix).write_text(json.dumps(record,indent=2)+'\n')
relocated=analyze_fd(copy_prefix);assert relocated['gamma3']==analyze_fd(prefix)['gamma3']
result=dict(status='SCOPED_BOUNDED_AND_FORWARD_ENVELOPE_REVIEW_CHECKS_PASS',exact_potential=potential,energy_identity=True,near_horizon_cancellation_identity=True,certificate_replay_exactly_matches=True,bounded_grids=grids,terminal_bounded=terminal,pending_or_failed_not_admitted=pending,backward_operations=[a['scope'] for a in legacy],obsolete_archive_path_rebased_authenticated=True,scope='Homogeneous real-frequency forward envelope and finite rectangle quadrature only; no complete spectral or inverse-class norm bound')
(out/'checks.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k!='terminal_bounded'},indent=2));print('terminal_Gamma',[(x['case'],x['profile'],x['gamma3']) for x in terminal])
files=['src/p4_packet_frequency_grid.py','src/p4_packet_fd_jobs.py','src/jl/p4_packet_fd_run.jl','src/p4_packet_reference_analysis.py',BOUNDED_PROFILE,'theory/phase4/BOUNDED_PACKET_REFERENCE.md','theory/phase4/REAL_FREQUENCY_RADIAL_ENVELOPE.md','data/raw/p4/real_frequency_envelope/reproduce.py']
(out/'reviewed_inputs.json').write_text(json.dumps({p:hashlib.sha256((root/p).read_bytes()).hexdigest() for p in files},indent=2)+'\n')
