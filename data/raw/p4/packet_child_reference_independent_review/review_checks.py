"""Read-only physical child normalizations and FD/TD comparisons."""
from pathlib import Path
import csv,json,hashlib,math,subprocess,copy,shutil
import numpy as np
from p4_packet_reference_analysis import analyze_fd,compare
root=Path.cwd();out=root/'data/raw/p4/packet_child_reference_independent_review'
def rows(path):
 with Path(path).open() as f:return list(csv.DictReader(f))
def z(r,key):return complex(float(r[key+'_re']),float(r[key+'_im']))
a=lambda l:math.sqrt((l-1)*l*(l+1)*(l+2))/2
records=[]
for tag,case in [('T2','packet_T2_generic'),('T1','packet_T1_cancellation')]:
 for level,n in [('coarse',5),('medium',9),('fine',13)]:
  prefix=root/f'data/raw/p4/packet_fd_children_{tag}_{level}_attempt1';record=analyze_fd(prefix)
  path=f'data/raw/p4/fd_child_grid_{case}_n{n}.csv';grid=rows(root/path)
  assert (root/path).read_bytes()==subprocess.check_output(['git','show','0754b7db5eec85b2959b920600cbdbf63848bb7c:'+path],cwd=root)
  raw=rows(str(prefix)+'_nodes.csv');errors=[];berrors=[];minA=math.inf
  for r,g in zip(raw,grid):
   L,l1,l2=map(int,(g['ell_output'],g['ell1'],g['ell2']));w1,w2,s=map(float,(r['omega1'],r['omega2'],r['output_frequency']))
   ai1,ai2,aio=(z(r,key) for key in ('ain1','ain2','ain_output'));minA=min(minA,abs(ai1),abs(ai2),abs(aio));assert minA>0
   Q=-1j*a(L)/(a(l1)*a(l2))*z(r,'overlap')/(2*s*aio*ai1*ai2)
   B=a(L)/(a(l1)*a(l2))*z(r,'overlap')/(4*math.sqrt(2)*w1*w2*aio*ai1*ai2)
   errors.append(abs(Q-z(r,'Qin'))/abs(z(r,'Qin')));berrors.append(abs(B-z(r,'B'))/abs(z(r,'B')))
  assert max(errors+berrors)<1e-13
  records.append(dict(case=case,profile=level,nodes=len(raw),coefficients=len(record['coefficients']),raw_overlap_Ain_to_Qin_max_relative=max(errors),raw_overlap_Ain_to_B_max_relative=max(berrors),minimum_abs_Ain=minA))
comparisons=[]
for tag in ('T2','T1'):
 stored=json.loads((root/f'data/raw/p4/packet_{tag}_fine_complex_comparison.json').read_text())
 replay=compare(Path(stored['td_prefix']),Path(stored['FD_child_prefix']),Path(stored['FD_cyclic_prefix']));assert replay==stored
 raw=rows(str(root/stored['td_prefix'])+'_wave.csv');u=np.array([float(r['u']) for r in raw]);news=np.array([[z(r,'child_news_'+str(k)) for k in (1,2,3)] for r in raw])
 alternative=[]
 for r in replay['coefficients']:
  value=np.trapezoid(news[:,r['reference_slot']-1]*np.exp(1j*r['output_frequency']*u),x=u)
  alternative.append(abs(value-complex(*r['n2_hat']))/abs(complex(*r['n2_hat'])))
 comparisons.append(dict(case=tag,replay_exactly_matches_saved=True,max_relative_complex_error=max(r['relative_complex_error'] for r in replay['coefficients']),max_absolute_phase_error_rad=max(abs(r['phase_error_rad']) for r in replay['coefficients']),gamma_TD=replay['gamma_TD'],gamma_FD=replay['gamma_FD'],gamma_relative_difference=replay['gamma_relative_difference'],max_alternative_trapezoid_Simpson_relative=max(alternative)))
# Synthetic fixture checks: rejected harmonics/coefficients, and currently unchecked raw diagnostics.
source=root/'data/raw/p4/packet_fd_children_T2_coarse_attempt1';original=rows(str(source)+'_nodes.csv');saved=rows(str(source)+'_coefficients.csv');mutations=[]
for name in ('bad_coefficient','duplicate_coefficient','duplicate_harmonic_node','changed_overlap','zero_Ain1'):
 prefix=out/'fixture'/name/source.name;prefix.parent.mkdir(parents=True,exist_ok=True)
 for suffix in ('_claim.json','_resources.json','_metadata.txt','.log'):shutil.copyfile(str(source)+suffix,str(prefix)+suffix)
 nr=copy.deepcopy(original);cr=copy.deepcopy(saved)
 if name=='bad_coefficient':cr[0]['n2_hat_re']=str(float(cr[0]['n2_hat_re'])+.1)
 elif name=='duplicate_coefficient':cr[1]=copy.deepcopy(cr[0])
 elif name=='duplicate_harmonic_node':nr[1]=copy.deepcopy(nr[0])
 elif name=='changed_overlap':nr[0]['overlap_re']=str(float(nr[0]['overlap_re'])+100)
 else:nr[0]['ain1_re']='0';nr[0]['ain1_im']='0'
 for suffix,rr in [('_nodes.csv',nr),('_coefficients.csv',cr)]:
  with Path(str(prefix)+suffix).open('w') as f:w=csv.DictWriter(f,fieldnames=list(rr[0]),lineterminator='\n');w.writeheader();w.writerows(rr)
 try:analyze_fd(prefix)
 except ValueError as exc:mutations.append(dict(fixture=name,accepted=False,reason=str(exc)))
 else:mutations.append(dict(fixture=name,accepted=True))
assert not any(r['accepted'] for r in mutations[:3]) and all(r['accepted'] for r in mutations[3:])
result=dict(status='PHYSICAL_CHILD_NORMALIZATION_AND_FINE_COMPARISON_REPLAY_PASS',completed_child_runs=records,fine_comparisons=comparisons,synthetic_admission_checks=mutations,scope='Nine sampled child coefficients per packet, not a full time-waveform reconstruction, uniform spectrum or physical gate')
(out/'checks.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
files=['src/jl/p4_packet_fd_run.jl','src/p4_packet_fd_jobs.py','src/p4_packet_reference_analysis.py','src/p4_packet_frequency_grid.py','tests/test_p4_packet_reference_analysis.py']
(out/'reviewed_inputs.json').write_text(json.dumps({p:hashlib.sha256((root/p).read_bytes()).hexdigest() for p in files},indent=2)+'\n')
