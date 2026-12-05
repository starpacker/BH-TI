"""Independent cached-source, geometry, residue/error arithmetic; read-only physical inputs."""
from pathlib import Path
import csv,json,hashlib,math
import mpmath as mp
from flint import ctx
from p3_v9_overlap import parse_acb_ball
import p4_residue_error_ledger as L
ROOT=L.ROOT;OUT=ROOT/'data/raw/p4/residue_error_ledger_independent_review';mp.mp.dps=130;ctx.prec=512
z=lambda pair:mp.mpc(*pair)
labels={'coarse':16,'medium':32,'fine':64,'boundary':64,'regulator':1,'rescaling':1,'exchange':1}
config=list(csv.DictReader((ROOT/'configs/p4_q4_binary.csv').open()));center=mp.mpc(*(mp.mpf(int(list(r.values())[0]))*2**int(list(r.values())[1]) for r in config));rho=mp.mpf('5e-25');data={};C={}
for label,N in labels.items():
 p=ROOT/f'data/raw/p4/complex_A_{label}_evaluated.json';rec=json.loads(p.read_text());data[label]=rec
 assert len(rec['points'])==N and {int(r['node']) for r in rec['points']}==set(range(N))
 assert rec['target_identity_used_to_build_K'] is False and rec['direct_gravitational_residue_input'] is False
 assert set(rec['input_sha256'])=={f'complex_A_{label}_{suffix}' for suffix in ('channels.csv','tails.csv','metadata.txt')}
 for name,digest in rec['input_sha256'].items():assert hashlib.sha256((ROOT/'data/raw/p4'/name).read_bytes()).hexdigest()==digest
 points={r['node']:r for r in rec['points']};channels={(r['node'],r['cyclic']):r for r in rec['channels']};assert len(channels)==3*N
 C[label]={}
 for node,pnt in points.items():
  s=z(pnt['s']);assert abs(s-(center+rho*mp.exp(2j*mp.pi*node/N)))<mp.mpf('1e-65')
  values=[]
  for k in (1,2,3):
   channel=channels[node,k];assert len(channel['exterior_sectors'])==8
   complete=z(channel['finite_integral'])+sum(z(v) for v in channel['exterior_sectors'].values());assert abs(complete-z(channel['complete_integral']))<mp.mpf('1e-60')*max(1,abs(complete))
   assert abs(z(channel['C'])-z(pnt['C'][k-1]))<mp.mpf('1e-60')*max(1,abs(z(channel['C'])))
   values.append(z(channel['C']))
  assert abs(sum(values)-z(pnt['K']))<mp.mpf('1e-60')*max(1,sum(map(abs,values)));C[label][node]=values
 # Independent raw normalization recovery, without evaluating any source or tail moment.
 raw=list(csv.DictReader((ROOT/f'data/raw/p4/complex_A_{label}_channels.csv').open()))
 for row in raw:
  node,k=int(row['node']),int(row['cyclic']);r=channels[node,k]
  rawz=lambda a:mp.mpc(row[a+'_re'],row[a+'_im'])
  integral=z(r['complete_integral']);Q=mp.mpf(row['atoh_ratio'])*integral/(rawz('D')*rawz('Ain1')*rawz('Ain2'))
  rawC=-rawz('R')*1j*rawz('w')*Q/(2*mp.sqrt(2)*rawz('u')*rawz('v'))
  assert abs(rawC-C[label][node][k-1])<mp.mpf('1e-60')*max(1,abs(rawC))
# Isolated full replay and fixed initial arithmetic produce the saved complete output.
fresh=L.build();saved=json.loads((ROOT/'data/raw/p4/residue_error_ledger/attempt1.json').read_text());assert fresh==saved
(OUT/'replay.json').write_text(json.dumps(fresh,indent=2)+'\n')
mp.mp.dps=130
errors=[{} for _ in range(3)]
for left,right,stride in [('coarse','medium',2),('medium','fine',2),('fine','boundary',1)]:
 for k in range(3):errors[k][left+'_'+right]=max(abs(v[k]-C[right][node*stride][k]) for node,v in C[left].items())
for control in ('regulator','rescaling','exchange'):
 for k in range(3):errors[k][control+'_node0_only']=abs(C[control][0][k]-C['fine'][0][k])
for k in range(3):
 for name,val in errors[k].items():assert mp.almosteq(val,mp.mpf(saved['per_channel_kernel_error_components'][k][name]),rel_eps=mp.mpf('1e-48'))
# Independent discrete contour quadrature using physical displacements, not contour_residue helper.
res=sum(z(p['K'])*(z(p['s'])-center) for p in data['fine']['points'])/64
assert abs(res-z(data['fine']['residue_K']))<mp.mpf('1e-43')
condition=json.loads((ROOT/'data/raw/p4/actual_conditioning.json').read_text());R=parse_acb_ball(condition['R4_minus_q']);mid=lambda v:mp.mpf(str(v.mid()))
# Exact dyadic midpoint via numerator/exponent, independently reconstructed here.
def exact(v):
 a,b=v.mid().man_exp();return mp.mpf(int(a))*mp.power(2,int(b))
R0=mp.mpc(exact(R.real),exact(R.imag));lower=mp.mpf(condition['R_modulus_lower']);dR=exact((R.real.rad()+R.imag.rad()).upper())
res_saved=z(data['fine']['residue_K']);kernel=rho*sum(sum(e.values()) for e in errors)/lower
quad64=rho*sum(z(p['K'])*mp.exp(2j*mp.pi*p['node']/64) for p in data['fine']['points'])/64
quad32=rho*sum(z(p['K'])*mp.exp(2j*mp.pi*j/32) for j,p in enumerate(data['fine']['points'][::2]))/32
uquad=abs(quad64-quad32)/lower;uref=abs(res_saved)*dR/(abs(R0)*lower)
assert mp.almosteq(kernel,mp.mpf(saved['A_error_components']['coupled_source_field_precision_tail_and_boundary']),rel_eps=mp.mpf('1e-48'))
# The extraordinarily small subsampling difference is cancellation-limited; verify its scale, not a fictitious interval enclosure.
assert uquad<mp.mpf('1e-65') and mp.mpf(saved['A_error_components']['fine32_64_discrete_contour'])<mp.mpf('1e-65')
assert mp.almosteq(uref,mp.mpf(saved['A_error_components']['certified_reflection_division']),rel_eps=mp.mpf('1e-48'))
assert mp.almosteq(-res_saved/R0,z(saved['reconstructed_A']),rel_eps=mp.mpf('1e-58'))
# Cauchy propagation bound is saturated by aligned angle-compensated node errors.
for N in (4,16,64):
 eps=mp.mpf('2.3');perturb=[eps*mp.exp(-2j*mp.pi*j/N) for j in range(N)];value=abs(rho*sum(e*mp.exp(2j*mp.pi*j/N) for j,e in enumerate(perturb))/N)
 assert mp.almosteq(value,rho*eps,rel_eps=mp.mpf('1e-120'))
# Independent finite + 8-sector cancellation amplification.
for k,record in enumerate(saved['source_cancellation_diagnostics'],1):
 val=max((abs(z(r['finite_integral']))+sum(abs(z(v)) for v in r['exterior_sectors'].values()))/abs(z(r['complete_integral'])) for r in data['fine']['channels'] if r['cyclic']==k)
 assert mp.almosteq(val,mp.mpf(record['maximum_source_finite_sector_cancellation_amplification']),rel_eps=mp.mpf('1e-48'))
checks={'status':'SCOPED_RESIDUE_LEDGER_CHECKS_PASS','full_replay_matches':True,'all7_actual_profile_geometries_and_raw_hashes':True,'cached_C_independently_matches_raw_normalization':True,'full_finite_plus8_sectors_and_cyclic_sums':True,'positive_component_sums_and_division':True,'independent_contour_using_actual_displacements':True,'discrete_error_is_empirical_not_uniform_bound':True,'cauchy_estimator_fixture':True,'source_cancellation_amplifications_recomputed':True,'A_uncertainty':saved['estimated_A_residue_uncertainty'],'A_B_discrepancy':saved['A_B_absolute_discrepancy'],'PathA_interval_certified':False}
paths=['src/p4_residue_error_ledger.py','tests/test_p4_residue_error_ledger.py','data/raw/p4/residue_error_ledger/attempt1.json','reports/phase_04/evidence_sha256.json','reports/phase_04/approved_baseline_sha256.json']
checks['input_sha256']={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in paths}
(OUT/'checks.json').write_text(json.dumps(checks,indent=2)+'\n');print(json.dumps(checks,indent=2))
