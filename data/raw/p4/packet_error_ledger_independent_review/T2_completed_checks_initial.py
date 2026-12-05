"""Continuation of the same review: completed T2 only; old review files untouched."""
from pathlib import Path
from collections import defaultdict
import csv,hashlib,io,json,math,re,subprocess,time
import numpy as np
from scipy.integrate import simpson
from p4_coupled_packet_analysis import analyze,validate_clock
from p4_coupled_packet_jobs import INPUTS,PARALLEL_PROFILE,PROFILE
from p4_packet_error_ledger import Snapshot
ROOT=Path.cwd();OUT=ROOT/'data/raw/p4/packet_error_ledger_independent_review';start=time.monotonic()
protected=[ROOT/'reports/phase_04/PACKET_ERROR_LEDGER_INDEPENDENT_REVIEW.md',OUT/'checks.json',OUT/'preliminary_checks.json']
before={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in protected if p.exists()}
ledger=json.loads((ROOT/'data/raw/p4/packet_error_ledger/T2_attempt1.json').read_text());targets=ledger['FD']['coefficients'];cache={};history={};joins=[];parameter_hashes=set()
Snapshot() # Entire current2625 inventory +508 protected bindings, before any old-file mutation.
for label in ledger['TD_history']:
 prefix=ROOT/f'data/raw/p4/coupled_packet_T2_{label}_attempt1';resource=json.loads(Path(str(prefix)+'_resources.json').read_text());claim=json.loads(Path(str(prefix)+'_claim.json').read_text());cmd=resource['command']
 assert resource['returncode']==0 and cmd[3:5]==['packet_T2_cancellation',label] and cmd==claim['command']
 assert resource['input_sha256']==claim['input_sha256'] and resource['archived_inputs']==claim['archived_inputs']
 parallel=len(cmd)==7;profile=PARALLEL_PROFILE if parallel else PROFILE;assert len(cmd)==(7 if parallel else 6)
 if parallel:assert cmd[-1]==PARALLEL_PROFILE
 expected=set(INPUTS)|({PARALLEL_PROFILE} if parallel else set());assert set(resource['input_sha256'])==expected and set(resource['archived_inputs'])==expected
 fixed=subprocess.check_output(['git','show',resource['preregistration']+':'+profile],cwd=ROOT);assert hashlib.sha256(fixed).hexdigest()==resource['input_sha256'][profile]
 profiles={r['label']:r for r in csv.DictReader(io.StringIO(fixed.decode()))};p=profiles[label]
 for name,digest in resource['input_sha256'].items():
  archive=Path(resource['archived_inputs'][name]);assert archive.parent.name=='coupled_packet_source_versions' and archive.name==digest+Path(name).suffix
  actual=ROOT/'data/raw/p4/coupled_packet_source_versions'/archive.name
  if str(actual) not in cache:cache[str(actual)]=hashlib.sha256(actual.read_bytes()).hexdigest()
  assert cache[str(actual)]==digest
 parameter='data/processed/p4/packet_input_parameters.csv';parameter_hashes.add(resource['input_sha256'][parameter])
 metadata=Path(str(prefix)+'_metadata.txt').read_text();assert f'case=packet_T2_cancellation profile={label}' in metadata
 if parallel:assert resource['runtime_environment']==claim['runtime_environment'] and resource['runtime_environment']['JULIA_NUM_THREADS']==p['threads'] and f'Threads={p["threads"]} parallel_fields=true' in metadata
 raw=np.loadtxt(str(prefix)+'_wave.csv',delimiter=',',skiprows=1);T,u=raw[:,0],raw[:,1];assert np.isfinite(raw).all()
 validate_clock(T,u,p,64.);parent=raw[:,2:8:2]+1j*raw[:,3:8:2];child=raw[:,8:14:2]+1j*raw[:,9:14:2]
 I=simpson(parent*child,x=u,axis=0);gamma=-I.real.sum()/(8*math.pi)
 coef=np.array([simpson(child[:,int(t['reference_slot'])-1]*np.exp(1j*float(t['output_frequency'])*u),x=u) for t in targets])
 saved=ledger['TD_history'][label];storedI=np.array([complex(*v) for v in saved['complex_channel_integrals']]);storedZ=np.array([complex(*v['n2_hat']) for v in saved['coefficients']])
 assert np.allclose(I,storedI,rtol=2e-14,atol=2e-18) and math.isclose(gamma,saved['gamma3'],rel_tol=2e-14,abs_tol=2e-18)
 assert np.allclose(coef,storedZ,rtol=2e-14,atol=2e-18)
 dt=np.mean(np.diff(u[:-1]));g=np.sqrt([12.,12.,180.]);deriv=lambda a:(a[:-5]-8*a[1:-4]+8*a[3:-2]-a[4:-1])/(12*dt)
 pi=raw[:,20:26:2]+1j*raw[:,21:26:2];phi=raw[:,14:20:2]+1j*raw[:,15:20:2]
 diagnostics={}
 for name,reference,field in [('parent_news_derivative_relative_L2',parent,pi),('child_news_derivative_relative_L2',child,phi)]:
  computed=np.sqrt(np.sum(abs(reference[2:-3]-g*deriv(field))**2,axis=0)/np.sum(abs(reference[2:-3])**2,axis=0));assert np.allclose(computed,saved[name],rtol=1e-12,atol=1e-20);diagnostics[name]=computed.tolist()
 tail=u>=u[-1]-64;late=abs(simpson((parent*child)[tail],x=u[tail],axis=0))
 history[label]={'I':I,'Z':coef,'gamma':gamma,'late':late};joins.append({'label':label,'rows':len(raw),'u_start':float(u[0]),'u_stop':float(u[-1]),'threads':resource.get('runtime_environment',{}).get('JULIA_NUM_THREADS','legacy1'),'gamma':gamma,'cancellation_ratio':float(abs(I.sum())/sum(abs(I))),**diagnostics})
 assert hashlib.sha256(Path(str(prefix)+'_wave.csv').read_bytes()).hexdigest()==ledger['input_sha256'][str(Path(str(prefix)+'_wave.csv').relative_to(ROOT))]
assert parameter_hashes=={ledger['FD']['input_sha256']['data/processed/p4/packet_input_parameters.csv']}
ref=history['refined64'];fine=history['fine'];dc={'radial_time_fine_refined64':abs(ref['Z']-fine['Z'])};di={'radial_time_fine_refined64':abs(ref['I']-fine['I'])}
for label in ('initial_order4','initial_order5','initial_margin60','primitive_half','time_half','time_extended','inner125','outer400'):
 dc[label]=abs(history[label]['Z']-fine['Z']);di[label]=abs(history[label]['I']-fine['I'])
for name in dc:
 assert np.allclose(dc[name],ledger['TD_child_error_components'][name],rtol=1e-6,atol=2e-18)
 assert np.allclose(di[name],ledger['TD_channel_error_components'][name],rtol=1e-6,atol=2e-18)
 assert math.isclose(sum(di[name])/(8*math.pi),ledger['TD_gamma_error_components'][name],rel_tol=1e-6,abs_tol=2e-18)
late=sum(history['time_extended']['late'])/(8*math.pi);assert math.isclose(late,ledger['TD_gamma_error_components']['late_window_diagnostic_not_future_bound'],rel_tol=1e-12,abs_tol=1e-40)
u_td=sum(sum(v)/(8*math.pi) for v in di.values())+late;u_fd=ledger['FD']['gamma_absolute_uncertainty'];u= u_td+u_fd
assert math.isclose(u,ledger['gamma_assessment']['combined_absolute_uncertainty'],rel_tol=1e-12)
assert ledger['gamma_assessment']['resolved'] and ledger['gamma_assessment']['scale']==abs(ledger['gamma_FD']) and ledger['gamma_assessment']['scale_kind']=='REFERENCE_MODULUS'
assert not ledger['gamma_assessment']['physical_nonzero_claim'];change=abs(ref['gamma']-fine['gamma']);relative=change/abs(ref['gamma']);assert relative<.01 and ledger['gamma_assessment']['refinement_pass']
assert change<=.01*abs(ref['gamma']) and abs(ref['gamma']-ledger['gamma_FD'])<=.02*abs(ledger['gamma_FD']) and abs(ref['gamma']-ledger['gamma_FD'])<=u
# Recompute every reported per-child/channel discrepancy, positive total and nominal criterion.
for j,assessment in enumerate(ledger['coefficients']):
 fd=complex(*assessment['FD_n2_hat']);ut=sum(v[j] for v in dc.values());uf=ledger['FD']['coefficients'][j]['absolute_uncertainty'];z=ref['Z'][j]
 assert np.isclose(ut+uf,assessment['combined_absolute_uncertainty'],rtol=1e-12,atol=2e-18)
 assert abs(z)>ut and abs(fd)>uf and abs(z-fd)<=.02*abs(fd) and abs(z-fd)<=ut+uf and abs(z-fine['Z'][j])<=.01*abs(z)
for j,assessment in enumerate(ledger['channel_assessments']):
 fd=complex(*ledger['FD']['expected_TD_channel_integrals'][j]);ut=sum(v[j] for v in di.values());uf=ledger['FD']['expected_TD_channel_absolute_errors'][j];z=ref['I'][j]
 assert np.isclose(ut+uf,assessment['combined_absolute_uncertainty'],rtol=1e-12,atol=2e-18)
 assert abs(z)>ut and abs(fd)>uf and abs(z-fd)<=.02*abs(fd) and abs(z-fd)<=ut+uf and abs(z-fine['I'][j])<=.01*abs(z)
# Existing complete admission/clock/summary path independently admits the actual refined record.
admitted=analyze(ROOT/'data/raw/p4/coupled_packet_T2_refined64_attempt1');assert math.isclose(admitted['gamma3'],ref['gamma'],abs_tol=2e-18)
assert all(hashlib.sha256(Path(p).read_bytes()).hexdigest()==h for p,h in before.items())
result={'status':'COMPLETED_T2_ACTUAL_INTEGRATION_REVIEW_PASS_BOTH_CASES_COMPLETE','all12_case_profile_provenance_and_complete_clocks':True,'all_actual_wave_integrals_Fourier_coefficients_derivatives_and_budgets_recomputed':True,'gamma_TD':ref['gamma'],'gamma_FD':ledger['gamma_FD'],'combined_absolute_uncertainty':u,'gamma_resolved':True,'gamma_scale':abs(ledger['gamma_FD']),'gamma_absolute_fine_refined_change':change,'gamma_relative_refinement_diagnostic':relative,'relative_one_percent_gamma_claim_permitted':True,'max_child_relative_fine_refined':max(a['relative_refinement_diagnostic'] for a in ledger['coefficients']),'max_child_relative_FD_discrepancy':max(a['normalized_discrepancy'] for a in ledger['coefficients']),'numerical_refinement_and_comparison_supported':True,'prior_tracked_review_files_unchanged':True,'reviewed_source_sha256':hashlib.sha256((ROOT/'src/p4_packet_error_ledger.py').read_bytes()).hexdigest(),'ledger_sha256':hashlib.sha256((ROOT/'data/raw/p4/packet_error_ledger/T2_attempt1.json').read_bytes()).hexdigest(),'joins':joins,'elapsed_seconds':time.monotonic()-start,'limitations':'Resolved T2 original numerical criteria; empirical budgets and conditional interval pieces, not a true2percent error certificate; T1 separately checked unresolved, full clean replay and overall readiness separate.'}
(OUT/'T2_completed_checks.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
