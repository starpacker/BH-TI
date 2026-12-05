"""Positive absolute-complex packet error ledger under the frozen protocol.

Finite-core and PDE errors are empirical; only identified spectral/input
components have interval bounds under their stated hypotheses. This module
reports numerical criteria, never overall Phase4 approval or a GR theorem.
"""
import argparse,csv,hashlib,json
from functools import lru_cache
from pathlib import Path
import numpy as np
import yaml
from flint import arb,ctx
from p4_coupled_packet_analysis import analyze as analyze_td
from p4_packet_reference_analysis import analyze_fd,fourier_coefficients

ROOT=Path(__file__).resolve().parents[1]
CASES={'T2':'packet_T2_generic','T1':'packet_T1_cancellation'}
CONTROLS=('initial_order4','initial_order5','initial_margin60','primitive_half','time_half','time_extended','inner125','outer400')
ENVELOPE='data/raw/p4/input_fourier_envelope/'

def _vector(values,n=None):
    z=np.asarray(values,complex)
    if z.ndim!=1 or (n is not None and len(z)!=n) or not np.isfinite(z).all():raise ValueError('finite complete complex vector required')
    return z

def channel_error(a,b,td=False):
    return float(np.sum(abs(_vector(a,3)-_vector(b,3)))/(8*np.pi if td else 4*np.pi))

def _thresholds():
    return yaml.safe_load((ROOT/'configs/validation.yaml').read_text())['nonlinear']

def assess_observable(case,kind,td,fd,u_td,u_fd,previous):
    if case not in CASES or kind not in ('gamma','child','channel'):raise ValueError('registered physical observable required')
    if not np.isfinite([td,fd,previous,u_td,u_fd]).all() or min(u_td,u_fd)<0:raise ValueError('finite values and nonnegative uncertainties required')
    cfg=_thresholds();resolved=abs(td)>u_td and abs(fd)>u_fd
    nearzero=case=='T1' and kind=='gamma' and not resolved
    scale=cfg['absolute_news_scale'] if nearzero else max(abs(fd),np.finfo(float).tiny)
    refinement_scale=cfg['absolute_news_scale'] if nearzero else max(abs(td),np.finfo(float).tiny)
    error=float(abs(td-fd));change=float(abs(td-previous));comparison_limit=cfg['finite_packet_cubic_relative']
    threshold_pass=error/scale<=comparison_limit
    consistency=error<=u_td+u_fd
    eligible=resolved or nearzero
    return dict(resolved=bool(resolved),scale=float(scale),scale_kind='FROZEN_NEAR_ZERO_CONTROL' if nearzero else 'REFERENCE_MODULUS',
        absolute_complex_discrepancy=error,normalized_discrepancy=error/scale,combined_absolute_uncertainty=float(u_td+u_fd),
        threshold_pass=bool(threshold_pass),combined_error_consistency=bool(consistency),
        comparison_pass=bool(eligible and threshold_pass and consistency),
        absolute_refinement_change=change,normalized_refinement_change=change/refinement_scale,
        relative_refinement_diagnostic=change/max(abs(td),np.finfo(float).tiny),
        refinement_pass=bool(eligible and change/refinement_scale<=cfg['finest_two_relative']),
        physical_nonzero_claim=False,uncertainty_type='EMPIRICAL_TOTAL_WITH_IDENTIFIED_CONDITIONAL_INTERVAL_COMPONENTS')

def require_completion(prefix):
    path=Path(str(prefix)+'_resources.json')
    if not path.exists():raise ValueError('completed resources required; do not read partial waveforms')
    result=json.loads(path.read_text())
    if result.get('returncode')!=0:raise ValueError('completed resources with returncode0 required')
    return result

def child_core_coordinate(row,carriers):
    k=int(row['reference_slot'])
    if k not in (1,2,3):raise ValueError('registered reference slot required')
    # Physical422 first parent3 is the second parent in the original child grid.
    omega=float(row['omega2']) if k==2 else float(row['omega1'])
    carrier=carriers[2] if k==2 else carriers[1 if k==1 else 0]
    return 64*(omega-carrier)

def upper_float(value):
    x=float(arb(value).upper())
    if not np.isfinite(x) or x<0:raise ValueError('finite nonnegative bound required')
    return float(np.nextafter(x,np.inf))

class CompactInputEnvelope:
    def __init__(self):
        ctx.prec=192
        self.path=ROOT/ENVELOPE/'fourier_attempt2/fourier.json'
        data=json.loads(self.path.read_text())
        if data['status']!='CERTIFIED_COMPACT_INPUT_FOURIER_ENVELOPE':raise ValueError('certified compact INPUT table required')
        self.coefficients=[[arb(c) for c in row['coefficient_balls']] for row in data['records']]
        self.remainder=arb(data['Taylor_remainder']);self.step=arb.pi()/8

    @lru_cache(None)
    def transform(self,omega,carrier):
        tau=abs(64*(arb(omega)-arb(carrier)));j=int(round(float(tau/self.step)));h=tau-j*self.step
        if not 0<=j<len(self.coefficients) or not abs(h)<self.step/2:raise ValueError('input transform outside certified local table')
        value=self.coefficients[j][-1]
        for c in reversed(self.coefficients[j][:-1]):value=value*h+c
        return value+arb(0,self.remainder.upper())

    def child_weights(self,prefix,parameters):
        """Bound INPUT-weight error at the fixed numerical Hermite rule, given B.

        This does not certify Hermite nodes/weights, source/ODE values or the
        finite-core quadrature remainder. The physical source is not evaluated.
        """
        with Path(str(prefix)+'_nodes.csv').open() as f:rows=list(csv.DictReader(f))
        n=int(rows[0]['order']);h,w=np.polynomial.hermite.hermgauss(n);errors={};max_coordinate=0.
        carriers=[float(p['omega']) for p in parameters]
        for row in rows:
            k=int(row['reference_slot']);offset=float(row['offset']);key=(k,offset,float(row['output_frequency']))
            coordinate=abs(child_core_coordinate(row,carriers));max_coordinate=max(max_coordinate,coordinate)
            if coordinate>8:raise ValueError('child node outside the actual complement core')
            i,j=((1,2),(0,2),(0,1))[k-1];node=int(row['node'])-1
            if not 0<=node<n:raise ValueError('registered Hermite node required')
            wi,wj=float(row['omega1']),float(row['omega2'])
            if wi!=carriers[i]+offset/2+float(h[node])/64:raise ValueError('fixed numerical Hermite geometry mismatch')
            weight=arb(float(w[node]))*(arb(float(h[node]))**2).exp()/(2*arb.pi()*64)
            for parent,omega in ((i,wi),(j,wj)):
                weight*=arb(float(parameters[parent]['A']))*64*arb(omega)**2*self.transform(omega,carriers[parent])
            delta=(abs(weight-arb(float(row['weight_re']))).upper()+abs(arb(float(row['weight_im'])))).upper()
            modulus=(arb(float(row['B_re']))**2+arb(float(row['B_im']))**2).sqrt()
            errors[key]=errors.get(key,arb(0))+2*delta*modulus
        if len(errors)!=9:raise ValueError('nine complete child coefficients required')
        return {key:upper_float(value) for key,value in errors.items()},max_coordinate

class Snapshot:
    def __init__(self):
        path=ROOT/'reports/phase_04/evidence_sha256.json';data=json.loads(path.read_text())['files']
        # Full inventory verification supplies the dependency closure absent
        # from the standalone complement certificates. Never trust a status alone.
        for name,record in data.items():
            if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=record['sha256']:raise ValueError('published scientific snapshot mismatch: '+name)
        baseline_path=ROOT/'reports/phase_04/approved_baseline_sha256.json'
        baseline=json.loads(baseline_path.read_text());baseline=baseline.get('files',baseline)
        for name,record in baseline.items():
            expected=record['sha256'] if isinstance(record,dict) else record
            if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=expected:raise ValueError('approved baseline mismatch: '+name)
        self.inventory_sha256=hashlib.sha256(path.read_bytes()).hexdigest();self.files={}
        self.touch(baseline_path)
        self.touch('configs/validation.yaml');self.touch('data/processed/p4/packet_input_parameters.csv')

    def touch(self,name):
        path=Path(name);path=path if path.is_absolute() else ROOT/path
        name=str(path.relative_to(ROOT));self.files[name]=hashlib.sha256(path.read_bytes()).hexdigest()
        return path

    def read_fd(self,prefix):
        result=analyze_fd(prefix)
        for suffix in result['data_sha256']:self.touch(str(prefix)+suffix)
        return result

    def read_json(self,name):return json.loads(self.touch(name).read_text())

def _complex_pairs(values):return _vector([complex(*x) for x in values])
def _pairs(values):return [[float(x.real),float(x.imag)] for x in values]
def _coefficients(records):
    result={}
    for r in records:
        key=(int(r['reference_slot']),float(r['offset']),float(r['output_frequency']))
        if key in result or key[0] not in (1,2,3) or key[1] not in (-1/64,0.,1/64):raise ValueError('unique registered child coefficient keys required')
        result[key]=complex(*r['n2_hat'])
    if len(result)!=9 or not np.isfinite(list(result.values())).all():raise ValueError('nine finite complex coefficients required')
    return result

def _fd_prefix(short,label,kind='cyclic'):
    if kind=='bounded':return ROOT/'data/raw/p4'/f'packet_fd_bounded_{short}_{label}_attempt1'
    if kind=='endpoint':return ROOT/'data/raw/p4'/f'packet_fd_endpoint_{short}_{label}_attempt1'
    if kind=='endpoint_child':return ROOT/'data/raw/p4'/f'packet_fd_endpoint_children_{short}_{label}_attempt1'
    if kind=='child':return ROOT/'data/raw/p4'/f'packet_fd_children_{short}_{label}_attempt1'
    attempt=2 if label in ('coarse','medium','fine') else 1
    return ROOT/'data/raw/p4'/f'packet_fd_{short}_{label}_attempt{attempt}'

def fd_reference(short,snapshot=None):
    if short not in CASES:raise ValueError('registered development packet required')
    snap=snapshot or Snapshot();cyclic={};children={};history={}
    for label in ('coarse','medium','fine','spectral','boundary','precision'):
        cyclic[label]=snap.read_fd(_fd_prefix(short,label))
        children[label]=snap.read_fd(_fd_prefix(short,label,'child'))
    for label in ('source4','source5','linear6'):
        cyclic[label]=snap.read_fd(_fd_prefix(short,label,'endpoint'))
        children[label]=snap.read_fd(_fd_prefix(short,label,'endpoint_child'))
    bounded={label:snap.read_fd(_fd_prefix(short,label,'bounded')) for label in ('band_coarse','band_medium','band_fine')}
    vectors=lambda table:{k:_complex_pairs(v['weighted_C']) for k,v in table.items()}
    C=vectors(cyclic);GL=vectors(bounded)
    components={'Hermite_13_17':abs(C['spectral']-C['fine']),'Hermite_9_13':abs(C['fine']-C['medium']),
        'bounded_diagonal_32_48':abs(GL['band_fine']-GL['band_medium']),'independent_core_rule':abs(GL['band_fine']-C['spectral'])}
    for label in ('boundary','precision','source4','source5','linear6'):components[label]=abs(C[label]-C['medium'])
    folder=ENVELOPE
    gamma_cert=snap.read_json(folder+'complement_attempt1/spectral_complement.json')
    child_cert=snap.read_json(folder+'child_complement_attempt1/child_complement.json')
    if gamma_cert['status']!='CERTIFIED_POSITIVE_MAJORANT_SUM_NOT_PHASE4_GATE' or child_cert['status']!='CERTIFIED_FIXED_OUTPUT_POSITIVE_SPECTRAL_SUM_NOT_TOTAL_ERROR':raise ValueError('expected complement certificates required')
    gamma_tail=upper_float(next(b['total_complement_bound'] for r in gamma_cert['records'] if r['case']==CASES[short] for b in r['bounds'] if b['band_sigma']==8))
    weight_cert=snap.read_json(folder+'weight_audit_attempt1/weight_audit.json')
    if weight_cert['status']!='CERTIFIED_INPUT_WEIGHT_ERROR_AT_SAVED_NUMERICAL_RULE_ONLY':raise ValueError('registered input-weight certificate required')
    record=next(r for r in weight_cert['records'] if r['case']==short and r['profile']=='band_fine')
    prefix=_fd_prefix(short,'band_fine','bounded')
    for suffix,key in [('_nodes.csv','nodes_sha256'),('_resources.json','resources_sha256')]:
        if record[key]!=hashlib.sha256(Path(str(prefix)+suffix).read_bytes()).hexdigest():raise ValueError('input-weight certificate does not bind the actual core')
    input_gamma=upper_float(record['conservative_constituent_gamma_input_error'])
    components['input_weight_at_fixed_numeric_rule']=np.array([upper_float(v) for v in record['channel_weight_error_bounds']])
    child_maps={label:_coefficients(r['coefficients']) for label,r in children.items()};keys=sorted(child_maps['spectral'])
    if any(sorted(values)!=keys for values in child_maps.values()):raise ValueError('matched child target frequencies required')
    arrays={label:_vector([values[k] for k in keys]) for label,values in child_maps.items()}
    child_components={'Hermite_13_17':abs(arrays['spectral']-arrays['fine']),'Hermite_9_13':abs(arrays['fine']-arrays['medium'])}
    for label in ('boundary','precision','source4','source5','linear6'):child_components[label]=abs(arrays[label]-arrays['medium'])
    with snap.touch('data/processed/p4/packet_input_parameters.csv').open() as f:parameters=sorted((r for r in csv.DictReader(f) if r['case']==CASES[short]),key=lambda r:int(r['slot']))
    envelope=CompactInputEnvelope();snap.touch(envelope.path)
    if weight_cert['fourier_sha256']!=hashlib.sha256(envelope.path.read_bytes()).hexdigest():raise ValueError('input-weight certificate Fourier dependency mismatch')
    errors,coordinate=envelope.child_weights(_fd_prefix(short,'spectral','child'),parameters)
    child_components['input_weights_at_fixed_numeric_rule']=np.array([errors[k] for k in keys])
    tails={(int(r['reference_slot']),float(r['offset']),float(r['output_frequency'])):upper_float(r['total_complement_bound']) for r in child_cert['records'] if r['case']==CASES[short]}
    if sorted(tails)!=keys:raise ValueError('physical child complement mask/targets mismatch')
    child_components['conditional_interval_spectral_complement']=np.array([tails[k] for k in keys])
    core_uncertainty=np.sum(list(components.values()),axis=0)
    gamma_components={name:float(sum(value)/(4*np.pi)) for name,value in components.items()}
    gamma_components.update(conditional_interval_spectral_complement=gamma_tail,input_weight_at_fixed_numeric_rule=input_gamma)
    return dict(scope='FD_COMPONENT_EMPIRICAL_CORE_WITH_CONDITIONAL_INTERVAL_COMPLEMENTS_NOT_PHASE4_GATE',case=short,
        gamma=bounded['band_fine']['gamma3'],gamma_absolute_uncertainty=float(sum(gamma_components.values())),gamma_error_components=gamma_components,
        weighted_C=_pairs(GL['band_fine']),weighted_C_core_absolute_errors=core_uncertainty.tolist(),
        weighted_C_error_components={k:v.tolist() for k,v in components.items()},
        expected_TD_channel_integrals=_pairs(-2*GL['band_fine']),
        expected_TD_channel_absolute_errors=(2*core_uncertainty+8*np.pi*gamma_tail).tolist(),
        shared_channel_tail_rule='Each channel receives the full shared8pi*Gamma complement; Gamma charges that total complement only once.',
        coefficients=[dict(reference_slot=k[0],offset=k[1],output_frequency=k[2],n2_hat=[arrays['spectral'][j].real,arrays['spectral'][j].imag],absolute_uncertainty=float(sum(v[j] for v in child_components.values()))) for j,k in enumerate(keys)],
        child_error_components={k:v.tolist() for k,v in child_components.items()},child_max_core_coordinate=coordinate,
        history=dict(cyclic={k:dict(gamma3=v['gamma3'],weighted_C=v['weighted_C']) for k,v in cyclic.items()},bounded={k:dict(gamma3=v['gamma3'],weighted_C=v['weighted_C']) for k,v in bounded.items()},children={k:v['coefficients'] for k,v in children.items()}),
        published_inventory_sha256=snap.inventory_sha256,input_sha256=dict(snap.files),
        code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        limitations='Positive empirical core/endpoint estimates plus conditional interval spectral/input terms; no rigorous total, full waveform L2, unknown-class analytic prior or independent source/ODE certificate. Binary64 arithmetic/source errors are not separately isolated by tolerance changes.')

def extract_td(prefix,targets,snapshot):
    require_completion(prefix);result=analyze_td(prefix)
    for suffix in result['data_sha256']:snapshot.touch(str(prefix)+suffix)
    with Path(str(prefix)+'_wave.csv').open() as f:rows=list(csv.DictReader(f))
    u=np.array([float(r['u']) for r in rows]);news=np.array([[complex(float(r[f'child_news_{k}_re']),float(r[f'child_news_{k}_im'])) for k in (1,2,3)] for r in rows])
    result['coefficients']=fourier_coefficients(u,news,targets)
    return result

def build(short):
    if short not in CASES:raise ValueError('registered development packet required')
    root=ROOT/'data/raw/p4';prefix=lambda label:root/f'coupled_packet_{short}_{label}_attempt1'
    require_completion(prefix('refined64'))
    snap=Snapshot();fd=fd_reference(short,snap)
    records={label:extract_td(prefix(label),fd['coefficients'],snap) for label in ('coarse','medium','fine',*CONTROLS,'refined64')}
    ordered=lambda r:_vector([v for _,v in sorted(_coefficients(r['coefficients']).items())])
    channels=lambda r:_complex_pairs(r['complex_channel_integrals'])
    fine=records['fine'];refined=records['refined64'];Z=ordered(refined);I=channels(refined)
    child_components={'radial_time_fine_refined64':abs(Z-ordered(fine))}
    channel_components={'radial_time_fine_refined64':abs(I-channels(fine))}
    for label in CONTROLS:
        child_components[label]=abs(ordered(records[label])-ordered(fine))
        channel_components[label]=abs(channels(records[label])-channels(fine))
    gamma_components={name:float(sum(v)/(8*np.pi)) for name,v in channel_components.items()}
    gamma_components['late_window_diagnostic_not_future_bound']=float(sum(records['time_extended']['last64_integral_moduli'])/(8*np.pi))
    child_errors=np.sum(list(child_components.values()),axis=0);channel_errors=np.sum(list(channel_components.values()),axis=0)
    gamma=assess_observable(short,'gamma',refined['gamma3'],fd['gamma'],sum(gamma_components.values()),fd['gamma_absolute_uncertainty'],fine['gamma3'])
    coeff=[]
    for j,r in enumerate(fd['coefficients']):
        z=complex(*r['n2_hat']);check=assess_observable(short,'child',Z[j],z,float(child_errors[j]),r['absolute_uncertainty'],ordered(fine)[j])
        coeff.append(dict(reference_slot=r['reference_slot'],offset=r['offset'],output_frequency=r['output_frequency'],TD_n2_hat=[Z[j].real,Z[j].imag],FD_n2_hat=r['n2_hat'],**check))
    channel_checks=[assess_observable(short,'channel',I[j],complex(*fd['expected_TD_channel_integrals'][j]),float(channel_errors[j]),fd['expected_TD_channel_absolute_errors'][j],channels(fine)[j]) for j in range(3)]
    return dict(scope='PACKET_NUMERICAL_CRITERIA_AND_EMPIRICAL_TOTAL_NOT_OVERALL_PHASE4_APPROVAL',case=short,
        gamma_TD=refined['gamma3'],gamma_FD=fd['gamma'],gamma_assessment=gamma,coefficients=coeff,channel_assessments=channel_checks,
        TD_gamma_error_components=gamma_components,TD_child_error_components={k:v.tolist() for k,v in child_components.items()},TD_channel_error_components={k:v.tolist() for k,v in channel_components.items()},
        FD=fd,TD_history={k:{'gamma3':v['gamma3'],'coefficients':v['coefficients'],'complex_channel_integrals':v['complex_channel_integrals'],'parent_news_derivative_relative_L2':v['parent_news_derivative_relative_L2'],'child_news_derivative_relative_L2':v['child_news_derivative_relative_L2']} for k,v in records.items()},
        numerical_comparison_pass=bool(gamma['comparison_pass'] and all(v['comparison_pass'] for v in coeff+channel_checks)),
        numerical_refinement_pass=bool(gamma['refinement_pass'] and all(v['refinement_pass'] for v in coeff+channel_checks)),
        future_time_tail_interval_bound=False,initial_corner_interval_bound=False,full_PDE_arithmetic_sweep=False,
        physical_constraints_modified=False,heldout_nonlinear_targets_evaluated=False,
        input_sha256=dict(snap.files),published_inventory_sha256=snap.inventory_sha256,code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        limitations='Estimated aggregate, not interval total; controls at registered fine baseline. Time extension/late windows are numerical estimates. Source/roundoff directions are constrained in aggregate by physical independent comparisons, not separately certified. No overall gate approval from this program.')

def main():
    parser=argparse.ArgumentParser();parser.add_argument('case',choices=CASES);parser.add_argument('--out',required=True,type=Path);parser.add_argument('--fd-only',action='store_true');args=parser.parse_args()
    if args.out.exists():raise FileExistsError('preserve previous error-ledger attempts')
    result=fd_reference(args.case) if args.fd_only else build(args.case)
    with args.out.open('x') as f:json.dump(result,f,indent=2)
    print(json.dumps(dict(scope=result['scope'],case=args.case,output=str(args.out))),flush=True)

if __name__=='__main__':main()
