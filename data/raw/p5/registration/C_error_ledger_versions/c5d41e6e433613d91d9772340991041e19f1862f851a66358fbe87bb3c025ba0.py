"""Actual C hierarchy/control uncertainties; RESPONSE_LEVEL_NOT_GR throughout.

Continuum input tails are rigorous components. In-band solver and sampling
errors are conservative empirical sensitivities, not interval certificates.
"""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from scipy.integrate import simpson
from flint import ctx
from p5_campaign import ROOT,load_registration
from p5_input_bounds import far_moment_bound,soft_moment_bound,incident_derivative_L2_bound

def norm(x,t):return float(np.sqrt(max(0,simpson(np.sum(abs(x)**2,axis=1),x=t))))

def compare_fields(a,b):
    ta,tb=a['time'],b['time'];dt=max(ta[1]-ta[0],tb[1]-tb[0])
    low=max(ta[0],tb[0]);high=min(ta[-1],tb[-1]);t=low+np.arange(int(round((high-low)/dt))+1)*dt
    ia=np.rint((t-ta[0])/(ta[1]-ta[0])).astype(int);ib=np.rint((t-tb[0])/(tb[1]-tb[0])).astype(int)
    if max(np.max(abs(ta[ia]-t)),np.max(abs(tb[ib]-t)))>1e-7:raise ValueError('unaligned physical time samples')
    eX=a['reflected_news'][ia]-b['reflected_news'][ib];eD=a['delta_news'][ia]-b['delta_news'][ib]
    return dict(X_L2=norm(eX,t),D_L2=norm(eD,t),X_Linf=float(np.max(np.linalg.norm(eX,axis=1))))

def build():
    ctx.prec=256;c=load_registration(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02')
    labels=['coarse','medium','fine','boundary','horizon_regulator','midpoint','extension','input_quadrature'];records={};lineage=[]
    for label in labels:
        path=ROOT/f'results/phase05/C/{label}/attempt1/evaluated.json';r=json.loads(path.read_text())
        if r['scope']!='RESPONSE_LEVEL_NOT_GR' or len(r['rows'])!=6:raise ValueError('all six complete actual response cases required')
        records[label]=r;lineage.append(dict(path=str(path.relative_to(ROOT)),sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    result=[];Aang=np.sqrt(14/(4*np.pi));threshold=1.4e-7
    for h,p in enumerate(c['experiment_C']['packets']):
        fields={}
        for label in labels:
            path=ROOT/f"results/phase05/C/{label}/attempt1/{p['id']}_fields.npz"
            with np.load(path) as raw:fields[label]={key:raw[key] for key in ['time','reflected_news','delta_news']}
            lineage.append(dict(path=str(path.relative_to(ROOT)),sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
        fine=fields['fine'];frow=records['fine']['rows'][h];components={}
        for label,left,right in [('coarse_medium','coarse','medium'),('medium_fine','medium','fine'),*[(x,'fine',x) for x in labels[3:]]]:
            components[label]=compare_fields(fields[left],fields[right])
        t=fine['time'];X=fine['reflected_news'];D=fine['delta_news'];X2=norm(X,t);D2=norm(D,t);Xinf=float(np.max(np.linalg.norm(X,axis=1)))
        tail_L1_squared=0.;tail_L2_squared=0.;tail_derivative_L2_squared=0.
        for ell,m,w in p['modes']:
            width=p['width']
            L1=float(far_moment_bound(w,width,'1.5')+soft_moment_bound(w,width,'0.00125'))
            L2s=float(far_moment_bound(w,width,'1.5',power=2)+soft_moment_bound(w,width,'0.00125',power=2))
            Ld2s=float(far_moment_bound(w,width,'1.5',moment=1,power=2)+soft_moment_bound(w,width,'0.00125',moment=1,power=2))
            tail_L1_squared+=2*L1**2;tail_L2_squared+=2*L2s;tail_derivative_L2_squared+=2*Ld2s
        eInf=np.sqrt(tail_L1_squared)/(2*np.pi);e2=np.sqrt(tail_L2_squared/(2*np.pi));ed2=np.sqrt(tail_derivative_L2_squared/(2*np.pi))
        # ||d_t Q(X,X)-d_t Q(Xa,Xa)||2 is bounded before cubic
        # cancellation using the bilinear scalar-Gaunt operator bound.
        with np.load(ROOT/f"results/phase05/C/fine/attempt1/{p['id']}_fields.npz") as raw:
            omega=raw['omega'];Xf=raw['reflected_spectrum'];dw=omega[1]-omega[0]
            Xd2=float(np.sqrt(np.sum(abs(omega[:,None]*Xf)**2)*dw/(2*np.pi)))
        # Exact-continuum passivity/Sobolev bounds belong here. A finite
        # inverse quadrature is not itself a global finite-energy waveform.
        Jd2=np.sqrt(sum(2*float(incident_derivative_L2_bound(w,p['width']))**2 for _,_,w in p['modes']))
        J2=np.sqrt(len(p['modes']));Xinf_bound=np.sqrt(J2*Jd2)
        tailD=2*Aang*(eInf*(Jd2+ed2)+Xinf_bound*ed2)
        components['rigorous_input_soft_hard_tail_with_passivity']=dict(X_L2=e2,D_L2=tailD,X_Linf=eInf)
        # Standard operation-count rounding model is conditional on elementary
        # functions and ordinary IEEE arithmetic; no libm interval claim.
        operations=16*(len(omega)+len(t)+24*64+2048);eps=np.finfo(float).eps
        gamma=operations*eps/(1-operations*eps)
        components['conditional_arithmetic_operation_count']=dict(X_L2=gamma*X2,D_L2=gamma*2*Aang*Xinf*Xd2,X_Linf=gamma*Xinf)
        uX=sum(row['X_L2'] for row in components.values());uD=sum(row['D_L2'] for row in components.values());uInf=sum(row['X_Linf'] for row in components.values())
        propagation=(uX*D2+(X2+uX)*uD)/(16*np.pi)
        contraction=np.sum(X.conj()*D,axis=1).real
        time_rule=abs(float(np.trapezoid(contraction,x=t)-simpson(contraction,x=t)))/(16*np.pi)
        cancellation=sum(abs(contraction))*(t[1]-t[0])/(16*np.pi)
        round_cubic=gamma*cancellation
        endpoint=np.linalg.norm(X[[0,-1]],axis=1)+uInf
        boundary=Aang*np.sum(endpoint**3)/(24*np.pi)
        direct_sensitivities=sum(abs(records[label]['rows'][h]['delta_A3_time']-frow['delta_A3_time']) for label in labels if label!='fine')
        uA=propagation+time_rule+round_cubic+boundary+direct_sensitivities
        cyclic_errors=np.zeros(3)
        for label,left,right in [('coarse_medium','coarse','medium'),('medium_fine','medium','fine'),*[(x,'fine',x) for x in labels[3:]]]:
            L=np.array([complex(*v) for v in records[left]['rows'][h]['cyclic_integrals']]);R=np.array([complex(*v) for v in records[right]['rows'][h]['cyclic_integrals']]);cyclic_errors+=abs(L-R)
        cyclic_uncertainty=float(sum(cyclic_errors))+4*np.pi*(propagation+round_cubic+boundary)
        result.append(dict(packet=p['id'],scope='RESPONSE_LEVEL_NOT_GR',delta_news_core_L2=D2,estimated_waveform_u=uD,nonzero_over_10u=bool(D2>10*uD),delta_A3_time=frow['delta_A3_time'],estimated_cubic_u=uA,zero_consistent=bool(abs(frow['delta_A3_time'])<=uA),below_frozen_absolute_threshold=bool(abs(frow['delta_A3_time'])<=threshold),cyclic_sum_modulus=frow['cyclic_sum_modulus'],per_cyclic_complex_u=cyclic_errors.tolist(),cyclic_combined_u=cyclic_uncertainty,cyclic_zero_consistent=bool(frow['cyclic_sum_modulus']<=cyclic_uncertainty),components=components,cubic_error_components=dict(before_cancellation_Cauchy_propagation=propagation,time_quadrature_sensitivity=time_rule,conditional_arithmetic=round_cubic,endpoint_primitive=boundary,direct_control_sensitivities=direct_sensitivities),signal_scope='Finite time interval gives a nonzero physical-mode response lower test; not a nonlinear GR solution',total_error_interval_certified=False))
    numerical=all(r['nonzero_over_10u'] and r['zero_consistent'] and r['below_frozen_absolute_threshold'] and r['cyclic_zero_consistent'] for r in result)
    return dict(status='COMPLETE_ACTUAL_C_NUMERICAL_LEDGER_PENDING_REVIEW',scope='RESPONSE_LEVEL_NOT_GR',rows=result,all_six_numerical_criteria_met=numerical,frozen_absolute_zero_threshold=threshold,continuum_proof='theory/BLINDNESS.tex',lineage=lineage,analysis_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),classification=dict(input_tail='rigorous under physical real-axis passivity',in_band_and_time_sampling='empirical numerical sensitivities, not uniform interval certificates',arithmetic='conditional operation-count model, no global interval libm enclosure'),limitations=['Independent whole-campaign review pending','The response modification is not asserted to solve modified GR equations or belong to the strict causal Schwarzschild inverse class','No physical nonresonant GR information-loss assertion'],formal_P5_5_gate_awarded=False)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args();r=build()
    with a.out.open('x') as f:json.dump(r,f,indent=2);f.write('\n')
    print(json.dumps(dict(status=r['status'],all_six_numerical_criteria_met=r['all_six_numerical_criteria_met'],rows=[{k:v for k,v in row.items() if k in ['packet','delta_news_core_L2','estimated_waveform_u','estimated_cubic_u','zero_consistent']} for row in r['rows']])))
