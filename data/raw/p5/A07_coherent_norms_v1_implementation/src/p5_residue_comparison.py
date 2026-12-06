"""Independent five-parameter residue comparison with positive cyclic errors.

Sampled hierarchy and point controls give empirical uncertainties, never a
uniform interval certificate. Real/finite-packet inversion is separate.
"""
import argparse,hashlib,json
from pathlib import Path
import mpmath as mp
from flint import ctx
from p5_campaign import ROOT,load_registration,frozen_parameter
from p3_v9_overlap import parse_acb_ball
from p4_residue_error_ledger import exact_mid,validate_independence
from p4_complex_absorption import contour_residue,validate_metadata

def read_bound(path,baseline=None):
    path=Path(path);digest=hashlib.sha256(path.read_bytes()).hexdigest()
    if baseline is not None and digest!=baseline[str(path.relative_to(ROOT))]:raise ValueError('approved evidence modified')
    return json.loads(path.read_text()),dict(path=str(path.relative_to(ROOT)),sha256=digest)

def load_A(a,label,baseline):
    if a=='0.25' and label not in ['coarse','precision']:
        path=ROOT/f'data/raw/p4/complex_A_{label}_evaluated.json';r,lineage=read_bound(path,baseline)
        validate_metadata(label,(ROOT/f'data/raw/p4/complex_A_{label}_metadata.txt').read_text())
        resource_path=ROOT/f'data/raw/p4/complex_A_{label}_resources.json'
        if resource_path.exists():
            resources,_=read_bound(resource_path,baseline)
            if resources['returncode']!=0:raise ValueError('failed approved anchor')
        else:
            assembly,assembly_binding=read_bound(ROOT/f'data/raw/p4/complex_A_{label}_assembly.json',baseline)
            actual_nodes=[]
            for item in assembly['lineage']:
                actual_nodes.extend(item['nodes'])
                for name,digest in item['input_sha256'].items():
                    p=ROOT/name
                    if hashlib.sha256(p.read_bytes()).hexdigest()!=digest or digest!=baseline[name]:raise ValueError('approved disjoint-node assembly changed')
            if sorted(actual_nodes)!=list(range(64)):raise ValueError('approved actual node assembly incomplete/overlapping')
            lineage['approved_assembly']=assembly_binding
            lineage['native_lineage_note']='Fine anchor reuses the approved complete first40nodes of an interrupted Phase4 prefix plus three completed8node windows. It is not claimed as a new terminal64node native run. Boundary reuses eight approved completed windows.'
        for name,digest in r['input_sha256'].items():
            p=ROOT/'data/raw/p4'/name
            if hashlib.sha256(p.read_bytes()).hexdigest()!=digest:raise ValueError('approved contour raw data changed')
        lineage['origin']='Approved Phase4 actual native evidence at identical profile; not a new Phase5 solve'
    else:
        if label=='coarse':path=ROOT/'results/phase05/B/a0.25/coarse_replay/evaluated.json' if a=='0.25' else ROOT/f'data/raw/p5/B/a{a}/complex/coarse/attempt2/evaluated.json'
        elif label in ['medium','fine','boundary']:path=ROOT/f'results/phase05/B/a{a}/{label}/evaluated.json'
        else:path=ROOT/f'data/raw/p5/B/a{a}/complex/{label}/attempt1/evaluated.json'
        r,lineage=read_bound(path)
        if r['a']!=a or r['profile']!=label:raise ValueError('actual frozen parameter/profile mismatch')
        if label in ['coarse','medium','fine','boundary'] and len(r['points'])!={'coarse':16,'medium':32,'fine':64,'boundary':64}[label]:raise ValueError('complete frozen contour required')
        for item in r.get('lineage',[]):
            directory=Path(item['directory'])
            for name,digest in item['sha256'].items():
                if hashlib.sha256((directory/name).read_bytes()).hexdigest()!=digest:raise ValueError('assembled raw lineage changed')
        lineage['origin']='Phase5 actual native source data and disjoint contour assembly'
    validate_independence(r)
    return r,lineage

def compare(a):
    mp.mp.dps=120;ctx.prec=512;c=load_registration(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02');a=frozen_parameter(a,c)
    baseline=json.loads((ROOT/'reports/phase_05/approved_baseline_sha256.json').read_text())['files']
    data={};lineage=[];z=lambda p:mp.mpc(*p);text=lambda x:mp.nstr(x,60);pair=lambda w:[text(w.real),text(w.imag)];rho=mp.mpf('5e-25')
    for label in ['coarse','medium','fine','boundary','regulator','rescaling','exchange','precision']:
        data[label],record=load_A(a,label,baseline);lineage.append(record)
    fine=data['fine'];components=[{} for _ in range(3)];history=[]
    for left,right,stride in [('coarse','medium',2),('medium','fine',2),('fine','boundary',1)]:
        absolute=[];relative=[]
        for k in range(3):
            deltas=[];ratios=[]
            for p in data[left]['points']:
                q=data[right]['points'][stride*p['node']]
                if abs(z(p['s'])-z(q['s']))>mp.mpf('1e-60'):raise ValueError('unaligned prescribed contour nodes')
                change=abs(z(p['C'][k])-z(q['C'][k]));deltas.append(change)
                ratios.append(change/max(abs(z(q['C'][k])),mp.mpf('1e-100')))
            components[k][left+'_'+right]=max(deltas);absolute.append(max(deltas));relative.append(max(ratios))
        history.append(dict(left=left,right=right,maximum_absolute_C_changes=list(map(text,absolute)),maximum_relative_C_changes=list(map(text,relative))))
    for label in ['regulator','rescaling','exchange','precision']:
        for k in range(3):components[k][label+'_node0_only']=abs(z(data[label]['points'][0]['C'][k])-z(fine['points'][0]['C'][k]))
    resC=[contour_residue([z(p['C'][k]) for p in fine['points']],rho) for k in range(3)]
    resK=contour_residue([z(p['K']) for p in fine['points']],rho)
    if abs(sum(resC)-resK)>mp.mpf('1e-60') or abs(resK-z(fine['residue_K']))>mp.mpf('1e-60'):raise ValueError('independent saved complete residue inconsistent')
    quadrature=[abs(resC[k]-contour_residue([z(p['C'][k]) for p in fine['points'][::2]],rho)) for k in range(3)]
    perC=[rho*sum(terms.values())+quad for terms,quad in zip(components,quadrature)];uK=sum(perC)
    linear,record=read_bound(ROOT/'data/raw/p4/actual_conditioning.json',baseline);lineage.append(record)
    if linear['status']!='CERTIFIED_ACTUAL_LINEAR_CONDITIONING':raise ValueError('actual certified reflection conditioning required')
    Rball=parse_acb_ball(linear['R4_minus_q']);R=mp.mpc(exact_mid(Rball.real),exact_mid(Rball.imag));uR=exact_mid((Rball.real.rad()+Rball.imag.rad()).upper());Rlower=mp.mpf(linear['R_modulus_lower'])
    A=-resK/R;uA=uK/Rlower+abs(resK)*uR/(abs(R)*Rlower)
    direct,record=read_bound(ROOT/'results/phase05/B_direct_absolute_ledger_v1.json');lineage.append(record)
    if direct['contour_kernel_input'] is not False:raise ValueError('independent direct path required')
    b=next(row for row in direct['rows'] if row['a']==a);B=z(b['physical_B_residue']);uB=mp.mpf(b['estimated_absolute_uncertainty'])
    discriminant=resK+R*B;uD=uK+abs(R)*uB+uR*(abs(B)+uB)
    resolved=abs(A)>10*uA and abs(B)>10*uB
    phase=abs(mp.arg(A/B)) if resolved else None
    phase_u=mp.asin(uA/abs(A))+mp.asin(uB/abs(B)) if resolved else None
    threshold=mp.mpf(c['acceptance']['finest_two_resolved_refinement'])
    numerical=all(mp.mpf(v)<=threshold for v in history[1]['maximum_relative_C_changes']) and abs(discriminant)<=uD and abs(A-B)<=uA+uB and resolved
    return dict(status='ACTUAL_COMPLEX_PATH_COMPARISON_EMPIRICAL_ERRORS_NOT_REAL_DATA_INVERSION',a=a,role=next(p.get('role') for p in c['experiment_B']['parameters'] if p['a']==a),Path_A_ResK=pair(resK),Path_A_ResB=pair(A),Path_B_ResB=pair(B),Path_A_absolute_u=text(uA),Path_B_absolute_u=text(uB),absolute_complex_discrepancy=text(abs(A-B)),relative_complex_discrepancy=text(abs(A-B)/abs(B)),combined_error_consistent=bool(abs(A-B)<=uA+uB),phase_discrepancy_rad=text(phase) if phase is not None else None,estimated_phase_error_rad=text(phase_u) if phase_u is not None else None,discriminant=pair(discriminant),discriminant_absolute_u=text(uD),discriminant_zero_consistent=bool(abs(discriminant)<=uD),individual_cyclic_residues=list(map(pair,resC)),individual_cyclic_residue_absolute_u=list(map(text,perC)),per_cyclic_kernel_error_components=[{key:text(value) for key,value in terms.items()} for terms in components],per_cyclic_quadrature_error=list(map(text,quadrature)),total_ResK_absolute_u=text(uK),hierarchy=history,actual_reflection=pair(R),certified_reflection_absolute_radius=text(uR),certified_reflection_modulus_lower=linear['R_modulus_lower'],certified_inverse_reflection_upper=linear['inverse_R_upper'],empirical_nonzero_over_10u=bool(resolved),complex_numerical_criteria_met=bool(numerical),scope='Positive empirical cyclic error sensitivities before cancellation, plus certified common linear division. Point controls are not uniform contour error enclosures. No rigorous total nonlinear error certificate.',feedback_scope='Feedback contour values are diagnostics. Holomorphy comes from the preserved full-source theorem, not numerical smallness.',finite_band_physical_reconstruction_completed=False,P5_4_gate_awarded=False,lineage=lineage,analysis_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--a',required=True);p.add_argument('--out',required=True,type=Path);a=p.parse_args();r=compare(a.a)
    with a.out.open('x') as f:json.dump(r,f,indent=2);f.write('\n')
    print(json.dumps({k:r[k] for k in ['a','Path_A_absolute_u','Path_B_absolute_u','relative_complex_discrepancy','complex_numerical_criteria_met']}))
