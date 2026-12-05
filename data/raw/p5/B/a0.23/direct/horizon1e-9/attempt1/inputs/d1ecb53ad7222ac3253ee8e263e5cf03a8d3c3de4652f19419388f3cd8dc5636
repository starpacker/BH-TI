"""Absolute error integration for the already executed complex residue paths.

No new GR source evaluation, target tuning or held-out case. Empirical
contour errors and point controls are not uniform interval certificates.
"""
import argparse,csv,hashlib,json
from pathlib import Path
import mpmath as mp
from flint import ctx
from p3_v9_overlap import parse_acb_ball
from p4_complex_absorption import contour_residue,validate_metadata
from p4_packet_error_ledger import Snapshot

ROOT=Path(__file__).resolve().parents[1]

def propagate_kernel_error(errors,radius,reflection_lower):
    errors=list(map(mp.mpf,errors));radius=mp.mpf(radius);lower=mp.mpf(reflection_lower)
    if len(errors)!=3 or any(not mp.isfinite(x) or x<0 for x in errors) or not mp.isfinite(radius) or radius<=0 or not mp.isfinite(lower) or lower<=0:raise ValueError('three nonnegative finite errors and resolved contour/division required')
    return radius*sum(errors)/lower

def validate_independence(record):
    if record.get('target_identity_used_to_build_K') is not False or record.get('direct_gravitational_residue_input') is not False:raise ValueError('K must be computed independently of its target/direct residue')

def exact_mid(value):
    a,b=value.mid().man_exp();return mp.mpf(int(a))*mp.mpf(2)**int(b)

def pair(value):return [mp.nstr(value.real,60),mp.nstr(value.imag,60)]

def build():
    mp.mp.dps=120;ctx.prec=512;snapshot=Snapshot();z=lambda p:mp.mpc(*p);text=lambda x:mp.nstr(x,50)
    labels=('coarse','medium','fine','boundary','regulator','rescaling','exchange');data={}
    for label in labels:
        base='data/raw/p4/complex_A_'+label
        record=snapshot.read_json(base+'_evaluated.json');validate_independence(record)
        if record['status']!='EXECUTED_COMPLETE_COMPLEX_CYCLIC_KERNEL' or record['label']!=label:raise ValueError('registered actual cyclic calculation required')
        validate_metadata(label,snapshot.touch(base+'_metadata.txt').read_text())
        for filename,digest in record['input_sha256'].items():
            path=snapshot.touch('data/raw/p4/'+filename)
            if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:raise ValueError('evaluated cyclic response differs from raw inputs')
        for point in record['points']:
            C=list(map(z,point['C']));K=z(point['K'])
            if abs(sum(C)-K)>mp.mpf('1e-60')*max(sum(map(abs,C)),1):raise ValueError('complete cyclic kernel mismatch')
        data[label]=record
    rho=mp.mpf('5e-25');fine=data['fine'];components=[{} for _ in range(3)];history=[]
    for left,right,stride in [('coarse','medium',2),('medium','fine',2),('fine','boundary',1)]:
        L,R=data[left],data[right];relative=[]
        for k in range(3):
            absolute=[];rel=[]
            for p in L['points']:
                q=R['points'][stride*p['node']]
                if abs(z(p['s'])-z(q['s']))>mp.mpf('1e-65'):raise ValueError('aligned frozen contour nodes required')
                delta=abs(z(p['C'][k])-z(q['C'][k]));absolute.append(delta)
                rel.append(delta/abs(z(q['C'][k])))
            components[k][left+'_'+right]=max(absolute);relative.append(max(rel))
        history.append(dict(left=left,right=right,maximum_relative_C_changes=list(map(text,relative))))
    for label in ('regulator','rescaling','exchange'):
        for k in range(3):components[k][label+'_node0_only']=abs(z(data[label]['points'][0]['C'][k])-z(fine['points'][0]['C'][k]))
    total_C=[sum(v.values()) for v in components]
    resK=contour_residue([z(p['K']) for p in fine['points']],rho)
    if abs(resK-z(fine['residue_K']))>mp.mpf('1e-65'):raise ValueError('saved complete contour residue mismatch')
    # Fine-profile subsampling isolates the discrete contour rule, while
    # full-profile differences above retain coupled field/source/tail changes.
    discrete_quad=abs(resK-contour_residue([z(p['K']) for p in fine['points'][::2]],rho))
    linear=snapshot.read_json('data/raw/p4/actual_conditioning.json')
    direct=snapshot.read_json('data/raw/p4/direct_residue_certificate.json')
    numeric=snapshot.read_json('results/benchmarks/direct_residue_validation.json')
    if linear['status']!='CERTIFIED_ACTUAL_LINEAR_CONDITIONING' or direct['status']!='CERTIFIED_DIRECT_PHYSICAL_GR_RESIDUE' or linear['q_box']!=direct['q_box']:raise ValueError('matched certified physical factors required')
    if direct['target_identity_used'] or direct['cyclic_kernel_input']:raise ValueError('direct gravitational reference must be independent')
    R=parse_acb_ball(linear['R4_minus_q']);Rmid=mp.mpc(exact_mid(R.real),exact_mid(R.imag));Rerror=exact_mid((R.real.rad()+R.imag.rad()).upper());Rlower=mp.mpf(linear['R_modulus_lower'])
    A=-resK/Rmid
    kernel_error=propagate_kernel_error(total_C,rho,Rlower)
    quadrature_error=discrete_quad/Rlower
    reflection_error=abs(resK)*Rerror/(abs(Rmid)*Rlower)
    uA=kernel_error+quadrature_error+reflection_error
    direct_ball=parse_acb_ball(direct['physical_B_residue']);direct_center=mp.mpc(exact_mid(direct_ball.real),exact_mid(direct_ball.imag))
    direct_radius=exact_mid((direct_ball.real.rad()+direct_ball.imag.rad()).upper())
    B=z(numeric['physical_B_fine']);uB=mp.mpf(numeric['empirical_uB_absolute'])
    feedback=[abs(contour_residue([z(p['C'][k]) for p in fine['points']],rho)) for k in (0,1)]
    cancellation=[]
    for k in (1,2,3):
        rows=[r for r in fine['channels'] if r['cyclic']==k]
        amplification=[(abs(z(r['finite_integral']))+sum(abs(z(v)) for v in r['exterior_sectors'].values()))/abs(z(r['complete_integral'])) for r in rows]
        cancellation.append(dict(cyclic=k,maximum_source_finite_sector_cancellation_amplification=text(max(amplification)),
            numerical_diagnostics={name:text(max(mp.mpf(r[name]) for r in rows)) for name in ('Wronskian_error','field_final_term','structural_roundoff','horizon_consistency')}))
    previous=-z(data['medium']['residue_K'])/Rmid
    threshold=mp.mpf(str(__import__('yaml').safe_load((ROOT/'configs/validation.yaml').read_text())['nonlinear']['finest_two_relative']))
    return dict(scope='COMPLEX_PATH_ABSOLUTE_EMPIRICAL_LEDGER_WITH_CERTIFIED_LINEAR_DIRECT_FACTORS',a='0.25',contour_radius='5e-25',
        reconstructed_A=pair(A),direct_B=pair(B),direct_interval_center=pair(direct_center),
        estimated_A_residue_uncertainty=text(uA),A_error_components=dict(coupled_source_field_precision_tail_and_boundary=text(kernel_error),fine32_64_discrete_contour=text(quadrature_error),certified_reflection_division=text(reflection_error)),
        per_channel_kernel_error_components=[{name:text(value) for name,value in c.items()} for c in components],
        direct_B_empirical_uncertainty=text(uB),direct_interval_radius=text(direct_radius),
        A_B_absolute_discrepancy=text(abs(A-B)),A_B_relative_discrepancy=text(abs(A-B)/abs(B)),
        A_B_combined_error_consistency=bool(abs(A-B)<=uA+uB),A_direct_interval_combined_consistency=bool(abs(A-direct_center)<=uA+direct_radius),
        finest_two_relative_residue_change=text(abs(A-previous)/abs(A)),
        finest_two_numerical_pass=bool(abs(A-previous)/abs(A)<=threshold and all(mp.mpf(v)<=threshold for v in history[1]['maximum_relative_C_changes'])),
        hierarchy=history,source_cancellation_diagnostics=cancellation,feedback_numerical_residue_moduli=list(map(text,feedback)),
        feedback_scope='Numerical contour integrals only; they do not prove holomorphy. The separate approved full-source theorem supplies that proof.',
        PathA_interval_certified=False,overall_Phase4_gate_awarded=False,
        estimator_scope='Positive sum includes both successive hierarchy changes, separate boundary and transferred node0 control sensitivities. Sampled maxima and point controls do not certify a uniform contour error. No arbitrary resolution difference is an interval enclosure.',
        precision_scope='256/384/512-bit profiles change field/source/tail parameters jointly. Recorded small final terms and Wronskians are diagnostics, not physical error bounds.',
        input_sha256=dict(snapshot.files),published_inventory_sha256=snapshot.inventory_sha256,source_code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),heldout_evaluated=False)

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--out',required=True,type=Path);args=parser.parse_args()
    if args.out.exists():raise FileExistsError('preserve prior residue-ledger attempts')
    result=build()
    with args.out.open('x') as f:json.dump(result,f,indent=2)
    print(json.dumps({k:result[k] for k in ('scope','estimated_A_residue_uncertainty','A_B_combined_error_consistency','finest_two_numerical_pass')}))

if __name__=='__main__':main()
