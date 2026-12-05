"""Source-overlap physical residue certificate: no thermodynamic K input.

Uses validated full Einstein overlap, parent amplitude disks from exact
forward transport, the selected output determinant derivative and a separate
physical master-to-STF derivation. Independent DOP853 estimates are compared
elsewhere and are not inputs to this enclosure.
"""
import json,hashlib,time
from pathlib import Path
from flint import acb,arb,ctx
from p3_v9_overlap import parse_acb_ball
from p4_overlap_tail import serialize_ball
from p3_v9_source import source_sha256
ROOT=Path(__file__).resolve().parents[1]
I=acb(0,1)


def news_residue(overlap,aout,dprime,ain_a,ain_b,a,b):
    if any(abs(z).contains(0) for z in (dprime,ain_a,ain_b,a,b)):
        raise ArithmeticError('direct residue divisor unresolved')
    g2=arb(12).sqrt();g4=arb(180).sqrt()
    return (-I*(a+b)*g4)*(aout*overlap/dprime)/(2*(-I*a*g2*ain_a)*(-I*b*g2*ain_b))


def certify(out='data/raw/p4/direct_residue_certificate.json'):
    start=time.time();ctx.prec=384
    paths={k:ROOT/p for k,p in dict(overlap='data/raw/p4/overlap_tail_refined.json',
        conditioning='data/raw/p4/actual_conditioning.json',fields='data/raw/p3/v9/overlap_finite_T80_fields.json').items()}
    overlap,linear,fields=[json.loads(paths[k].read_text()) for k in ('overlap','conditioning','fields')]
    if overlap['status']!='CERTIFIED_REFINED_FULL_SOURCE_OVERLAP' or linear['status']!='CERTIFIED_ACTUAL_LINEAR_CONDITIONING':raise ArithmeticError('missing certified physical factors')
    if overlap['development_a']!='1/4' or fields['q_box']!=overlap['q_box']:raise ArithmeticError('nonheldout anchor/pole mismatch')
    if fields['source_sha256']!=source_sha256() or overlap['source_sha256']!=source_sha256():raise ArithmeticError('source pin mismatch')
    q=parse_acb_ball(overlap['q_box']);a=acb(arb(1)/4);b=q-a
    parents=[]
    for name in ('a','b'):
        info=overlap['parents'][name];gamma=parse_acb_ball(info['gamma_at_T']);delta=arb(info['gamma_tail_variation_upper'])
        parents.append(gamma+acb(arb(0,delta),arb(0,delta)))
    C=parse_acb_ball(fields['target_horizon_ratio'])
    if abs(C).contains(0):raise ArithmeticError('output connection unresolved')
    Aout=1/C;Dprime=parse_acb_ball(linear['determinant_derivative']);source_overlap=parse_acb_ball(overlap['full_overlap'])
    B=news_residue(source_overlap,Aout,Dprime,parents[0],parents[1],a,b)
    # Explicit serialization widening is charged to the published enclosure.
    B_text=serialize_ball(B);B=parse_acb_ball(B_text)
    rel=(B.real.rad()+B.imag.rad())/abs(B).lower()
    result=dict(status='CERTIFIED_DIRECT_PHYSICAL_GR_RESIDUE',a='1/4',q_box=overlap['q_box'],
        physical_B_residue=B_text,physical_B_modulus_lower=str(abs(B).lower()),physical_B_modulus_upper=str(abs(B).upper()),
        physical_B_relative_rectangle_radius_upper=str((rel*(1+arb('1e-40'))).upper()),
        parent_Ain=[serialize_ball(z) for z in parents],output_Aout_at_q=serialize_ball(Aout),
        determinant_derivative=serialize_ball(Dprime),source_overlap=overlap['full_overlap'],
        formula='Res B = (-i q g4) Aout(q) Iplus / [2 Dprime(q) (-i a g2 Ain_a) (-i b g2 Ain_b)]',
        independent_physical_map='fixed orthonormal STF directly from master coefficients; no scalar-Q conversion shortcut',
        normalization_proof='theory/phase4/DIRECT_RESIDUE_NORMALIZATION.md',
        interval_scope='conditional on approved linear/finite-source certificates and reviewed residual-tail proof; no empirical field error substituted',
        target_identity_used=False,cyclic_kernel_input=False,source_sha256=source_sha256(),
        input_sha256={k:hashlib.sha256(p.read_bytes()).hexdigest() for k,p in paths.items()},
        source_code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),elapsed_seconds=time.time()-start)
    (ROOT/out).write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2));return result
if __name__=='__main__':certify()
