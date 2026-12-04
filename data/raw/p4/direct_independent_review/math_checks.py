"""Independent direct-residue algebra and recorded-variant containment audit."""
from pathlib import Path
import json,sys,hashlib
import sympy as s
from flint import acb,arb,ctx
from p3_v9_overlap import parse_acb_ball
import p4_direct_certificate as dc
ctx.prec=384
root=Path(__file__).resolve().parents[4];out=Path(__file__).resolve().parent
cert=json.loads((root/'data/raw/p4/direct_residue_certificate.json').read_text())
tail=json.loads((root/'data/raw/p4/overlap_tail_refined.json').read_text())
B=parse_acb_ball(cert['physical_B_residue']);ov=parse_acb_ball(cert['source_overlap'])
z,a,b,Ao,Ip,Dp,Aa,Ab=s.symbols('z a b Ao Ip Dp Aa Ab',nonzero=True)
g2=s.sqrt(s.factorial(4)/(2*s.factorial(0)));g4=s.sqrt(s.factorial(6)/(2*s.factorial(2)))
master=Ao*Ip/Dp;J1=-s.I*a*g2*Aa;J2=-s.I*b*g2*Ab
derived=s.cancel((-s.I*(a+b)*g4*master)/(2*J1*J2))
assert s.simplify(derived-s.I*s.sqrt(5)*(a+b)*Ao*Ip/(4*a*b*Aa*Ab*Dp))==0
rows=[]
for name in ('coarse','medium','fine','boundary'):
    path=root/f'data/raw/p4/direct_residue_{name}.json';r=json.loads(path.read_text())
    pair=lambda key:acb(*[arb(x) for x in r[key]])
    val=pair('physical_B_residue');overlap=pair('full_source_overlap')
    rows.append({'variant':name,'physical_B_inside_rectangle':B.contains(val),
       'overlap_inside_rectangle':ov.contains(overlap),
       'physical_B_distance_to_interval_midpoint':str(abs(val-acb(B.real.mid(),B.imag.mid()))),
       'derivative_inside_sharp_derivative_rectangle':parse_acb_ball(cert['determinant_derivative']).contains(pair('Dprime')),
       'data_sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
assert not rows[0]['overlap_inside_rectangle']
assert all(r['physical_B_inside_rectangle'] and r['overlap_inside_rectangle'] for r in rows[1:])
fields=json.loads((root/'data/raw/p3/v9/overlap_finite_T80_fields.json').read_text())
linear=json.loads((root/'data/raw/p4/actual_conditioning.json').read_text())
assert fields['q_box']==tail['q_box']==linear['q_box']
assert fields['a'].startswith('0.250000')
for info,Ain in zip(tail['parents'].values(),cert['parent_Ain']):
    gamma=parse_acb_ball(info['gamma_at_T']);radius=arb(info['gamma_tail_variation_upper'])
    expected=gamma+acb(arb(0,radius),arb(0,radius));assert parse_acb_ball(Ain).overlaps(expected)
roundtrip=(B.real.rad()+B.imag.rad())/abs(B).lower()
assert roundtrip<arb('1.588e-8')
result={'symbolically_derived_formula':str(derived),'g2':str(g2),'g4':str(g4),
    'recorded_variants':rows,'all_actual_q_boxes_equal':True,
    'published_B_relative_rectangle_radius':str(roundtrip),'python':sys.version,
    'sympy_version':s.__version__,'source_code_sha256':hashlib.sha256(Path(dc.__file__).read_bytes()).hexdigest()}
(out/'math_checks.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
