"""Frozen exact D2 histories; interval seed is never identified with the exact root."""
import argparse,hashlib,json,cmath,math
from pathlib import Path
from flint import acb,arb,ctx
from p5_campaign import ROOT,load_registration
from p3_v9_jost_certificate import az

LABELS=['f1','f2','f12','f122'];REG='129dd04e8d224dac4bb8b8831b17540f6f5eeb02'

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def read(path):return json.loads(Path(path).read_text())

def difference(coefficients,x,y):
    rates=[x,y,x-y,x-2*y];v=acb(0);error=arb(0)
    for key,t in zip(LABELS,rates):
        c=coefficients[key];z=acb(arb(c['center_real']),arb(c['center_imag']));e=(acb(0,1)*t).exp()-1
        v+=z*e;error+=2*arb(c['radius_upper']).upper()*az(e)
    return 2*v.real+arb(0,error.upper())


def build_freeze():
    ctx.prec=384;config=load_registration(ROOT,REG)
    cp=ROOT/'data/raw/p5/D2_complete_coefficients_v1/certificate.json';gp=ROOT/'data/raw/p5/D2_coefficient_regular_point_v1/certificate.json'
    ip=ROOT/'data/raw/p5/D2/input_invariant_certificate.json';c=read(cp);g=read(gp);inv=read(ip)
    if not c['all_four_D2_coefficients_completed'] or not c['nonzero_main_coefficients']:raise ValueError('complete exact continuum coefficient disks required')
    if g['coefficient_certificate_sha256']!=sha(cp) or g['selected_regular_grid_indices']!=[0,0]:raise ValueError('frozen coefficient/grid lineage changed')
    if not inv['cosine_matrix_strict_diagonal_dominance'] or not inv['sine_matrix_strict_diagonal_dominance']:raise ValueError('input nonisometry proof missing')
    selected=next(s for s in g['steps'] if s['certified'])
    if selected['displacement']!='pi/2048' or config['experiment_D2']['width']!=96:raise ValueError('registered curve selection changed')
    h=arb.pi()/2048;r=arb(selected['vertical_radius']).lower();m=arb(selected['Fy_path_modulus_lower']).lower();co=c['coefficients']
    # Float Newton supplies only a simulation seed. The exact physical root
    # is the unique root already certified on the full lifted rectangle.
    z={k:complex(float(arb(v['center_real']).mid()),float(arb(v['center_imag']).mid())) for k,v in co.items()};hf=math.pi/2048;y=0.
    for _ in range(12):
        rates=[hf,y,hf-y,hf-2*y];v=2*sum(z[k]*(cmath.exp(1j*t)-1) for k,t in zip(LABELS,rates)).real
        dv=2*(1j*z['f2']*cmath.exp(1j*y)-1j*z['f12']*cmath.exp(1j*(hf-y))-2j*z['f122']*cmath.exp(1j*(hf-2*y))).real
        if abs(dv)<1e-12:raise ValueError('seed Newton unresolved')
        y-=v/dv
    seed=arb(y);D=difference(co,h,seed);E=abs(D).upper();eta=(E/m).upper()
    if not abs(seed).upper()+eta<r.lower():raise ValueError('root phase enclosure not contained in certified rectangle')
    # Improve the derivative lower bound only on an already proved root
    # enclosure, preserving the same exact root at every step.
    for _ in range(4):
        local=(arb(g['Fy_modulus_lower']).lower()-arb(g['A']).upper()*h.upper()-arb(g['B']).upper()*(abs(seed).upper()+eta)).lower()
        if not local>0:raise ValueError('root derivative enclosure lost')
        eta=min(eta,(E/local).upper())
    if not abs(D).upper()<arb(config['acceptance']['C_D2_zero_abs_max']):raise ValueError('midpoint difference exceeds original absolute threshold')
    return dict(status='FROZEN_EXACT_D2_EQUAL_CUBIC_ABSORPTION_HISTORIES_NOT_WAVEFORM_ACCEPTANCE',
        preregistration=REG,width=96,history_A=dict(Phi1_exact='0',Phi2_exact='0'),
        history_B=dict(Phi1_exact='pi/2048',Phi2_exact='unique root y in the certified lift (-r,r) of exact full-GR F(pi/2048,y)-F(0,0)=0',
            root_isolation_radius=str(r),root_isolation_radius_exact_dyadic=list(map(str,r.man_exp())),
            Phi1_simulation_seed=arb(hf).str(100,more=True),Phi1_phase_radius_upper=abs(h-arb(hf)).upper().str(100,more=True),Phi2_simulation_seed=seed.str(100,more=True),Phi2_phase_radius_upper=eta.str(100,more=True),
            Phi2_root_enclosure=str(arb(seed.mid(),eta)),root_definition_uses_actual_coefficients_not_disk_centers=True),
        midpoint_absorption_difference_enclosure=difference(co,arb(hf),seed).str(100,more=True),midpoint_absorption_difference_upper=abs(difference(co,arb(hf),seed)).upper().str(100,more=True),
        exact_A2_equality_proved=True,exact_A3_equality_proved=True,exact_incident_energy_equality_proved=True,
        nonisometry='The unchanged exact compact-input invariant certificate separates every distinct phase pair modulo2pi. Phi1 displacement pi/2048 is nonzero independently of the unknown exact Phi2.',
        phase_rounding_scope='The simulation seed is NOT the exact root. Independent outgoing-waveform errors must include the saved phase-radius uncertainty; the common-coefficient absorption difference enclosure is propagated separately.',
        evidence_sha256={str(p.relative_to(ROOT)):sha(p) for p in [cp,gp,ip,ROOT/'configs/p5_preregister.yaml']},
        implementation_sha256=sha(__file__),independent_waveform_confirmed=False,scientific_gate_awarded=False,
        equality_scope='Incident energy,A2,and cubic coefficient A3 only; not exact finite-amplitude entropy or all higher-order observables.')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);a=p.parse_args();r=build_freeze()
    with a.out.open('x') as h:json.dump(r,h,indent=2);h.write('\n')
    print(json.dumps(r,indent=2))
