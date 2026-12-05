"""Exact on-shell horizon-regular form of the COMPLETE published EEE source.

Coordinate pullback: T=t+x-r. Parent PDE identities, not deleted source terms,
remove r=2 coordinate poles. All auxiliary horizon filters are retarded with
zero past data. This compiler alone is not an independent GR evolution.
"""
from functools import lru_cache
from pathlib import Path
import importlib.util
import sympy as sp
import mpmath as mp
from sympy.polys.fields import field
from p3_v9_source import source_sha256,PINNED_SHA256
from p4_time_radial_source import compile_radial,RADIAL


def _algebra():
    path=Path(__file__).with_name('p3_v9_tail_identity.py')
    spec=importlib.util.spec_from_file_location('_p4_ks_exact',path)
    t=importlib.util.module_from_spec(spec);spec.loader.exec_module(t)
    t.FIELD,t.u,t.v,r=field('u,v,r',t.ALG);t.RING=t.FIELD.ring
    t.PU,t.PV,pr=t.RING.gens;t.PW=t.PU+t.PV;t.ZERO=t.RING.zero;t.ONE=t.RING.one
    h1=t.FIELD.from_expr(1-4*sp.I*sp.Symbol('u'));h2=t.FIELD.from_expr(1-4*sp.I*sp.Symbol('v'))
    assert h1.denom==t.ONE and h2.denom==t.ONE
    t.FACTORS=[t.PU,t.PV,t.PW,pr,pr-2,2*pr+3,3*pr+1,h1.numer,h2.numer]
    t.convert=t.Localized.cast;t.square_root.cache_clear()
    return t,t.convert(t.u),t.convert(t.v),t.convert(r),t.convert(sp.I)


@lru_cache(None)
def compile_ks(angles):
    angles=tuple(angles)
    if source_sha256()!=PINNED_SHA256:raise RuntimeError('complete source pin changed')
    original=compile_radial(angles)
    t,u,v,r,I=_algebra();C=t.convert
    M={(a,b):C(0) for a in (0,1) for b in (0,1)}
    for op in original:
        value=C(op['coefficient'])*(-I*u)**op['parent1_order']*(-I*v)**op['parent2_order']*(-I*(u+v))**(-op['output_primitive'])
        key=op['basis1'],op['basis2'];M[key]=M[key]+value
    f=(r-2)/r;k1=-2*I*u/(r-2);k2=-2*I*v/(r-2)
    E={(0,0):(M[0,0]+k2*M[0,1]+k1*M[1,0]+k1*k2*M[1,1])/f,
       (0,1):(M[0,1]+k1*M[1,1])/f,(1,0):(M[1,0]+k2*M[1,1])/f,(1,1):M[1,1]/f}
    UH=lambda ell:C(sp.Rational(27 if ell==2 else 121,28))
    A1=-I*u+2*UH(angles[0])/(1-4*I*u)
    A2=-I*v+2*UH(angles[1])/(1-4*I*v)
    T={(0,0):E[0,0]+A2*E[0,1]+A1*E[1,0]+A1*A2*E[1,1],
       (0,1):f*(E[0,1]+A1*E[1,1]),(1,0):f*(E[1,0]+A2*E[1,1]),(1,1):f*f*E[1,1]}
    raw_poles=[E[key].exponents[4] for key in ((0,0),(0,1),(1,0),(1,1))]
    regular_poles=[T[key].exponents[4] for key in ((0,0),(0,1),(1,0),(1,1))]
    if any(regular_poles):raise ValueError('full-source horizon pole did not cancel exactly')
    operators=[]
    for (basis1,basis2),value in T.items():
        a,b,c,dr,dy,dl2,dl4,h1,h2=value.exponents
        if dy or h1>1 or h2>1 or (basis1 and h1) or (basis2 and h2):
            raise ValueError('unsupported auxiliary-filter structure; no term may be dropped')
        denominator=RADIAL**dr*(2*RADIAL+3)**dl2*(3*RADIAL+1)**dl4
        grouped={}
        for (p,q,k),coefficient in sorted(value.numer.items()):
            n1,n2=p-a,q-b
            coefficient=sp.simplify(t.ALG.to_sympy(coefficient)*sp.I**(n1+n2-c))
            if sp.im(coefficient)!=0:raise ValueError('KS time coefficient is not exactly real')
            grouped[n1,n2]=grouped.get((n1,n2),sp.S.Zero)+coefficient*RADIAL**k
        for (n1,n2),numerator in sorted(grouped.items()):
            operators.append(dict(basis1=basis1,basis2=basis2,parent1_order=n1,parent2_order=n2,
                parent1_horizon_filter=h1,parent2_horizon_filter=h2,output_primitive=c,
                coefficient=numerator/denominator))
    return dict(operators=tuple(operators),_localized=T,_algebra=t,certificate=dict(status='EXACT_KS_SOURCE_POLE_REMOVAL',angles=angles,
        raw_r2_pole_orders=raw_poles,regularized_r2_pole_orders=regular_poles,
        source_sha256=source_sha256(),physical_basis='Phi, zeta=(1/2+2*dT)^(-1) G[Phi]; zero past constants'))


def potential_u(r,ell):
    L=mp.mpf((ell-1)*(ell+2))/2
    return 2*L**2*(2*L+3)/(3*(L*r+3)**2)+2*L/(3*r*r)+2/r**3


def zeta_on_homogeneous_parent(z,ell,r,phi,radial):
    """Independent local parent-PDE evaluation of the new physical basis."""
    f=1-2/r;beta=2/r;fp=2/r**2;bp=-fp;U=potential_u(r,ell)
    second=-((fp-2j*beta*z)*radial+((1+beta)*z*z-1j*bp*z-U)*phi)/f
    UH=mp.mpf(27 if ell==2 else 121)/28
    a=(r+2)/(2*r);c=(U-UH)/f
    G=-second-2j*z*radial+a*(radial+1j*z*phi)+z*z*phi+c*phi
    return G/(mp.mpf('.5')-2j*z)


def evaluate_frequency(operators,u,v,phi1,zeta1,phi2,zeta2,radius):
    r=sp.Rational(str(radius));left=(phi1,zeta1);right=(phi2,zeta2);out=mp.mpc(0)
    for t in operators:
        c=mp.mpf(str(sp.N(t['coefficient'].subs(RADIAL,r),mp.mp.dps+10)))
        out+=c*(-1j*u)**t['parent1_order']*(-1j*v)**t['parent2_order']*(-1j*(u+v))**(-t['output_primitive'])*left[t['basis1']]*right[t['basis2']]/((1-4j*u)**t['parent1_horizon_filter']*(1-4j*v)**t['parent2_horizon_filter'])
    return out


def main():
    """Regenerate exact source certificates and executable operator inventory."""
    import argparse,json,hashlib,sys
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    records=[]
    for angles in ((2,2,4),(2,4,2),(4,2,2)):
        compiled=compile_ks(angles)
        operators=[dict(op,coefficient=str(op['coefficient'])) for op in compiled['operators']]
        records.append(dict(certificate=compiled['certificate'],operators=operators,
            operator_count=len(operators),
            maximum_parent_order=max(max(op['parent1_order'],op['parent2_order']) for op in operators),
            minimum_parent_order=min(min(op['parent1_order'],op['parent2_order']) for op in operators)))
    inputs=[Path(__file__),Path(__file__).with_name('p4_time_radial_source.py'),
            Path(__file__).with_name('p3_v9_tail_identity.py'),Path(__file__).with_name('p3_v9_source.py')]
    payload=dict(status='EXACT_ON_SHELL_COMPLETE_SOURCE_COMPILER_NOT_PDE_VALIDATION',
        coordinate='T=t+x-r',source_sha256=source_sha256(),
        auxiliary_data='All causal auxiliary filters have zero past constants; not independent physical fields',
        input_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
        software=dict(python=sys.version,sympy=sp.__version__,mpmath=mp.__version__),records=records)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(payload,indent=2)+'\n')
    print(json.dumps(dict(status=payload['status'],out=str(args.out),
        inventory=[{k:r[k] for k in ('operator_count','maximum_parent_order','minimum_parent_order')} for r in records]),indent=2))

if __name__=='__main__':main()
