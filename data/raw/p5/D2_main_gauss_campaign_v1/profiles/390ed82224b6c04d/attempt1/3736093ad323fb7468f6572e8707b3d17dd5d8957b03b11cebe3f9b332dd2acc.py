"""Normalized frequency Taylor fields at certified radial Gauss nodes.

Saved coefficient balls and analytic bounds permit later frequency-cell
refinement without resolving the radial ODE. Exact domains are kept apart
from outward display boxes. No packet coefficient is inferred here.
"""
import argparse,gzip,hashlib,json,time
from pathlib import Path
from flint import acb,arb,acb_series,ctx
from p5_campaign import ROOT
from p5_frequency_jost_taylor import FrequencyState,noise
from p5_frequency_scattering import scattering,coefficient_jet,normalized_range,series_modulus,analytic_remainder
from p3_v9_overlap import polynomial
import p3_v9_jost_certificate as j


def saved_field(jet,analytic_bound,data,saved_degree=16):
    degree=data['degree'];T=data['normalization_parameter_radius'];ctx.cap=degree+1
    bound=series_modulus(jet,degree,T)+analytic_remainder(analytic_bound,degree,T*data['scale']/data['eta'])
    bound=j.up(bound/data['complex_Ain_modulus_lower']);normalized=jet*data['inverse_Ain']
    coefficients=[[normalized[k].real.str(35,more=True),normalized[k].imag.str(35,more=True)] for k in range(saved_degree+1)]
    return dict(coefficients=coefficients,analytic_modulus_bound=str(bound),analytic_parameter_radius=str(T))


def evaluate_saved_field(field,parameter):
    t=arb(parameter);T=arb(field['analytic_parameter_radius']);degree=len(field['coefficients'])-1
    coefficients=[acb(arb(re),arb(im)) for re,im in field['coefficients']]
    error=analytic_remainder(arb(field['analytic_modulus_bound']),degree,abs(t).upper()/T)
    return polynomial(coefficients,acb(t))+noise(error)


class QuadratureState(FrequencyState):
    def segment_enclosure(self,c,r,dr,R,M,Y):
        data=self.normalization;degree=self.degree;ctx.cap=degree+1
        if not dr>0:raise ValueError('quadrature fields must march outward')
        U=lambda x:2*self.L**2*(2*self.L+3)/(3*(self.L*x+3)**2)+2*self.L/(3*x**2)+2/x**3
        n0=normalized_range(coefficient_jet(self,0),self.bound,data)
        p0=normalized_range(coefficient_jet(self,1),2*self.mu*self.bound,data)
        Y0=j.up(j.az(n0)+3*j.az(p0));Rg=R/2
        delta_disk=acb(arb(dr/2,Rg),arb(0,Rg));distance=j.az(delta_disk)
        if not distance<R:raise ArithmeticError('Gauss analytic disk leaves the radial Taylor disk')
        rr_disk=acb(r)+delta_disk;am=1+2/(r-2-R)
        um=2*self.L**2*(2*self.L+3)/(3*(self.L*r+3-self.L*R)**2)+2*self.L/(3*(r-R)**2)+2/(r-R)**3
        t=arb(0,1);W=abs(self.center).upper()+self.scale*abs(t).upper()
        Mreal=j.up(max(3*um,am/3+2*W*am));field_bound=j.up((Mreal*distance).exp()*Y0)
        f_lower=(1-2/rr_disk).abs_lower()
        if not f_lower>0:raise ArithmeticError('complex radial disk includes an unresolved horizon divisor')
        derivative_bound=j.up(field_bound*(arb(1)/3+W)/f_lower)
        w=acb_series([acb(self.center),acb(self.scale)]);nodes=[]
        for node,weight in self.gauss_nodes:
            delta=dr*(1+node)/2;dist=abs(delta).upper();rr=r+delta;f=1-2/rr
            if not delta>0 or not dist<R:raise ArithmeticError('Gauss node outside the real radial Taylor segment')
            dx=abs(delta+2*((rr-2)/(r-2)).log()).upper()
            rem=j.up((M*R).exp()*Y*(dist/R)**len(c[0])/(1-dist/R))
            E=j.up((dist*U(r)/(2*self.mu)+2*arb(2).sqrt()*self.scale*self.rho*dx).exp()*self.error+(2+1/(3*self.mu))*rem)
            B=j.up((dist*U(r)/(2*self.mu)+2*arb(2).sqrt()*self.eta*dx).exp()*self.bound)
            values=[]
            for slot,row in enumerate(c):
                value=acb_series([0])
                for coefficient in reversed(row):value=value*delta+coefficient
                factor=1 if slot==0 else 2*self.mu
                values.append(acb_series([value[k]+noise(factor*E/self.rho**k) for k in range(degree+1)]))
            n,p=values;psi=(p-acb(0,1)*w*n)/f
            Bpsi=j.up(B*(2*self.mu+abs(self.center).upper()+self.eta)/f.lower())
            nodes.append(dict(r=rr.str(80,more=True),weight=(dr*weight/2).str(80,more=True),
                n=saved_field(n,B,data,self.saved_degree),psi=saved_field(psi,Bpsi,data,self.saved_degree)))
        return dict(left=str(r),right=str(r+dr),radial_analytic_radius=str(Rg),
            normalized_n_cauchy_modulus=str(field_bound),normalized_psi_cauchy_modulus=str(derivative_bound),nodes=nodes)


def gauss_profile(data,end=128,gauss=12,saved_degree=16):
    state=QuadratureState.incoming(data['center'],data['scale'],data['ell'],degree=data['degree'],eta=data['eta'])
    state.normalization=data;state.gauss_nodes=[arb.legendre_p_root(gauss,k,weight=True) for k in range(gauss)]
    state.saved_degree=saved_degree;state.L=arb((state.ell-1)*(state.ell+2))/2;panels=[]
    state.advance(end,radial_order=48,max_step='1',max_radius='8',observer=panels.append)
    return panels


def build(center,scale,ell,outdir,degree=28,radius=128,compressed=False):
    outdir=Path(outdir);outdir.mkdir(parents=True,exist_ok=False);ctx.prec=256;start=time.monotonic();bindings={}
    for name in ['src/p5_main_frequency_profiles.py','src/p5_frequency_scattering.py','src/p5_frequency_jost_taylor.py',
        'src/p5_exact_jost_asymptotic.py','src/p3_v9_jost_certificate.py','src/p3_v9_overlap.py']:
        payload=(ROOT/name).read_bytes();digest=hashlib.sha256(payload).hexdigest();bindings[name]=digest
        (outdir/(digest+'.py')).write_bytes(payload)
    data=scattering(center,scale,ell,degree,radius)
    print(json.dumps(dict(stage='actual_scattering_certified',ell=ell,elapsed_seconds=time.monotonic()-start)),flush=True)
    panels=gauss_profile(data)
    T=data['normalization_parameter_radius'];reflection=data['reflection'];saved_degree=16
    Rfield=dict(coefficients=[[reflection[k].real.str(35,more=True),reflection[k].imag.str(35,more=True)] for k in range(saved_degree+1)],
        analytic_modulus_bound=str(data['reflection_analytic_bound']),analytic_parameter_radius=str(T))
    result=dict(status='ACTUAL_NORMALIZED_CANONICAL_FREQUENCY_TAYLOR_GAUSS_FIELDS_NOT_PACKET_COEFFICIENT',
        center_exact=str(data['center'].fmpq()),scale_exact=str(data['scale'].fmpq()),ell=ell,degree=degree,
        saved_degree=saved_degree,coefficient_digits=35,bits=ctx.prec,eta=str(data['eta']),normalization_parameter_radius=str(T),
        complex_Ain_modulus_lower=str(data['complex_Ain_modulus_lower']),master_reflection=Rfield,
        Ain_coefficients=[[data['Ain'][k].real.str(35,more=True),data['Ain'][k].imag.str(35,more=True)] for k in range(degree+1)],
        Ain_analytic_modulus_bound=str(data['Ain_analytic_bound']),
        horizon_endpoint='2.125',exterior_radius=128,scattering_initialization_radius=radius,gauss_order=12,panels=panels,dependencies_sha256=bindings,
        elapsed_seconds=time.monotonic()-start,D2_coefficient_certified=False,scientific_gate_awarded=False)
    payload=(json.dumps(result,separators=(',',':'))+'\n').encode()
    target=outdir/('profile.json.gz' if compressed else 'profile.json')
    with target.open('xb') as h:h.write(gzip.compress(payload,compresslevel=3,mtime=0) if compressed else payload)
    print(json.dumps(dict(stage='normalized_gauss_profile_complete',ell=ell,panels=len(panels),elapsed_seconds=result['elapsed_seconds'])),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--center',required=True);p.add_argument('--scale',required=True)
    p.add_argument('--ell',required=True,type=int);p.add_argument('--outdir',required=True,type=Path)
    p.add_argument('--degree',type=int,default=28);p.add_argument('--radius',type=int,default=128)
    p.add_argument('--compressed',action='store_true')
    a=p.parse_args();build(a.center,a.scale,a.ell,a.outdir,a.degree,a.radius,a.compressed)
