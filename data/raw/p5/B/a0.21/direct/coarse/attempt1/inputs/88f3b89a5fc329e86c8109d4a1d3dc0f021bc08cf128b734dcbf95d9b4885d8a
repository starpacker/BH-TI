"""Registered compact physical inputs, not frequency-output synthesis.

Analytic Taylor jets differentiate the prescribed Gaussian/C-infinity window.
Physical E news is g*chi_tt. Its compact primitive fixes the exact zero-DC
condition; normalization uses incoming news alone, never a scattered output.
"""
from functools import lru_cache
import math
import numpy as np


def _exp_series(a):
    out=np.zeros_like(a);out[:,0]=np.exp(a[:,0])
    for n in range(1,a.shape[1]):
        out[:,n]=sum(k*a[:,k]*out[:,n-k] for k in range(1,n+1))/n
    return out


def _bump_series(s,derivative,order):
    out=np.zeros((len(s),order+1),complex)
    # Below this scale every derivative retained here is far below binary64
    # accuracy relevant to the packet; avoid zero times an overflowing jet.
    active=s>1/700
    if np.any(active):
        q=s[active];d=np.broadcast_to(derivative,s.shape)[active]
        a=np.zeros((len(q),order+1),complex)
        for n in range(order+1):a[:,n]=-(-d)**n/q**(n+1)
        out[active]=_exp_series(a)
    return out


def base_derivatives(v,omega,width=64.,order=6):
    if not width>0 or not 0<=order<=8 or not np.isfinite(omega):
        raise ValueError('finite carrier, positive width and derivative order0..8 required')
    original=np.asarray(v,dtype=float);flat=original.reshape(-1)
    if not np.all(np.isfinite(flat)):raise ValueError('nonfinite incoming time')
    a=np.zeros((len(flat),order+1),complex)
    a[:,0]=-flat**2/(2*width**2)-1j*omega*flat
    if order>=1:a[:,1]=-flat/width**2-1j*omega
    if order>=2:a[:,2]=-1/(2*width**2)
    gaussian=_exp_series(a);cutoff=np.zeros_like(a)
    inside=np.abs(flat)<=5*width;cutoff[inside,0]=1
    transition=(np.abs(flat)>5*width)&(np.abs(flat)<6*width)
    if np.any(transition):
        q=flat[transition];s=6-np.abs(q)/width;ds=-np.sign(q)/width
        numerator=_bump_series(s,ds,order);other=_bump_series(1-s,-ds,order)
        denominator=numerator+other;quotient=np.zeros_like(numerator)
        for n in range(order+1):
            value=numerator[:,n].copy()
            for k in range(1,n+1):value-=denominator[:,k]*quotient[:,n-k]
            quotient[:,n]=value/denominator[:,0]
        cutoff[transition]=quotient
    result=np.zeros_like(a)
    for n in range(order+1):
        result[:,n]=sum(gaussian[:,k]*cutoff[:,n-k] for k in range(n+1))*math.factorial(n)
    return result.reshape(original.shape+(order+1,))


@lru_cache(None)
def _gauss(order):
    return np.polynomial.legendre.leggauss(order)


@lru_cache(None)
def _normalization(omega,width):
    x,w=_gauss(512);v=6*width*x
    derivative=base_derivatives(v,omega,width,2)[...,2]
    norm=2*6*width*np.sum(w*np.abs(derivative)**2)
    if not np.isfinite(norm) or norm<=0:raise ValueError('invalid physical input norm')
    return float(norm**(-.5))


class Packet:
    def __init__(self,ell,omega,width=64.):
        if ell not in (2,4):raise ValueError('registered E packet modes are l2/l4')
        self.ell=ell;self.omega=float(omega);self.width=float(width)
        self.g=math.sqrt((ell-1)*ell*(ell+1)*(ell+2)/2)
        self.A=_normalization(abs(self.omega),self.width)

    def chi_derivatives(self,v,order=6):
        return -self.A/self.g*base_derivatives(v,self.omega,self.width,order)

    def news(self,v):
        return self.g*self.chi_derivatives(v,2)[...,2]

    def news_spectrum(self,frequencies,order=1024):
        """Fourier transform of prescribed INPUT only, with exact omega² DC.

        Convention: n_hat(omega)=integral n(v)*exp(+i omega v)dv.
        Compactness makes two integrations by parts boundary-free.
        """
        frequencies=np.asarray(frequencies,dtype=float)
        if not np.all(np.isfinite(frequencies)):raise ValueError('nonfinite input Fourier frequency')
        x,w=_gauss(order);v=6*self.width*x
        base=base_derivatives(v,self.omega,self.width,0)[...,0]
        integral=np.exp(1j*frequencies.reshape(-1,1)*v)@(w*base)*(6*self.width)
        out=self.A*frequencies.reshape(-1)**2*integral
        return out.reshape(frequencies.shape)


def validate_registered_inputs(out):
    import json,hashlib,time,yaml
    from pathlib import Path
    root=Path(__file__).resolve().parents[1];config=root/'configs/validation.yaml'
    spec=yaml.safe_load(config.read_text())['independent_packet_PDE_v1']
    start=time.monotonic();records=[];x,w=_gauss(1024);v=384*x
    pair=lambda z:[float(np.real(z)),float(np.imag(z))]
    for case in spec['cases']:
        for mode in case['modes']:
            parity,ell,magnetic,omega=mode
            if parity!='E':raise ValueError('registered input builder requires E normalization')
            packet=Packet(ell,float(omega));news=packet.news(v)
            energy=float(2*384*np.sum(w*np.abs(news)**2));dc=384*np.sum(w*news)
            if abs(energy-1)>1e-10 or abs(dc)>1e-11:raise ValueError('physical compact input norm/DC check failed')
            frequencies=packet.omega+np.array([-6/64,0.,6/64])
            coarse=packet.news_spectrum(frequencies,512);fine=packet.news_spectrum(frequencies,1024)
            times=np.array([-384.,-352.,-128.,0.,128.,352.,384.]);derivatives=packet.chi_derivatives(times,6)
            records.append(dict(case=case['id'],mode=mode,g=packet.g,A=packet.A,energy_at1024=energy,
                news_dc_quadrature=pair(dc),news_spectrum_zero=pair(packet.news_spectrum(np.array([0.]))[0]),
                sample_times=times.tolist(),chi_derivatives=[[pair(z) for z in row] for row in derivatives],
                Fourier_frequencies=frequencies.tolist(),news_Fourier_at1024=[pair(z) for z in fine],
                Fourier512_1024_absolute_difference=[float(abs(z)) for z in coarse-fine]))
            print(json.dumps(dict(case=case['id'],ell=ell,omega=omega,energy=energy,absolute_dc=float(abs(dc)))),flush=True)
    result=dict(status='VALIDATED_COMPACT_PHYSICAL_INPUTS_NOT_EVOLVED_GR_OUTPUTS',records=records,
                config_sha256=hashlib.sha256(config.read_bytes()).hexdigest(),input_builder_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                timing_seconds=time.monotonic()-start,source_or_output_Fourier_synthesis=False)
    Path(out).write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--out',default='data/raw/p4/packet_input_validation.json')
    validate_registered_inputs(p.parse_args().out)
