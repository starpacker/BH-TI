"""Arb compact INPUT spectra and numerical-partition weights at saved nodes.

Reuses the approved exact-input Fourier certificate. This certifies neither
the saved GR kernel samples nor the continuum frequency quadrature.
"""
import hashlib,json,math
from functools import lru_cache
from fractions import Fraction
from flint import arb
from p5_campaign import ROOT
from p5_input_bounds import normalization_interval


def binary(x):
    n,d=float(x).as_integer_ratio();return arb(n)/d


@lru_cache(None)
def fourier_data():
    name='data/raw/p4/input_fourier_envelope/fourier_attempt2/fourier.json'
    path=ROOT/name;baseline=json.loads((ROOT/'reports/phase_05/approved_baseline_sha256.json').read_text())['files']
    if hashlib.sha256(path.read_bytes()).hexdigest()!=baseline[name]:raise ValueError('approved input Fourier certificate changed')
    data=json.loads(path.read_text())
    derivative=ROOT/'data/raw/p4/input_fourier_envelope/attempt3/derivatives.json'
    if hashlib.sha256(derivative.read_bytes()).hexdigest()!=data['derivatives_sha256']:raise ValueError('input derivative dependency changed')
    data['base_L1_bound']=int(json.loads(derivative.read_text())['bounds'][0]['strict_integer_bound'])
    return data


@lru_cache(None)
def cell_coefficients(index):return tuple(arb(x) for x in fourier_data()['records'][index]['coefficient_balls'])


def input_fourier(tau):
    tau=abs(arb(tau));step=arb.pi()/8;H=step/2;data=fourier_data()
    first=max(0,int(float(tau.lower()/step)+.5)-1)
    last=int(float(tau.upper()/step)+.5)+1;values=[]
    for index in range(first,last+1):
        if index>=len(data['records']):raise ValueError('point Fourier interpolator beyond approved table')
        center=index*step;cell=arb(center.mid(),(H+center.rad()).upper())
        lo=max(tau.lower(),cell.lower());hi=min(tau.upper(),cell.upper())
        if lo>hi:continue
        interval=lo.union(hi)-center;coeff=cell_coefficients(index);v=coeff[-1]
        for c in reversed(coeff[:-1]):v=v*interval+c
        # Cell endpoints are represented outward. Recompute the real Taylor
        # remainder at the actually enclosed |offset|, so even a rounded cell
        # boundary never relies on an unsupported smaller radius.
        error=arb(data['base_L1_bound'])*(6*abs(interval).upper())**len(coeff)/math.factorial(len(coeff))
        v+=arb(0,error.upper());values.append(v)
    if not values:raise ArithmeticError('input Fourier cell coverage missing')
    out=values[0]
    for v in values[1:]:out=out.union(v)
    return out


def spectrum(omega,carrier,width):
    omega=arb(omega);carrier=arb(carrier);width=arb(width)
    return normalization_interval(carrier,width)*omega*omega*width*input_fourier(width*(omega-carrier))


def step(x):
    if x<=0:return arb(0)
    if x>=1:return arb(1)
    if not x>0 or not x<1:raise ArithmeticError('uncertain cutoff support boundary')
    a=(-1/x).exp();b=(-1/(1-x)).exp();return a/(a+b)


def partition(fs,centers,width,outer):
    c=[step(outer-abs(width*(f-o))) for f,o in zip(fs,centers)]
    d1=step((abs(fs[0])-arb(1)/200)/(arb(1)/200))
    d2=step((abs(fs[1])-arb(1)/200)/(arb(1)/200))
    return [c[0]*c[1],(1-c[0])*c[1]*c[2]*d1,c[0]*(1-c[1])*c[2]*d2]
