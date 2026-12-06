"""Actual compact packet spectra as rigorous correlated Taylor models."""
import math
from fractions import Fraction
from flint import arb
from p5_frequency_taylor_model import TM
from p5_certified_packet_weights import fourier_data,cell_coefficients
from p5_input_bounds import normalization_interval


def fourier_model(tau,index):
    data=fourier_data()
    if abs(index)>=len(data['records']):raise ValueError('Fourier expansion outside the approved data table')
    center=index*arb.pi()/8;offset=tau-center;coefficients=cell_coefficients(abs(index));result=TM(0)
    sign=-1 if index<0 else 1
    for degree in range(len(coefficients)-1,-1,-1):result=result*offset+coefficients[degree]*sign**degree
    N=len(coefficients);M0=arb(data['base_L1_bound'])
    # The actual window is supported in[-6,6], so this derivative bound
    # holds globally on the REAL Fourier axis, including offsets crossing
    # an approved table cell. The whole compact window is retained.
    error=M0*(6*offset.abs_bound())**N/math.factorial(N)
    return result.with_error(error)


def packet_news_model(frequency,carrier,width,index):
    c=arb(carrier);w=arb(width)
    return normalization_interval(c,w)*w*frequency**2*fourier_model(w*(frequency-c),index)


def convolve_kernel_cell(kernel,frequencies,carriers,width,indices,half_cell_width):
    if sum(map(Fraction,carriers))!=0:raise ValueError('this main-cell chart requires the registered exactly closed carrier triple')
    model=kernel
    for frequency,carrier,index in zip(frequencies,carriers,indices):model*=packet_news_model(frequency,carrier,width,index)
    scale=arb(half_cell_width)**2/(16*arb.pi()**3)
    return model.integral()*scale,model
