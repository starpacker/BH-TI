"""Full compact INPUT spectra for independent real-frequency packet quadrature.

Gaussian Hermite coordinates are an integration mesh, not a replacement of
the compact input. Quadrature convergence alone does not bound unsampled soft
or spectral tails. Those remain explicit production error-budget obligations.
"""
import argparse,csv,json,hashlib
from pathlib import Path
import numpy as np
from p4_packet_inputs import Packet
ROOT=Path(__file__).resolve().parents[1]
def packets(case):
    if case not in ('packet_T2_generic','packet_T1_cancellation'):raise ValueError('registered development packet required')
    with (ROOT/'data/processed/p4/packet_input_parameters.csv').open() as f:rows=sorted((r for r in csv.DictReader(f) if r['case']==case),key=lambda r:int(r['slot']))
    out=[]
    for r in rows:
        p=Packet(int(r['ell']),float(r['omega']),float(r['width']))
        # Match the exact native input constants used by the PDE worker.
        p.A=float(r['A']);p.g=float(r['g']);out.append(p)
    if len(out)!=3:raise ValueError('three physical inputs required')
    return out
def grid(case,order,spectrum_order=1024):
    if order not in (5,9,13,17):raise ValueError('preregistered frequency quadrature order required')
    p=packets(case);width=p[0].width
    if any(x.width!=width for x in p):raise ValueError('matched registered widths required')
    h,w=np.polynomial.hermite.hermgauss(order);x,y=np.meshgrid(h,h,indexing='ij')
    f1=p[0].omega+(x+y/np.sqrt(3))/width;f2=p[1].omega+(-x+y/np.sqrt(3))/width;f3=-f1-f2
    spectrum=[a.news_spectrum(f,spectrum_order) for a,f in zip(p,(f1,f2,f3))]
    weights=np.outer(w,w)*(2/(np.sqrt(3)*width**2))*np.exp(x*x+y*y)*np.prod(spectrum,axis=0)/(2*np.pi)**2
    return [dict(case=case,order=order,i=i+1,j=j+1,omega1=float(f1[i,j]),omega2=float(f2[i,j]),omega3=float(f3[i,j]),weight_re=float(weights[i,j].real),weight_im=float(weights[i,j].imag)) for i in range(order) for j in range(order)]
def bounded_grid(case,label):
    with (ROOT/'configs/p4_packet_bounded_fd_profiles.csv').open() as f:
        profiles={r['label']:r for r in csv.DictReader(f)}
    if label not in profiles:raise ValueError('registered bounded frequency profile required')
    profile=profiles[label];n=int(profile['order']);half=float(profile['half_width'])
    if n not in (24,32,48) or half not in (.09375,.109375,.125):raise ValueError('bounded profile outside registered hierarchy')
    p=packets(case);x,w=np.polynomial.legendre.leggauss(n)
    f1,f2=np.meshgrid(p[0].omega+half*x,p[1].omega+half*x,indexing='ij');f3=-f1-f2
    spectrum=[a.news_spectrum(f,int(profile['input_order'])) for a,f in zip(p,(f1,f2,f3))]
    weights=half**2*np.outer(w,w)*np.prod(spectrum,axis=0)/(2*np.pi)**2
    if any(np.any(f==0) for f in (f1,f2,f3)):raise ValueError('bounded numerical mesh crosses an exact soft axis')
    return [dict(case=case,order=n,i=i+1,j=j+1,omega1=float(f1[i,j]),omega2=float(f2[i,j]),omega3=float(f3[i,j]),weight_re=float(weights[i,j].real),weight_im=float(weights[i,j].imag)) for i in range(n) for j in range(n)]

def child_grid(case,order,spectrum_order=1024):
    if order not in (5,9,13,17):raise ValueError('preregistered frequency quadrature order required')
    p=packets(case);width=p[0].width;h,w=np.polynomial.hermite.hermgauss(order);records=[]
    for k,(i,j) in enumerate(((1,2),(0,2),(0,1)),1):
        for offset in (-1/64,0.,1/64):
            s=-p[k-1].omega+offset
            wi=p[i].omega+offset/2+h/width;wj=s-wi
            weight=w*np.exp(h*h)*p[i].news_spectrum(wi,spectrum_order)*p[j].news_spectrum(wj,spectrum_order)/(2*np.pi*width)
            for node in range(order):
                records.append(dict(case=case,order=order,reference_slot=k,offset=offset,node=node+1,ell1=p[i].ell,m1=(2,2,-4)[i],ell2=p[j].ell,m2=(2,2,-4)[j],ell_output=p[k-1].ell,omega1=float(wi[node]),omega2=float(wj[node]),output_frequency=s,weight_re=float(weight[node].real),weight_im=float(weight[node].imag)))
    return records
def main():
    p=argparse.ArgumentParser();p.add_argument('case');p.add_argument('order',type=int);p.add_argument('--out',type=Path,required=True);p.add_argument('--children',action='store_true');a=p.parse_args()
    records=(child_grid if a.children else grid)(a.case,a.order)
    with a.out.open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]),lineterminator='\n');w.writeheader();w.writerows(records)
    print(json.dumps(dict(rows=len(records),file=str(a.out),sha256=hashlib.sha256(a.out.read_bytes()).hexdigest(),scope='COMPACT_INPUT_FREQUENCY_GRID_NOT_GR_OUTPUT_OR_TAIL_BOUND')))
if __name__=='__main__':main()
