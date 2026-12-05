"""High-precision compact INPUT flux overlaps for actual source memory.

These are prescribed-input integrals, not nonlinear scattering residues or
an independent full-GR corner certificate. The physical cutoff is retained.
"""
from pathlib import Path
import csv,hashlib,json,time
import mpmath as mp
from p4_time_source import angular_factor
ROOT=Path(__file__).resolve().parents[1]
def chi_second(v,ell,omega,A,width):
 if ell not in (2,4) or width<=0:raise ValueError('registered E input required')
 g=mp.sqrt(mp.mpf((ell-1)*ell*(ell+1)*(ell+2))/2)
 if abs(v)>=6*width:return mp.mpc(0)
 if abs(v)<=5*width:W,Wv,Wvv=mp.mpf(1),mp.mpf(0),mp.mpf(0)
 else:
  s=6-abs(v)/width;b=mp.exp(-1/s);b1=mp.exp(-1/(1-s));W=b/(b+b1)
  Lp=1/s**2+1/(1-s)**2;Lpp=-2/s**3+2/(1-s)**3;sv=-mp.sign(v)/width
  Wv=sv*W*(1-W)*Lp
  Wvv=sv**2*W*(1-W)*((1-2*W)*Lp**2+Lpp)
 a=-v/width**2-1j*omega
 return -A/g*mp.exp(-v*v/(2*width**2)-1j*omega*v)*((a*a-1/width**2)*W+2*a*Wv+Wvv)
def main():
 start=time.monotonic();parameters=ROOT/'data/processed/p4/packet_input_parameters.csv';rows=list(csv.DictReader(parameters.open()));records=[]
 audit_path=ROOT/'data/raw/p4/initial_soft_audit.json';audit=json.loads(audit_path.read_text())
 flux_coeffs={tuple(x['angles']):x['flux_coefficient'] for x in audit['records']}
 for case in ('packet_T2_generic','packet_T1_cancellation'):
  rr=sorted([r for r in rows if r['case']==case],key=lambda r:int(r['slot']))
  for ref in range(3):
   ij=[j for j in range(3) if j!=ref];left,right=(rr[j] for j in ij);angles=(int(left['ell']),int(right['ell']),int(rr[ref]['ell']));values=[]
   for digits in (80,110):
    with mp.workdps(digits):
     A1,A2=mp.mpf(left['A']),mp.mpf(right['A']);w1,w2=mp.mpf(left['omega']),mp.mpf(right['omega']);width=mp.mpf(left['width']);assert width==mp.mpf(right['width'])
     def product(v):return chi_second(v,angles[0],w1,A1,width)*chi_second(v,angles[1],w2,A2,width)
     # All registered phases are zero: the negative-time product is its conjugate.
     positive=mp.quad(product,[0,5*width,mp.mpf('5.5')*width,6*width])
     integral=2*mp.re(positive)
     coeff=mp.mpf(2)/9 if flux_coeffs[angles]=='2/9' else mp.mpf(flux_coeffs[angles])
     gaunt=angular_factor(angles,int(left['m']),int(right['m']));source=gaunt*coeff*integral
     values.append(dict(digits=digits,chi_flux_overlap=mp.nstr(integral,90),source_S2_late=mp.nstr(source,90),finite_hierarchy_static_A=mp.nstr(-2*source,90),angular_factor=mp.nstr(gaunt,90)))
   with mp.workdps(110):change=abs(mp.mpf(values[1]['source_S2_late'])-mp.mpf(values[0]['source_S2_late']))
   record=dict(case=case,reference_slot=ref+1,parents=[int(left['slot']),int(right['slot'])],angles=list(angles),estimates=values,absolute_precision_change=mp.nstr(change,90),error_scope='precision/quadrature convergence estimate only; exact g and decimal prescribed parameters; input machine normalization error separate')
   records.append(record);print(json.dumps(dict(case=case,reference_slot=ref+1,S2_late=values[-1]['source_S2_late'],precision_change=record['absolute_precision_change'])),flush=True)
 out=dict(status='EXECUTED_PRESCRIBED_INPUT_MEMORY_OVERLAPS_NOT_NONLINEAR_RESIDUES',records=records,assumptions='same compact Gaussian/C-infinity window and positive A as preregistered; zero phases; negative-time integral supplied by exact signed reality; no Gaussian-tail or frequency-band substitution',source_input_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in (parameters,audit_path,Path(__file__))},elapsed_seconds=time.monotonic()-start,rigorous_interval=False,full_GR_corner_A_certified=False)
 (ROOT/'data/raw/p4/packet_input_memory.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
