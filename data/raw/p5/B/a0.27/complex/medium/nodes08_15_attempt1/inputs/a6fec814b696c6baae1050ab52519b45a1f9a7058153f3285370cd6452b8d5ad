"""Physical E-news and complex carrier checks of independently evolved parents.

The output is differentiated in time; no frequency scattered solution is
synthesized. This is linear qualification, never the quadratic packet gate.
"""
import ast,csv,hashlib,json,re
from pathlib import Path
import numpy as np
from scipy.integrate import simpson
from scipy.interpolate import CubicSpline
from p4_packet_inputs import Packet
from p4_linear_packet_jobs import INPUTS
ROOT=Path(__file__).resolve().parents[1]
PARENTS=(('packet_T2_generic',1),('packet_T2_generic',2),('packet_T2_generic',3),('packet_T1_cancellation',1),('packet_T1_cancellation',3))
PROFILES={'coarse':(1.5,200.,.5,.1,3,.025,400.),'medium':(1.5,200.,.25,.05,3,.025,400.),'fine':(1.5,200.,.125,.025,3,.025,400.),'boundary_outer':(1.5,400.,.125,.025,3,.025,400.),'boundary_inner':(1.25,200.,.125,.025,3,.025,400.),'order2':(1.5,200.,.125,.025,2,.025,400.),'order4':(1.5,200.,.125,.025,4,.025,400.),'primitive_fine':(1.5,200.,.125,.025,3,.0125,400.),'time_extended':(1.5,200.,.125,.025,3,.025,640.)}
def pair(z):return [float(np.real(z)),float(np.imag(z))]
def time_derivative(t,y):
 t=np.asarray(t,dtype=float);y=np.asarray(y,dtype=complex)
 if t.ndim!=1 or y.shape!=t.shape or len(t)<6 or not np.all(np.isfinite(t)) or not np.all(np.isfinite(y)) or np.any(np.diff(t)<=0):raise ValueError('finite, strictly ordered time history required')
 h=float(np.median(np.diff(t)));out=np.empty_like(y)
 if np.max(abs(np.diff(t)[:-1]-h))>1e-8*h:raise ValueError('unregistered irregular time grid')
 out[2:-3]=(y[:-5]-8*y[1:-4]+8*y[3:-2]-y[4:-1])/(12*h)
 for j in (0,1,len(t)-3,len(t)-2,len(t)-1):
  indices=np.arange(max(0,min(j-2,len(t)-5)),max(0,min(j-2,len(t)-5))+5)
  delta=(t[indices]-t[j])/h;matrix=np.vstack([delta**k for k in range(5)]);rhs=np.array([0,1/h,0,0,0])
  out[j]=np.linalg.solve(matrix,rhs)@y[indices]
 return out

def window_integral(t,y,a,b):
 if t[0]>a or t[-1]<b-1e-8:raise ValueError('incomplete physical time window')
 b=min(b,t[-1]);interp=CubicSpline(t,y);mask=(t>a)&(t<b)
 times=np.r_[a,t[mask],b];values=np.r_[interp(a),y[mask],interp(b)]
 value=simpson(values,x=times);variation=abs(value-np.trapezoid(values,times))
 return value,float(variation)

def analyze(case,slot,label):
 if (case,slot) not in PARENTS or label not in PROFILES:raise ValueError('unregistered physical input/profile')
 p=ROOT/f'data/raw/p4/linear_packet_{case}_slot{slot}_{label}'
 resources=Path(str(p)+'_resources.json');metadata=Path(str(p)+'_metadata.txt');wave=Path(str(p)+'_wave.csv')
 r=json.loads(resources.read_text())
 if not isinstance(r,dict) or r.get('returncode')!=0:raise ValueError('nonterminal/failed PDE attempt')
 required=set(INPUTS)
 if not isinstance(r.get('input_sha256'),dict) or not isinstance(r.get('archived_inputs'),dict) or set(r['input_sha256'])!=required or set(r['archived_inputs'])!=required:raise ValueError('incomplete worker provenance map')
 expected_command=['/liuyutian/BH_TI/tools/julia-1.12.4/bin/julia','--startup-file=no','src/jl/p4_linear_packet_run.jl',case,label,str(slot)]
 if r.get('command')!=expected_command:raise ValueError('unregistered worker command')
 for name,digest in r['input_sha256'].items():
  location=r['archived_inputs'][name]
  if not isinstance(digest,str) or re.fullmatch('[0-9a-f]{64}',digest) is None or not isinstance(location,str):raise ValueError('invalid worker provenance fields')
  archived=ROOT/location
  if not archived.resolve().is_relative_to((ROOT/'data/raw/p4/linear_packet_source_versions').resolve()) or not archived.is_file() or hashlib.sha256(archived.read_bytes()).hexdigest()!=digest:raise ValueError('worker source provenance mismatch')
 text=metadata.read_text()
 if 'no_frequency_scattered_output_input=true' not in text or 'no_quadratic_source_evolved=true' not in text:raise ValueError('invalid physical scope metadata')
 registered=next(row for row in csv.DictReader((ROOT/r['archived_inputs']['data/processed/p4/packet_input_parameters.csv']).open()) if row['case']==case and int(row['slot'])==slot)
 ell=int(registered['ell']);omega=float(registered['omega']);A=float(registered['A']);g=float(registered['g']);width=float(registered['width'])
 if width!=64.:raise ValueError('unregistered physical input width')
 if f'case={case} slot={slot} label={label} ell={ell} omega={omega} A={A} width={width} g={g}' not in text:raise ValueError('physical input metadata mismatch')
 match=re.search(r'profile=(\([^\n]+?\)) steps=',text)
 if match is None or tuple(ast.literal_eval(match[1]))!=PROFILES[label]:raise ValueError('unregistered numerical profile')
 for name,digest in r['input_sha256'].items():
  if f'{name} sha256={digest}' not in text:raise ValueError('resource/worker provenance mismatch')
 data=np.genfromtxt(wave,delimiter=',',names=True)
 if not all(np.all(np.isfinite(data[name])) for name in data.dtype.names):raise ValueError('nonfinite PDE waveform')
 u=data['u'];Gp=data['Gchiprime_re']+1j*data['Gchiprime_im'];R=PROFILES[label][1]
 offset=R-2*(R+2*np.log(R/2-1))
 if np.max(abs(data['T']+offset-u))>1e-10:raise ValueError('wrong retarded extraction clock')
 news=g*time_derivative(u,Gp);a,b=-384.,PROFILES[label][-1];phase=np.exp(1j*omega*u)
 input_packet=Packet(ell,omega,width=width)
 if abs(input_packet.A-A)>1e-13*A or abs(input_packet.g-g)>1e-13*g:raise ValueError('physical unit-news normalization mismatch')
 inputFT=input_packet.news_spectrum(np.array([omega]),1024)[0]
 input_coarse=input_packet.news_spectrum(np.array([omega]),512)[0]
 integral,qvariation=window_integral(u,news*phase,a,b);carrier=integral/inputFT
 primitive_integral,pvariation=window_integral(u,Gp*phase,a,b)
 ip=CubicSpline(u,Gp);boundary=g*(ip(b)*np.exp(1j*omega*b)-ip(a)*np.exp(1j*omega*a))
 ibp=(boundary-1j*omega*g*primitive_integral)/inputFT
 rows=list(csv.DictReader((ROOT/'data/raw/p4/linear_fine.csv').open()))
 reference=next(row for row in rows if int(row['ell'])==ell and float(row['omega'])==omega and row['parity']=='even')
 ref=complex(float(reference['R_re']),float(reference['R_im']))
 energy,evariation=window_integral(u,2*abs(news)**2,a,b)
 return dict(case=case,slot=slot,label=label,ell=ell,omega=omega,
  carrier_R=pair(carrier),stationary_R=pair(ref),relative_complex_discrepancy=abs(carrier-ref)/abs(ref),
  magnitude_relative_discrepancy=abs(abs(carrier)-abs(ref))/abs(ref),phase_discrepancy_rad=float(abs(np.angle(carrier/ref))),
  outgoing_real_mode_energy=float(energy),news_Fourier_quadrature_variation=qvariation/abs(inputFT),
  output_differentiation_IBP_relative_difference=abs(carrier-ibp)/abs(ref),
  primitive_Fourier_quadrature_variation=float(abs(omega*g)*pvariation/abs(inputFT)),
  input_Fourier512_1024_relative_difference=abs(inputFT-input_coarse)/abs(inputFT),
  output_window_DC_from_endpoint=pair(g*(ip(b)-ip(a))),energy_quadrature_variation=evariation,
  physical_news_map='n_out=g*dT(Gchi_prime); corrected leading coefficient, no fitted phase/amplitude',
  scope='independent linear parent only; no mixed quadratic news or cubic absorption',
  input_sha256={str(f.relative_to(ROOT)):hashlib.sha256(f.read_bytes()).hexdigest() for f in (resources,metadata,wave)})

def main():
 records=[]
 for case,slot in PARENTS:
  for label in PROFILES:
   p=ROOT/f'data/raw/p4/linear_packet_{case}_slot{slot}_{label}_resources.json'
   if p.exists():records.append(analyze(case,slot,label))
 comparisons=[]
 for case,slot in PARENTS:
  rows={r['label']:r for r in records if r['case']==case and r['slot']==slot}
  if 'fine' not in rows:continue
  fine=complex(*rows['fine']['carrier_R']);variations={label:abs(complex(*r['carrier_R'])-fine) for label,r in rows.items() if label!='fine'}
  comparisons.append(dict(case=case,slot=slot,absolute_carrier_variations=variations,
   scope='empirical independent controls; not an interval bound or quadratic gate'))
 out=dict(status='EXECUTED_INDEPENDENT_LINEAR_PACKET_QUALIFICATION',quadratic_packet_gate_pass=False,
  duplicate_parent_alias={'packet_T1_cancellation_slot2':'packet_T2_generic_slot1; identical prescribed physical linear input, reused explicitly'},
  records=records,comparisons=comparisons,
  assumptions='finite asymptotic linear boundary; empirical spatial/temporal/radius/order/primitive/time-window errors; no nonlinear exterior approximation justified here',
  reference_sha256=hashlib.sha256((ROOT/'data/raw/p4/linear_fine.csv').read_bytes()).hexdigest(),
  analysis_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
 dest=ROOT/'data/raw/p4/linear_packet_qualification.json';dest.write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(dict(status=out['status'],records=len(records),maximum_relative_carrier_discrepancy=max(r['relative_complex_discrepancy'] for r in records)),indent=2))
if __name__=='__main__':main()
