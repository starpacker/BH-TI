"""Actual matched linear PDE carrier checks; no nonlinear/P4.5 acceptance."""
from pathlib import Path
import ast,csv,hashlib,json,re
import numpy as np
from p4_matched_packet_jobs import INPUTS
from p4_linear_packet_analysis import time_derivative,window_integral,pair
from p4_packet_inputs import Packet
ROOT=Path(__file__).resolve().parents[1]
PROBES=(('packet_T2_generic',3),('packet_T1_cancellation',1))
PROFILES={'coarse':(1.5,200.,.5,1600,.1,4,.025,20.,400.),'medium':(1.5,200.,.25,3200,.05,4,.025,20.,400.),'fine':(1.5,200.,.125,6400,.025,4,.025,20.,400.),'initial_order5':(1.5,200.,.125,6400,.025,5,.025,20.,400.),'initial_order6':(1.5,200.,.125,6400,.025,6,.025,20.,400.),'initial_margin60':(1.5,200.,.125,6400,.025,4,.025,60.,400.),'primitive_half':(1.5,200.,.125,6400,.025,4,.0125,20.,400.),'time_extended':(1.5,200.,.125,6400,.025,4,.025,20.,640.)}
def validate_resource(r,case,slot,label):
 if (case,slot) not in PROBES or label not in PROFILES:raise ValueError('unregistered matched physical probe')
 if not isinstance(r,dict) or r.get('returncode')!=0:raise ValueError('failed/nonterminal matched attempt')
 if not isinstance(r.get('input_sha256'),dict) or not isinstance(r.get('archived_inputs'),dict) or set(r['input_sha256'])!=set(INPUTS) or set(r['archived_inputs'])!=set(INPUTS):raise ValueError('incomplete matched provenance')
 expected=['/liuyutian/BH_TI/tools/julia-1.12.4/bin/julia','--startup-file=no','src/jl/p4_matched_packet_run.jl',case,label,str(slot)]
 if r.get('command')!=expected:raise ValueError('incorrect matched worker command')
 for name,digest in r['input_sha256'].items():
  loc=r['archived_inputs'][name]
  if not isinstance(digest,str) or re.fullmatch('[0-9a-f]{64}',digest) is None or not isinstance(loc,str):raise ValueError('invalid matched provenance values')
  p=ROOT/loc
  if not p.resolve().is_relative_to((ROOT/'data/raw/p4/matched_packet_source_versions').resolve()) or not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=digest:raise ValueError('matched archived source provenance mismatch')
 return r

def analyze(case,slot,label):
 pref=ROOT/f'data/raw/p4/matched_packet_{case}_slot{slot}_{label}'
 resource=Path(str(pref)+'_resources.json');meta=Path(str(pref)+'_metadata.txt');wave=Path(str(pref)+'_wave.csv')
 r=validate_resource(json.loads(resource.read_text()),case,slot,label);text=meta.read_text()
 required=('status=EXECUTED_INDEPENDENT_MATCHED_LINEAR_NOT_QUADRATIC','no_frequency_scattered_output_input=true','no_quadratic_source_evolved=true','physical_scri_endpoint_q=0','complete_linear_exterior=true','exact_full_GR_corner_data_claimed=false','static_log_coefficient=0')
 if not all(token in text for token in required):raise ValueError('invalid matched scope metadata')
 for name,digest in r['input_sha256'].items():
  if f'{name} sha256={digest}' not in text:raise ValueError('worker/resource source provenance mismatch')
 parameters=ROOT/r['archived_inputs']['data/processed/p4/packet_input_parameters.csv']
 row=next(row for row in csv.DictReader(parameters.open()) if row['case']==case and int(row['slot'])==slot)
 ell=int(row['ell']);omega=float(row['omega']);A=float(row['A']);width=float(row['width']);g=float(row['g'])
 if width!=64 or f'case={case} slot={slot} label={label} ell={ell} omega={omega} A={A} width={width} g={g}' not in text:raise ValueError('matched physical input mismatch')
 m=re.search(r'profile=(\([^\n]+?\)) steps=',text)
 if m is None or tuple(ast.literal_eval(m[1]))!=PROFILES[label]:raise ValueError('matched numerical profile mismatch')
 m=re.search(r'initial_constraint=([^\s]+)',text);constraint=float(m[1]) if m else np.nan
 if not np.isfinite(constraint) or constraint<0:raise ValueError('missing/invalid initial constraint diagnostic')
 data=np.genfromtxt(wave,delimiter=',',names=True)
 if not all(np.all(np.isfinite(data[n])) for n in data.dtype.names):raise ValueError('nonfinite matched physical waveform')
 u=data['u'];gp=data['Gchiprime_re']+1j*data['Gchiprime_im'];R=PROFILES[label][1];offset=R-2*(R+2*np.log(R/2-1))
 if np.max(abs(data['T']+offset-u))>1e-10:raise ValueError('wrong matched retarded clock')
 packet=Packet(ell,omega,width)
 if abs(packet.A-A)>1e-13*A or abs(packet.g-g)>1e-13*g:raise ValueError('matched physical normalization mismatch')
 news=g*time_derivative(u,gp);inputFT=packet.news_spectrum(np.array([omega]),1024)[0]
 integral,quadrature=window_integral(u,news*np.exp(1j*omega*u),-384,PROFILES[label][-1]);carrier=integral/inputFT
 refrow=next(row for row in csv.DictReader((ROOT/'data/raw/p4/linear_fine.csv').open()) if int(row['ell'])==ell and float(row['omega'])==omega and row['parity']=='even');ref=complex(float(refrow['R_re']),float(refrow['R_im']))
 return dict(case=case,slot=slot,label=label,ell=ell,omega=omega,carrier_R=pair(carrier),reference_R=pair(ref),relative_complex_discrepancy=abs(carrier-ref)/abs(ref),phase_discrepancy_rad=float(abs(np.angle(carrier/ref))),magnitude_relative_discrepancy=abs(abs(carrier)-abs(ref))/abs(ref),initial_radial_constraint_absolute=constraint,initial_radial_constraint_over_input_chi_scale=constraint/(A/g),output_quadrature_variation_over_input=quadrature/abs(inputFT),scope='actual matched linear packet at scri; not complete quadratic GR or whole-band norm comparison',input_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in (resource,meta,wave)})
def main():
 records=[]
 for case,slot in PROBES:
  for label in PROFILES:
   p=ROOT/f'data/raw/p4/matched_packet_{case}_slot{slot}_{label}_resources.json'
   if p.exists():records.append(analyze(case,slot,label))
 comparisons=[]
 for case,slot in PROBES:
  rr={r['label']:r for r in records if r['case']==case and r['slot']==slot}
  if 'fine' not in rr:continue
  f=complex(*rr['fine']['carrier_R']);variations={name:abs(complex(*r['carrier_R'])-f) for name,r in rr.items() if name!='fine'}
  comparisons.append(dict(case=case,slot=slot,absolute_carrier_changes=variations,medium_fine_relative_change=variations.get('medium',float('inf'))/abs(f),scope='empirical variations; no certified bound or global gate'))
 out=dict(status='EXECUTED_AVAILABLE_MATCHED_LINEAR_PROBES',full_registered_study_complete=len(records)==len(PROBES)*len(PROFILES),quadratic_packet_gate_pass=False,records=records,comparisons=comparisons,reference_sha256=hashlib.sha256((ROOT/'data/raw/p4/linear_fine.csv').read_bytes()).hexdigest(),analysis_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),limitations='finite incoming initial hierarchy/corner errors and q/time discretization remain empirical; no nonlinear source or nonlinear physical-news/cubic result')
 (ROOT/'data/raw/p4/matched_packet_qualification.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(dict(records=len(records),fine=[dict(case=r['case'],slot=r['slot'],relative_complex_discrepancy=r['relative_complex_discrepancy']) for r in records if r['label']=='fine'],comparisons=comparisons),indent=2))
if __name__=='__main__':main()
