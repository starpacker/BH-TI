"""Authenticate actual finite-INITIAL diagnostics; never promote a GR packet gate."""
from pathlib import Path
import csv,hashlib,json,re,math
import mpmath as mp
import numpy as np
import yaml
from p4_incoming_memory_jobs import INPUTS,contract
ROOT=Path(__file__).resolve().parents[1]
ARCHIVE=ROOT/'data/raw/p4/incoming_memory_source_versions'
def validate_resource(r,index,label):
 c=contract()
 if index not in range(1,7) or label not in c['profiles']:raise ValueError('unregistered initial-memory evidence')
 if not isinstance(r,dict) or r.get('returncode')!=0:raise ValueError('failed or nonterminal initial attempt')
 if not isinstance(r.get('input_sha256'),dict) or not isinstance(r.get('archived_inputs'),dict) or set(r['input_sha256'])!=set(INPUTS) or set(r['archived_inputs'])!=set(INPUTS):raise ValueError('incomplete initial source provenance')
 cmd=r.get('command');expected=['/liuyutian/BH_TI/tools/julia-1.12.4/bin/julia','--startup-file=no','src/jl/p4_incoming_memory_run.jl',str(index),label]
 if not isinstance(cmd,list) or len(cmd)!=6 or cmd[:5]!=expected or Path(cmd[5]).name!=f'incoming_memory_v1_i{index}_{label}':raise ValueError('incorrect initial worker command')
 for name,digest in r['input_sha256'].items():
  loc=r['archived_inputs'][name]
  if not isinstance(digest,str) or re.fullmatch('[0-9a-f]{64}',digest) is None or not isinstance(loc,str):raise ValueError('invalid initial provenance values')
  p=ROOT/loc
  if not p.resolve().is_relative_to(ARCHIVE.resolve()) or not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=digest:raise ValueError('initial archived source provenance mismatch')
 config=yaml.safe_load((ROOT/r['archived_inputs']['configs/validation.yaml']).read_text())['incoming_memory_initial_v1']
 if config!=c:raise ValueError('initial archived contract mismatch')
 return r
def rows(path):
 with Path(path).open() as source:return list(csv.DictReader(source))
def analyze(index,label):
 prefix=ROOT/f'data/raw/p4/incoming_memory_v1_i{index}_{label}'
 resource=Path(str(prefix)+'_resources.json');meta=Path(str(prefix)+'_metadata.txt');result=Path(str(prefix)+'_result.csv');initial=Path(str(prefix)+'_initial.csv')
 r=validate_resource(json.loads(resource.read_text()),index,label);text=meta.read_text()
 required=('status=EXECUTED_FINITE_INITIAL_HIERARCHY_NOT_BULK_GR_OR_CORNER_CERTIFICATE',f'index={index} ',f'profile={label}', 'every_RK_stage_constrained=true','endpoint_fit=false','full_GR_corner_certified=false','quadratic_packet_evolved=false','P4_5_pass=false','rigorous_interval=false')
 if not all(token in text for token in required):raise ValueError('invalid initial evidence scope metadata')
 data=rows(result)
 if len(data)!=1:raise ValueError('one terminal initial result required')
 z=data[0];profile=contract()['profiles'][label];pair=rows(ROOT/r['archived_inputs']['data/raw/p4/incoming_particular_probe_inputs.csv'])[index-1]
 if int(z['index'])!=index or z['case']!=pair['case'] or z['reference_slot']!=pair['reference_slot'] or z['profile']!=label:raise ValueError('initial pair/profile result mismatch')
 for name,value in profile.items():
  if not np.isfinite(float(z[name])) or float(z[name])!=value:raise ValueError('initial registered profile mismatch')
 native=next(a for a in rows(ROOT/r['archived_inputs']['data/raw/p4/highprecision_native_memory/moments.csv']) if a['case']==pair['case'] and a['reference_slot']==pair['reference_slot'])
 if z['native_memory']!=native['native_memory'] or z['ideal_memory']!=native['ideal_memory']:raise ValueError('initial independent input reference mismatch')
 for name in ('memory_re','memory_im','log_A_re','log_A_im','initial_constraint','initial_peak','regular_Z_scri_re','regular_Z_scri_im','leading_roundoff_defect'):
  if not np.isfinite(float(z[name])):raise ValueError('nonfinite initial diagnostic')
 memory=complex(float(z['memory_re']),float(z['memory_im']));A=complex(float(z['log_A_re']),float(z['log_A_im']))
 if A!=-2*memory:raise ValueError('source-derived initial log coefficient mismatch')
 # Julia's big-string goal literal is created at the startup default256 bits.
 with mp.workprec(256):native_goal_offset=+mp.mpf('1e-27')
 with mp.workdps(120):
  m=mp.mpc(memory.real,memory.imag);reference=mp.mpf(native['native_memory']);error=abs(m-reference);ideal_error=abs(m-mp.mpf(native['ideal_memory']));goal=native_goal_offset+8*mp.mpf(2)**(-52)*abs(reference)
  for field,value in [('absolute_native_error',error),('absolute_ideal_error',ideal_error),('native_error_goal',goal)]:
   if abs(mp.mpf(z[field])-value)>mp.mpf('1e-80')*max(abs(value),mp.mpf('1e-80')):raise ValueError('initial saved arithmetic does not match actual binary64 value')
  resolved=bool(error<=goal)
 if z['native_goal_pass']!=str(resolved).lower():raise ValueError('initial arithmetic outcome mismatch')
 a=np.genfromtxt(initial,delimiter=',',names=True)
 if len(a)!=profile['exterior_intervals']+1 or not all(np.all(np.isfinite(a[n])) for n in a.dtype.names) or a['q'][0]!=0 or a['q'][-1]!=.005 or not np.all(np.diff(a['q'])>0):raise ValueError('invalid initial exterior field data')
 phi=a['Phi_re']+1j*a['Phi_im'];recovered=a['recovered_Phi_re']+1j*a['recovered_Phi_im'];constraint=float(np.max(abs(phi-recovered)));peak=float(np.max(abs(phi)))
 if peak<=0 or abs(constraint-float(z['initial_constraint']))>1e-12*max(constraint,1e-30) or abs(peak-float(z['initial_peak']))>1e-12*peak:raise ValueError('initial field diagnostics do not match raw arrays')
 if complex(a['source_primitive_re'][0],a['source_primitive_im'][0])!=memory:raise ValueError('initial scri primitive mismatch')
 u0=-6*float(pair['width'])-profile['initial_margin']-2*(200+2*np.log(99))
 if abs(float(z['u0'])-u0)>1e-10:raise ValueError('initial null slice mismatch')
 return dict(index=index,case=pair['case'],reference_slot=int(pair['reference_slot']),profile=label,native_moment_resolved=resolved,absolute_native_error=float(error),absolute_ideal_error=float(ideal_error),native_error_goal=float(goal),memory=[memory.real,memory.imag],initial_constraint=constraint,initial_peak=peak,leading_coefficient_roundoff_diagnostic=float(z['leading_roundoff_defect']),quadratic_packet_gate_pass=False,scope='finite INITIAL hierarchy; no full-GR corner or bulk packet certificate',input_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in (resource,meta,result,initial)})
def compare_initial_fields(a,b):
 qa,qb=np.asarray(a['q']),np.asarray(b['q']);na,nb=len(qa)-1,len(qb)-1
 if na<1 or nb<1:raise ValueError('initial comparison requires nonempty grids')
 common=math.gcd(na,nb);ia=np.arange(0,na+1,na//common);ib=np.arange(0,nb+1,nb//common)
 tolerance=64*np.finfo(float).eps*max(float(np.max(abs(qa))),float(np.max(abs(qb))),np.finfo(float).tiny)
 if not np.all(np.isfinite(qa)) or not np.all(np.isfinite(qb)) or np.max(abs(qa[ia]-qb[ib]))>tolerance:raise ValueError('initial comparison coordinates are not shared')
 phi_a=np.asarray(a['Phi_re'])+1j*np.asarray(a['Phi_im']);phi_b=np.asarray(b['Phi_re'])+1j*np.asarray(b['Phi_im'])
 Z_a=np.asarray(a['regular_Z_re'])+1j*np.asarray(a['regular_Z_im']);Z_b=np.asarray(b['regular_Z_re'])+1j*np.asarray(b['regular_Z_im'])
 return dict(Phi_sup_difference=float(np.max(abs(phi_a[ia]-phi_b[ib]))),regular_Z_sup_difference=float(np.max(abs(Z_a[ia]-Z_b[ib]))),common_points=common+1,scope='empirical finite-initial difference at shared nodes; no interpolation or propagated GR error bound')
def main():
 c=contract();records=[];missing=[];failed=[]
 for index in range(1,7):
  for label in c['profiles']:
   p=ROOT/f'data/raw/p4/incoming_memory_v1_i{index}_{label}_resources.json'
   if not p.exists():missing.append([index,label]);continue
   resource=json.loads(p.read_text())
   if resource.get('returncode')!=0:failed.append(dict(index=index,profile=label,returncode=resource.get('returncode')));continue
   records.append(analyze(index,label))
 comparisons=[]
 for index in range(1,7):
  selected={r['profile']:r for r in records if r['index']==index}
  if 'medium' not in selected:continue
  base=np.genfromtxt(ROOT/f'data/raw/p4/incoming_memory_v1_i{index}_medium_initial.csv',delimiter=',',names=True)
  fields={}
  for label in selected:
   if label in ('medium','slice60'):continue
   a=np.genfromtxt(ROOT/f'data/raw/p4/incoming_memory_v1_i{index}_{label}_initial.csv',delimiter=',',names=True)
   # Compare actual initial fields only at the SAME physical null slice.
   fields[label]=compare_initial_fields(a,base)
  comparisons.append(dict(index=index,relative_to='medium',same_slice_fields=fields,slice60='different physical slice; its raw norms retained, no pointwise equality asserted'))
 out=dict(status='EXECUTED_AVAILABLE_FINITE_INITIAL_MEMORY_DIAGNOSTICS',full_registered_study_complete=not missing and not failed and len(records)==54,all_available_native_moments_resolved=bool(records) and all(r['native_moment_resolved'] for r in records),quadratic_packet_gate_pass=False,full_GR_corner_certified=False,records=records,comparisons=comparisons,missing=missing,failed=failed,analysis_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
 (ROOT/'data/raw/p4/incoming_memory_qualification.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(dict(records=len(records),missing=len(missing),failed=failed,all_available_native_moments_resolved=out['all_available_native_moments_resolved'],max_native_error=max((r['absolute_native_error'] for r in records),default=None)),indent=2))
if __name__=='__main__':main()
