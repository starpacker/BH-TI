"""Replay numerical comparisons of independently executed complex controls.

No empirical difference is certified as an interval error, and no full Phase4
acceptance gate is awarded here. Controls use only approved a=1/4.
"""
import csv,hashlib,json
from pathlib import Path
import mpmath as mp
ROOT=Path(__file__).resolve().parents[1]
def pair(z):return [mp.nstr(z.real,60),mp.nstr(z.imag,60)]
def main():
 mp.mp.dps=100;used=[]
 def load(label):
  p=ROOT/f'data/raw/p4/complex_A_{label}_evaluated.json';used.append(p)
  d=json.loads(p.read_text())
  if d['target_identity_used_to_build_K'] or d['direct_gravitational_residue_input']:
   raise ValueError('invalid independence provenance')
  return d
 data={label:load(label) for label in ('coarse','medium','fine','boundary','regulator','rescaling','exchange')}
 z=lambda p:mp.mpc(*p)
 fine=data['fine'];base={r['cyclic']:r for r in fine['channels'] if r['node']==0}
 scales=(mp.mpc('1.3','.2'),mp.mpc('-.7','.4'),mp.mpc('.8','-.3'))
 product=mp.fprod(scales);controls={}
 for label in ('regulator','rescaling','exchange'):
  rows=[]
  for r in data[label]['channels']:
   b=base[r['cyclic']];integ=z(r['complete_integral']);original=z(b['complete_integral'])
   rows.append(dict(cyclic=r['cyclic'],relative_C_change=mp.nstr(abs(z(r['C'])-z(b['C']))/abs(z(b['C'])),35),
    raw_integral_change=mp.nstr(abs(integ-original),35),
    finite_integral_change=mp.nstr(abs(z(r['finite_integral'])-z(b['finite_integral'])),35),
    infinity_integral_change=mp.nstr(abs(z(r['infinity_integral'])-z(b['infinity_integral'])),35),
    expected_raw_scale=pair(product if label=='rescaling' else 1+0j),
    raw_integral_relative_scaling_residual=mp.nstr(abs(integ-(product if label=='rescaling' else 1)*original)/abs(original),35)))
  controls[label]=dict(scope='single frozen contour node; not full contour control',channels=rows)
 # D and input Ain must actually change under rescaling, with the correct slots.
 raw={}
 for label in ('fine','rescaling'):
  p=ROOT/f'data/raw/p4/complex_A_{label}_channels.csv';used.append(p)
  raw[label]={int(r['cyclic']):r for r in csv.DictReader(p.open()) if int(r['node'])==0}
 raw_scaling=[]
 for k in (1,2,3):
  b,r=raw['fine'][k],raw['rescaling'][k];ij=[j for j in range(3) if j!=k-1]
  checks={}
  for name,scale in zip(('D','Ain1','Ain2'),(scales[k-1],scales[ij[0]],scales[ij[1]])):
   c=lambda row:mp.mpc(row[name+'_re'],row[name+'_im'])
   checks[name]=mp.nstr(abs(c(r)-scale*c(b))/abs(c(b)),35)
  raw_scaling.append(dict(cyclic=k,relative_scaling_residuals=checks))
 hierarchy=[]
 for left,right,stride in (('coarse','medium',2),('medium','fine',2),('fine','boundary',1)):
  L,R=data[left],data[right];rows=[]
  for k in range(3):
   relative=[];absolute=[]
   for p in L['points']:
    q=R['points'][stride*p['node']]
    if abs(z(p['s'])-z(q['s']))>mp.mpf('1e-65'):raise ValueError('unaligned frozen nodes')
    a,b=z(p['C'][k]),z(q['C'][k]);absolute.append(abs(a-b));relative.append(abs(a-b)/abs(b))
   rows.append(dict(cyclic=k+1,maximum_relative_change=mp.nstr(max(relative),35),maximum_absolute_change=mp.nstr(max(absolute),35)))
  hierarchy.append(dict(left=left,right=right,matched_node_comparisons=rows,
    residue_K_absolute_change=mp.nstr(abs(z(L['residue_K'])-z(R['residue_K'])),35),
    residue_K_relative_change=mp.nstr(abs(z(L['residue_K'])-z(R['residue_K']))/abs(z(R['residue_K'])),35)))
 out=dict(status='EXECUTED_NUMERICAL_HIERARCHY_BOUNDARY_AND_POINT_CONTROLS',a='.25',
  contour_radius='5e-25',interval_certified=False,phase4_gate_awarded=False,
  numerical_control_comparisons=controls,raw_homogeneous_scaling=raw_scaling,hierarchy=hierarchy,
  limitation='Empirical variations are numerical estimates, not uniform or interval error bounds; coupled resolution changes do not isolate individual errors. Packet PDE and production error ledger remain incomplete.',
  input_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in used})
 dest=ROOT/'data/raw/p4/complex_controls_comparison.json';dest.write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
