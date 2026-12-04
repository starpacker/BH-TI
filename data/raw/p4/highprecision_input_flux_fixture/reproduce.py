"""Independent MP compact-input flux prefixes for exact native Float64 constants."""
from pathlib import Path
import csv,hashlib,json,sys
import mpmath as mp
ROOT=Path(__file__).resolve().parents[4];sys.path.insert(0,str(ROOT/'src'))
from p4_input_memory import chi_second
mp.mp.dps=90
rows=list(csv.DictReader((ROOT/'data/processed/p4/packet_input_parameters.csv').open()))
pairs=[('hard_T2_reference3',*[next(z for z in rows if z['case']=='packet_T2_generic' and int(z['slot'])==k) for k in (1,2)])]
pairs.append(('zero_carrier_manufacture',dict(ell='2',omega='0',A='1',g=str(float(mp.sqrt(12))),width='2'),dict(ell='2',omega='0',A='1',g=str(float(mp.sqrt(12))),width='2')))
out=[]
for name,left,right in pairs:
 def native(z,t):
  ell=int(z['ell']);g_exact=mp.sqrt(mp.mpf((ell-1)*ell*(ell+1)*(ell+2))/2)
  return chi_second(t,ell,mp.mpf(float(z['omega'])),mp.mpf(float(z['A'])),mp.mpf(float(z['width'])))*g_exact/mp.mpf(float(z['g']))
 w=mp.mpf(float(left['width']))
 for v in ([-384,-100,0,100,384] if w==64 else [-12,0,12]):
  end=mp.mpf(v);breaks=sorted(set([-6*w,-mp.mpf('5.5')*w,-5*w,mp.mpf(0),5*w,mp.mpf('5.5')*w,6*w,end]));breaks=[x for x in breaks if -6*w<=x<=end]
  value=mp.quad(lambda t:native(left,t)*native(right,t),breaks) if end>-6*w else mp.mpc(0)
  record=dict(name=name,v=str(v),ell1=left['ell'],omega1=left['omega'],A1=left['A'],g1=left['g'],ell2=right['ell'],omega2=right['omega'],A2=right['A'],g2=right['g'],width=str(float(w)),flux_re=mp.nstr(mp.re(value),80),flux_im=mp.nstr(mp.im(value),80));out.append(record)
  print(json.dumps(dict(name=name,v=v,re=record['flux_re'],im=record['flux_im'])),flush=True)
path=Path(__file__).with_name('prefixes.csv')
with path.open('w',newline='') as f:
 writer=csv.DictWriter(f,fieldnames=list(out[0]),lineterminator='\n');writer.writeheader();writer.writerows(out)
metadata=dict(scope='Prescribed INPUT flux only; not nonlinear GR output or rigorous interval',precision_digits=90,native_constants='All omega,A,g,width values converted through exact native binary64 before MP integration; finite C-infinity cutoff retained',inputs={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [Path(__file__),ROOT/'src/p4_input_memory.py',ROOT/'data/processed/p4/packet_input_parameters.csv']})
Path(__file__).with_name('metadata.json').write_text(json.dumps(metadata,indent=2)+'\n')
