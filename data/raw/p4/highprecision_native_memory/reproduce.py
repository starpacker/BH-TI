"""Independent prescribed-input moments: native binary constants vs ideal decimals."""
from pathlib import Path
import csv,hashlib,json,sys
import mpmath as mp
ROOT=Path(__file__).resolve().parents[4];sys.path.insert(0,str(ROOT/'src'))
from p4_input_memory import chi_second
rows=list(csv.DictReader((ROOT/'data/raw/p4/incoming_particular_probe_inputs.csv').open()));out=[]
for p in rows:
 results=[]
 for digits in (80,110):
  with mp.workdps(digits):
   width=mp.mpf(float(p['width']))
   def field(side,t):
    ell=int(p[side+'_ell']);g=mp.sqrt(mp.mpf((ell-1)*ell*(ell+1)*(ell+2))/2)
    return chi_second(t,ell,mp.mpf(float(p[side+'_omega'])),mp.mpf(float(p[side+'_A'])),width)*g/mp.mpf(float(g))
   overlap=2*mp.re(mp.quad(lambda t:field('left',t)*field('right',t),[0,5*width,mp.mpf('5.5')*width,6*width]))
   c=mp.mpf(float(2/9 if p['ell_output']=='4' else 15));gaunt=mp.mpf(float(p['angular_factor']))
   memory=gaunt*c*overlap;results.append(memory)
   if digits==110:
    record=dict(case=p['case'],reference_slot=p['reference_slot'],native_flux=mp.nstr(overlap,95),native_memory=mp.nstr(memory,95),ideal_memory=p['source_memory_reference'],native_vs_ideal=mp.nstr(abs(memory-mp.mpf(p['source_memory_reference'])),95),precision_change=mp.nstr(abs(memory-results[0]),95))
 out.append(record);print(json.dumps(record),flush=True)
path=Path(__file__).with_name('moments.csv')
with path.open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(out[0]),lineterminator='\n');w.writeheader();w.writerows(out)
meta=dict(scope='Independent compact INPUT quadrature; no GR output or rigorous interval',constants='Exact native binary64 omega,A,g,angular factor and scalar flux coefficient; ideal decimal/exact-g reference retained separately',inputs={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [Path(__file__),ROOT/'src/p4_input_memory.py',ROOT/'data/raw/p4/incoming_particular_probe_inputs.csv']})
Path(__file__).with_name('metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
