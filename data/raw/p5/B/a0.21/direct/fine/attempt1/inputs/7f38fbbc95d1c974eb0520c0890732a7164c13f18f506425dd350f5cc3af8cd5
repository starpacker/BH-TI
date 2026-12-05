"""Lossless rational export of ALL bulk Einstein time-source operators.

No radial expansion or initial-series substitution. Endpoint coefficients use
already proved regular inventories; finite points are checked against the
original complete generated Einstein evaluator with independent MP arithmetic.
"""
from pathlib import Path
import csv,hashlib,io,json
import sympy as sp
import mpmath as mp
from p3_v9_source import coefficients_eee,source_eee,PINNED_SHA256
from p4_time_source import angular_factor
ROOT=Path(__file__).resolve().parents[1]
def polynomial(text,x):
 expr=sp.cancel(sp.sympify(text,locals={str(x):x}));num,den=sp.fraction(expr);n=sp.Poly(num,x);d=sp.Poly(den,x)
 if any(not c.is_Rational for c in n.all_coeffs()+d.all_coeffs()):raise ValueError('nonrational bulk coefficient')
 if sp.cancel(sum(c*x**(n.degree()-j) for j,c in enumerate(n.all_coeffs()))/sum(c*x**(d.degree()-j) for j,c in enumerate(d.all_coeffs()))-expr)!=0:raise ValueError('lossless bulk coefficient export failed')
 return ';'.join(map(str,n.all_coeffs())),';'.join(map(str,d.all_coeffs()))
def main():
 vendor=ROOT/'external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl'
 if hashlib.sha256(vendor.read_bytes()).hexdigest()!=PINNED_SHA256:raise ValueError('actual source pin changed')
 inputs=[('KS','data/raw/p4/ks_source_operators.json','r'),('EXTERIOR','data/raw/p4/characteristic_source_operators.json','q')];records=[];fixtures=[];mp.mp.dps=90
 for domain,name,variable in inputs:
  data=json.loads((ROOT/name).read_text());assert data['source_sha256']==PINNED_SHA256;x=sp.Symbol(variable)
  for record in data['records']:
   angles=tuple(record['certificate']['angles'] if domain=='KS' else record['angles']);operators=record['operators'];buf=io.StringIO(newline='')
   buf.write(f'# BH_TI_COMPLETE_SOURCE,{domain},{angles[0]},{angles[1]},{angles[2]},{PINNED_SHA256}\n')
   fields=['basis1','basis2','parent1_order','parent2_order','horizon1','horizon2','primitive','numerator','denominator'];w=csv.DictWriter(buf,fieldnames=fields,lineterminator='\n');w.writeheader()
   for op in operators:
    n,d=polynomial(op['coefficient'],x)
    w.writerow(dict(basis1=op['basis1'],basis2=op['basis2'],parent1_order=op['parent1_order'],parent2_order=op['parent2_order'],horizon1=op.get('parent1_horizon_filter',0),horizon2=op.get('parent2_horizon_filter',0),primitive=op['output_primitive'],numerator=n,denominator=d))
   path=ROOT/f'data/raw/p4/complete_time_source_{domain}_{angles[0]}{angles[1]}{angles[2]}.csv';content=buf.getvalue().encode()
   if path.exists() and path.read_bytes()!=content:raise ValueError('refusing to overwrite a different complete source inventory')
   path.write_bytes(content);digest=hashlib.sha256(content).hexdigest();gaunt=angular_factor(angles,0,0)
   records.append(dict(domain=domain,angles=angles,operator_count=len(operators),file=str(path.relative_to(ROOT)),sha256=digest))
   phi1,basis1,phi2,basis2=[mp.mpc(*z) for z in [('.4','.2'),('-.3','.6'),('.7','-.1'),('.2','.5')]]
   for u,v in [(mp.mpc('.25','.12'),mp.mpc('-.43','.18')),(mp.mpc('.25'),mp.mpc('.35')),(mp.mpc('-.6'),mp.mpc('.35'))]:
    cf=coefficients_eee(*angles,0,0,u,v,backend=(mp.mpc,mp.sqrt,mp.pi,mp.j))
    for coordinate in (('1.5','2','2.125','3','200') if domain=='KS' else ('0','.001','.005','.2')):
     t=mp.mpf(coordinate);endpoint=(domain=='KS' and t==2) or (domain=='EXTERIOR' and t==0)
     if endpoint:
      left=(phi1,basis1);right=(phi2,basis2);actual=mp.mpc(0)
      for op in operators:
       c=mp.mpf(str(sp.N(sp.sympify(op['coefficient'],locals={variable:x}).subs(x,sp.Rational(coordinate)),100)))
       actual+=c*(-1j*u)**op['parent1_order']*(-1j*v)**op['parent2_order']*(-1j*(u+v))**(-op['output_primitive'])*left[op['basis1']]*right[op['basis2']]/((1-4j*u)**op.get('parent1_horizon_filter',0)*(1-4j*v)**op.get('parent2_horizon_filter',0))
      actual*=gaunt
     elif domain=='KS':
      f=1-2/t
      a1=-1j*u+2*mp.mpf(27 if angles[0]==2 else 121)/28/(1-4j*u);a2=-1j*v+2*mp.mpf(27 if angles[1]==2 else 121)/28/(1-4j*v)
      psi1=a1*phi1+f*basis1-2j*u*phi1/(t-2);psi2=a2*phi2+f*basis2-2j*v*phi2/(t-2)
      actual=source_eee(cf,phi1,psi1,phi2,psi2,t)/f
     else:
      actual=source_eee(cf,phi1,basis1,phi2,basis2,1/t)/((1-2*t)*t*t)
     row=dict(domain=domain,coordinate=coordinate,ell1=angles[0],ell2=angles[1],ell_output=angles[2],inventory=str(path.relative_to(ROOT)),inventory_sha256=digest,angular_factor=mp.nstr(gaunt,80),reference_kind='proved_regular_endpoint_inventory' if endpoint else 'original_complete_SourceEEE')
     for key,z in [('u',u),('v',v),('left_phi',phi1),('left_basis1',basis1),('right_phi',phi2),('right_basis1',basis2),('expected',actual)]:row[key+'_re']=mp.nstr(mp.re(z),80);row[key+'_im']=mp.nstr(mp.im(z),80)
     fixtures.append(row)
   print(json.dumps(records[-1]),flush=True)
 out=ROOT/'data/raw/p4/complete_time_source_fixture';out.mkdir(exist_ok=True)
 with (out/'values.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(fixtures[0]),lineterminator='\n');w.writeheader();w.writerows(fixtures)
 metadata=dict(scope='complete bulk time-source runtime fixture, not PDE validation; endpoint references separately identified',source_sha256=PINNED_SHA256,records=records,fixture_rows=len(fixtures),inputs={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for _,name,_ in inputs},exporter_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
 (ROOT/'data/raw/p4/complete_time_source_manifest.json').write_text(json.dumps(metadata,indent=2)+'\n')
if __name__=='__main__':main()
