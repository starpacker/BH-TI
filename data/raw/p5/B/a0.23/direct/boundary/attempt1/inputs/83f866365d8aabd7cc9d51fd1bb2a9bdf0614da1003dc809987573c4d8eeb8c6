"""Export the proved complete-source leading output-primitive identity."""
from pathlib import Path
import hashlib,json,io,csv
import sympy as sp
ROOT=Path(__file__).resolve().parents[1]
def main():
 source=ROOT/'data/raw/p4/incoming_primitive_identity/identities.json';x=json.loads(source.read_text())
 for name,digest in x['input_sha256'].items():
  if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=digest:raise ValueError('leading identity input provenance mismatch')
 vendor=ROOT/'external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl';pin=hashlib.sha256(vendor.read_bytes()).hexdigest();records=[]
 for row in x['records']:
  if row['status']!='EXACT_RATIONAL_IDENTITY_VERIFIED':raise ValueError('unproved leading identity')
  a=tuple(row['angles']);n,d=sp.fraction(sp.sympify(row['flux_coefficient']));buf=io.StringIO(newline='')
  buf.write(f'# BH_TI_INCOMING_LEADING_PRIMITIVE,{a[0]},{a[1]},{a[2]},{n},{d},{pin}\n')
  fields=['jet1','jet2','numerator','denominator'];w=csv.DictWriter(buf,fieldnames=fields,lineterminator='\n');w.writeheader()
  for term in row['terms']:
   n,d=sp.fraction(sp.sympify(term['coefficient']));w.writerow(dict(jet1=term['jet1'],jet2=term['jet2'],numerator=str(n),denominator=str(d)))
  data=buf.getvalue().encode();path=ROOT/f'data/raw/p4/incoming_primitive_terms_{a[0]}{a[1]}{a[2]}.csv'
  if path.exists() and path.read_bytes()!=data:raise ValueError('refusing to overwrite a different primitive inventory')
  path.write_bytes(data);records.append(dict(angles=a,file=str(path.relative_to(ROOT)),sha256=hashlib.sha256(data).hexdigest(),local_terms=len(row['terms'])))
 out=dict(scope='Exact finite-source leading primitive identity; not a new physical response or corner certificate',source_sha256=pin,identity_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),exporter_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),records=records)
 (ROOT/'data/raw/p4/incoming_primitive_terms_manifest.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
