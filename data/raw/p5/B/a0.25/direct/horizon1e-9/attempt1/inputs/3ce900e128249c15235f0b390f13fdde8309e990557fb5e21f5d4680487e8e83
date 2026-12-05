"""Export authenticated complete-source finite INITIAL coefficients, not bulk sources."""
import argparse,csv,hashlib,io,json
from pathlib import Path
import sympy as sp
from p4_incoming_source_series import compile_incoming
from p4_time_source import angular_factor
ROOT=Path(__file__).resolve().parents[1]
def main():
 p=argparse.ArgumentParser();p.add_argument('--order',type=int,default=4,choices=(4,5,6));args=p.parse_args()
 vendor=ROOT/'external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl';pin=hashlib.sha256(vendor.read_bytes()).hexdigest();records=[]
 for a in ((2,2,4),(2,4,2),(4,2,2)):
  terms=compile_incoming(a,args.order);buf=io.StringIO(newline='');buf.write(f'# BH_TI_INCOMING_INITIAL_SOURCE,{args.order},{a[0]},{a[1]},{a[2]},{pin}\n')
  fields=['power','primitive','radial1','jet1','radial2','jet2','numerator','denominator'];writer=csv.DictWriter(buf,fieldnames=fields,lineterminator='\n');writer.writeheader()
  for t in terms:
   n,d=sp.fraction(sp.sympify(t['coefficient']));writer.writerow({**{k:t[k] for k in fields[:6]},'numerator':str(n),'denominator':str(d)})
  path=ROOT/f'data/raw/p4/incoming_initial_source_terms_order{args.order}_{a[0]}{a[1]}{a[2]}.csv';data=buf.getvalue().encode()
  if path.exists() and path.read_bytes()!=data:raise ValueError('refusing to overwrite a different generated inventory')
  path.write_bytes(data);records.append(dict(angles=a,order=args.order,file=str(path.relative_to(ROOT)),sha256=hashlib.sha256(data).hexdigest(),terms=len(terms),angular_factor_m0=float(angular_factor(a,0,0))))
 manifest=dict(scope='INITIAL_ASYMPTOTIC_HIERARCHY_NOT_BULK_SOURCE_OR_FULL_GR_CORNER',source_sha256=pin,compiler_sha256=hashlib.sha256((ROOT/'src/p4_incoming_source_series.py').read_bytes()).hexdigest(),exporter_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),records=records)
 (ROOT/f'data/raw/p4/incoming_initial_source_terms_manifest_order{args.order}.json').write_text(json.dumps(manifest,indent=2)+'\n')
 print(json.dumps(records,indent=2))
if __name__=='__main__':main()
