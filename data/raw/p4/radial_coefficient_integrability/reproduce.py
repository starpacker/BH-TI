"""Exact absolute-integrability certificate for complete KS radial coefficients.

Only a radial coefficient bound. Not a frequency tail or GR packet error bound.
"""
from pathlib import Path
from fractions import Fraction as F
import csv,hashlib,json,argparse

def main():
 p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);a=p.parse_args()
 root=Path(__file__).resolve().parents[4]
 a.out.mkdir(parents=True,exist_ok=False)
 inputs={};records=[]
 for angles in ['224','242','422']:
  name='data/raw/p4/complete_time_source_KS_'+angles+'.csv'
  data=(root/name).read_bytes();inputs[name]=hashlib.sha256(data).hexdigest()
  with (root/name).open() as f:
   assert next(f).strip().endswith('f3e87b816478b8a540a6caf3668fb827cd205917623ff62be4f462c409045327')
   rows=list(csv.DictReader(f))
  assert len(rows)==115
  for index,row in enumerate(rows):
   n=list(map(F,row['numerator'].split(';')));d=list(map(F,row['denominator'].split(';')))
   assert n[0]!=0 and d[0]>0 and all(x>=0 for x in d)
   exponent=len(d)-len(n)-2
   assert exponent>=0
   bound=sum((abs(c)/(d[0]*(exponent+j+1)*2**(exponent+j+1)) for j,c in enumerate(n)),F(0))
   assert bound>0
   records.append(dict(angles=angles,index=index,radial_degree=len(n)-len(d),reciprocal_exponent=exponent,
    denominator_positive_coefficients=True,absolute_integral_bound=str(bound),
    operator={key:row[key] for key in row if key not in ('numerator','denominator')}))
 result=dict(status='EXACT_RADIAL_COEFFICIENT_INTEGRABILITY_ONLY',domain='2 <= r < infinity',
  physical_scope='Unweighted complete KS radial coefficients of S/f. No Jost amplitude, frequency, primitive, memory or total packet remainder bound is implied.',
  inputs_sha256=inputs,reproducer_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),records=records)
 with (a.out/'certificate.json').open('x') as f:json.dump(result,f,indent=2)
 summary=dict(status=result['status'],operators=len(records),channels={x:dict(operators=115,sum_absolute_integral_bounds=str(sum((F(r['absolute_integral_bound']) for r in records if r['angles']==x),F(0)))) for x in ['224','242','422']})
 with (a.out/'summary.json').open('x') as f:json.dump(summary,f,indent=2)
 print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
