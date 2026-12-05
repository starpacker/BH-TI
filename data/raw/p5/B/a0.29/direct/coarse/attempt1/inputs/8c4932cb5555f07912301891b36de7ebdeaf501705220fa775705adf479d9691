"""Conservative empirical carrier ledger from actual independent linear runs.

This never awards a complete Phase4 gate or claims a whole-band waveform bound.
"""
from pathlib import Path
import csv,json,hashlib
ROOT=Path(__file__).resolve().parents[1]
def main():
 p=ROOT/'data/raw/p4/linear_packet_qualification.json';q=json.loads(p.read_text())
 if q['quadratic_packet_gate_pass'] is not False:raise ValueError('incorrect quadratic scope')
 z=lambda a:complex(*a)
 paths=[ROOT/f'data/raw/p4/linear_{label}.csv' for label in ('coarse','medium','fine','boundary','horizon')]
 refs=[list(csv.DictReader(p.open())) for p in paths];records=[]
 for cmp in q['comparisons']:
  rows={r['label']:r for r in q['records'] if r['case']==cmp['case'] and r['slot']==cmp['slot']}
  if set(rows)!=set(('coarse','medium','fine','boundary_outer','boundary_inner','order2','order4','primitive_fine','time_extended')):raise ValueError('incomplete qualification hierarchy/control set')
  f=rows['fine'];R=z(f['carrier_R']);ref=z(f['stationary_R']);v=cmp['absolute_carrier_variations']
  values=[]
  for table in refs:
   r=next(r for r in table if int(r['ell'])==f['ell'] and float(r['omega'])==f['omega'] and r['parity']=='even')
   values.append(complex(float(r['R_re']),float(r['R_im'])))
  terms=dict(spatial_and_temporal_hierarchy=v['medium'],outer_boundary=v['boundary_outer'],inner_excision=v['boundary_inner'],finite_asymptotic_order=max(v['order2'],v['order4']),input_primitives=v['primitive_fine'],output_time_cutoff=v['time_extended'],news_differentiation=f['output_differentiation_IBP_relative_difference']*abs(ref),output_quadrature=f['news_Fourier_quadrature_variation'],input_Fourier_quadrature=f['input_Fourier512_1024_relative_difference']*abs(R),stationary_reference=max(abs(v-ref) for v in values))
  total=sum(terms.values());difference=abs(R-ref)
  records.append(dict(case=f['case'],slot=f['slot'],ell=f['ell'],omega=f['omega'],carrier_R=f['carrier_R'],reference_R=f['stationary_R'],absolute_empirical_terms=terms,combined_absolute_empirical_estimate=total,relative_empirical_estimate=total/abs(R),absolute_reference_difference=difference,reference_difference_within_empirical_estimate=difference<=total,finest_two_relative_change=v['medium']/abs(R),finest_two_within_original_one_percent=v['medium']/abs(R)<=.01,original_phase_threshold=.02,original_magnitude_threshold=.01,fine_phase=f['phase_discrepancy_rad'],fine_magnitude_relative_difference=f['magnitude_relative_discrepancy']))
 out=dict(status='EMPIRICAL_LINEAR_CARRIER_ERROR_LEDGER_NOT_FULL_WAVEFORM_OR_QUADRATIC_BOUND',records=records,interval_certified=False,full_phase4_gate_awarded=False,rule='Absolute empirical contributions added without cancellation; original magnitude/phase thresholds unchanged. This descriptive envelope is not an unconditional coverage guarantee.',uncovered=['full spectral/waveform norm','quadratic Einstein source/extraction','nonlinear mixed exterior sectors','cubic absorption contraction'],input_sha256={str(path.relative_to(ROOT)):hashlib.sha256(path.read_bytes()).hexdigest() for path in [p,*paths]})
 (ROOT/'results/benchmarks/linear_packet_carriers.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(dict(records=len(records),maximum_relative_fine_error=max(r['absolute_reference_difference']/abs(z(r['reference_R'])) for r in records),maximum_empirical_relative_estimate=max(r['relative_empirical_estimate'] for r in records),all_finest_two_under_original_one_percent=all(r['finest_two_within_original_one_percent'] for r in records)),indent=2))
if __name__=='__main__':main()
