from pathlib import Path
import csv,hashlib,json,math,tempfile
from unittest.mock import patch
import numpy as np
from flint import arb
import p4_packet_error_ledger as L
ROOT=L.ROOT;OUT=ROOT/'data/raw/p4/packet_error_ledger_independent_review'
result={'cases':{},'checks':{},'status':'PRELIMINARY_FD_AND_STATIC_PASS_REFINED64_PENDING'}
# Authentic full inventory + independent protected baseline validation.
snapshot=L.Snapshot();result['inventory_entries']=len(json.loads((ROOT/'reports/phase_04/evidence_sha256.json').read_text())['files']);result['protected_entries']=len(json.loads((ROOT/'reports/phase_04/approved_baseline_sha256.json').read_text())['files'])
assert (result['inventory_entries'],result['protected_entries'])==(2550,508)
for short in ('T2','T1'):
 L.ctx.prec=53  # Match each separately launched author CLI process.
 fresh=L.fd_reference(short)
 saved=json.loads((ROOT/f'data/raw/p4/packet_error_ledger/FD_{short}_attempt2.json').read_text());assert fresh==saved
 (OUT/f'FD_{short}_replay.json').write_text(json.dumps(fresh,indent=2)+'\n')
 # Recompute node accumulations with scalar math.fsum, independent of analyzer's numpy accumulation.
 vectors={};cmaps={}
 for family,labels in [('cyclic',('coarse','medium','fine','spectral','boundary','precision','source4','source5','linear6')),('bounded',('band_coarse','band_medium','band_fine')),('child',('coarse','medium','fine','spectral','boundary','precision','source4','source5','linear6'))]:
  for label in labels:
   kind=('endpoint' if family=='cyclic' else 'endpoint_child') if label in ('source4','source5','linear6') else family
   p=L._fd_prefix(short,label,kind);res=json.loads(Path(str(p)+'_resources.json').read_text());assert res['returncode']==0 and res['command'][4]==L.CASES[short] and res['command'][5]==label
   rows=list(csv.DictReader(Path(str(p)+'_nodes.csv').open()))
   z=lambda r,name:complex(float(r[name+'_re']),float(r[name+'_im']))
   if family=='child':
    groups={}
    for r in rows:
     k=(int(r['reference_slot']),float(r['offset']),float(r['output_frequency']));groups.setdefault(k,[]).append(2*z(r,'weight')*z(r,'B'))
    values={k:complex(math.fsum(v.real for v in vals),math.fsum(v.imag for v in vals)) for k,vals in groups.items()};assert len(values)==9
    expected=L._coefficients(fresh['history']['children'][label]);assert expected.keys()==values.keys()
    assert all(abs(values[k]-expected[k])<1e-15*max(abs(values[k]),1e-20) for k in values);cmaps[label]=values
   else:
    v=np.array([complex(math.fsum((z(r,'weight')*z(r,'C'+str(k))).real for r in rows),math.fsum((z(r,'weight')*z(r,'C'+str(k))).imag for r in rows)) for k in (1,2,3)])
    history=fresh['history']['bounded' if family=='bounded' else 'cyclic'][label];expected=np.array([complex(*x) for x in history['weighted_C']]);roundoff=np.array([8*len(rows)*np.finfo(float).eps*math.fsum(abs(z(r,'weight')*z(r,'C'+str(k))) for r in rows) for k in (1,2,3)]);assert np.all(abs(v-expected)<=roundoff);vectors[family,label]=v
 C=lambda label:vectors['cyclic',label];G=lambda label:vectors['bounded',label]
 independent={'Hermite_13_17':abs(C('spectral')-C('fine')),'Hermite_9_13':abs(C('fine')-C('medium')),'bounded_diagonal_32_48':abs(G('band_fine')-G('band_medium')),'independent_core_rule':abs(G('band_fine')-C('spectral'))}
 independent.update({label:abs(C(label)-C('medium')) for label in ('boundary','precision','source4','source5','linear6')})
 for name,values in independent.items():assert np.allclose(values,fresh['weighted_C_error_components'][name],rtol=1e-7,atol=2e-21)
 totals=np.sum(list(fresh['weighted_C_error_components'].values()),axis=0);assert np.array_equal(totals,np.array(fresh['weighted_C_core_absolute_errors']))
 assert math.isclose(sum(fresh['gamma_error_components'].values()),fresh['gamma_absolute_uncertainty'],rel_tol=1e-15)
 assert math.isclose(G('band_fine').real.sum()/(4*math.pi),fresh['gamma'],rel_tol=1e-15,abs_tol=1e-18)
 keys=sorted(cmaps['spectral']);assert keys==[(r['reference_slot'],r['offset'],r['output_frequency']) for r in fresh['coefficients']]
 for j,k in enumerate(keys):
  for name,(a,b) in {'Hermite_13_17':('spectral','fine'),'Hermite_9_13':('fine','medium'),**{label:(label,'medium') for label in ('boundary','precision','source4','source5','linear6')}}.items():
   assert math.isclose(abs(cmaps[a][k]-cmaps[b][k]),fresh['child_error_components'][name][j],rel_tol=1e-7,abs_tol=2e-21)
  assert math.isclose(sum(v[j] for v in fresh['child_error_components'].values()),fresh['coefficients'][j]['absolute_uncertainty'],rel_tol=1e-15)
 result['cases'][short]={'gamma':fresh['gamma'],'fd_absolute_uncertainty':fresh['gamma_absolute_uncertainty'],'uncertainty_over_nominal_gamma':fresh['gamma_absolute_uncertainty']/abs(fresh['gamma']),'max_actual_child_core_coordinate':fresh['child_max_core_coordinate'],'record_count':21,'replay_matches_attempt2':True,'independent_node_sums_and_component_budgets':True}
# None of the live/absent resources paths authorize even beginning other admission/wave extraction.
for short in ('T2','T1'):
 p=ROOT/f'data/raw/p4/coupled_packet_{short}_refined64_attempt1'
 if not Path(str(p)+'_resources.json').exists():
  with patch.object(L,'Snapshot',side_effect=AssertionError('snapshot entered before completed guard')),patch.object(L,'extract_td',side_effect=AssertionError('partial wave read')):
   try:L.build(short)
   except ValueError as e:assert 'completed resources' in str(e)
   else:raise AssertionError('live build admitted')
 result['checks'][short+'_live_refined64_guard']='REJECTED_BEFORE_SNAPSHOT_OR_WAVE' if not Path(str(p)+'_resources.json').exists() else 'NATURALLY_COMPLETED_DEFERRED_TO_FINAL_INTEGRATION'
# Check unresolved and strict nominal criteria explicitly, without promoting budgets to true-error limits.
assert not L.assess_observable('T2','gamma',1.02001,1.,.1,.1,1.02)['comparison_pass']
assert not L.assess_observable('T2','child',1.,1.,.6,1.1,1.)['comparison_pass']
a=L.assess_observable('T2','gamma',1.001,1.,.001,.034,1.0009);assert a['comparison_pass'] and a['resolved']
result['checks']['original_nominal_2percent_does_not_require_error_budget_below_2percent']=True
result['checks']['T2_gamma_3p38percent_budget_is_not_2percent_true_accuracy']=True
# Current source/manifest bindings for the reviewed snapshot.
paths=['src/p4_packet_error_ledger.py','tests/test_p4_packet_error_ledger.py','theory/phase4/PACKET_ERROR_AGGREGATION_PROTOCOL.md','PROJECT.md','configs/validation.yaml','reports/phase_04/evidence_sha256.json','reports/phase_04/approved_baseline_sha256.json']
result['input_sha256']={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in paths}
(OUT/'preliminary_checks.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
