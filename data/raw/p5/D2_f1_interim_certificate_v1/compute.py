"""A full f1 disk from actual completed cells plus every missing-cell bound."""
import json,hashlib
from pathlib import Path
from flint import acb,arb,ctx
from p5_campaign import ROOT
from p5_d2_complete_coefficients import read,digest,verify_lineage,combine_main_disk,verify_upstream
ctx.prec=384;out=Path(__file__).parent
selection=ROOT/'data/raw/p5/D2_main_parent_selection_v1/selection_manifest.json';manifest=read(selection);c=manifest['cases'][0]
cells=ROOT/'data/raw/p5/D2_main_complex_cells_v1/cells';correction=ROOT/'data/raw/p5/D2_main_actual_corrections_v1/certificate.json';cor=read(correction)
verify_upstream(cor,correction,ROOT/'data/raw/p5/D2_main_correction_campaign_v1')
core=acb(0);outside=arb(0);ledger=[];missing=0
for row in c['cells']:
 p=cells/f"0_{row['j']+17:02d}_{row['k']+17:02d}.json";data=None
 if row['selected'] and p.exists():
  try:data=p.read_bytes();r=json.loads(data)
  except json.JSONDecodeError:data=None
 if data is None:
  outside+=arb(row['original_absolute_Gamma_cell_bound']).upper();missing+=1;continue
 if r['status']!='RIGOROUS_COMPLEX_PARENT_GAMMA_CELL':raise ValueError('unexpected cell failure')
 verify_lineage(r['kernel'],row);core+=acb(arb(r['real']),arb(r['imag']))
 ledger.append(dict(path=str(p.relative_to(ROOT)),sha256=hashlib.sha256(data).hexdigest()))
repeat=[arb(cor['cases'][k]['Gamma_complex_phase_modulus_upper']).upper() for k in [0,1]]
nonparent=arb(cor['cases'][4]['Gamma_complex_phase_modulus_upper']).upper()
disk=combine_main_disk(core,outside,repeat,nonparent,arb(0),arb(2))
result=dict(status='RIGOROUS_FULL_CONTINUUM_F1_INTERIM_DISK',f1=disk,actual_cells=len(ledger),norm_bounded_cells=missing,
 cell_ledger=ledger,selection_sha256=digest(selection),correction_sha256=digest(correction),implementation_sha256=digest(__file__),
 all_four_D2_coefficients_completed=False,scientific_gate_awarded=False,
 scope='The full f1 is enclosed already. Every missing selected and unselected cell is retained through its complete physical norm bound. Ongoing integration may tighten this disk; no D2 witness gate is awarded.')
(out/'certificate.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(disk,indent=2));print('ACTUAL CELLS',len(ledger))
