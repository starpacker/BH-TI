"""Review-owned copies demonstrate clock/window admission weakness."""
from pathlib import Path
import csv,io,json,shutil
from p4_coupled_packet_analysis import analyze
root=Path.cwd();out=root/'data/raw/p4/coupled_time_component_review';source=root/'data/raw/p4/coupled_packet_T2_coarse_attempt1'
baseline=analyze(source)
with Path(str(source)+'_wave.csv').open() as stream:r=csv.DictReader(stream);names=r.fieldnames;rows=list(r)
results={'baseline':baseline,'fixtures':[]}
for name in ('truncated_early_history','decimated_output','wrong_T_clock'):
 target=out/'admission_fixture'/name/source.name;target.parent.mkdir(parents=True,exist_ok=True)
 for suffix in ('_resources.json','_claim.json','_metadata.txt'):shutil.copyfile(str(source)+suffix,str(target)+suffix)
 selected=[dict(row) for row in rows]
 if name=='truncated_early_history':selected=[row for row in selected if float(row['u'])>=0]
 elif name=='decimated_output':
  selected=selected[::2]
  if selected[-1]!=rows[-1]:selected.append(dict(rows[-1]))
 else:
  for row in selected:row['T']=str(float(row['T'])+123)
 with Path(str(target)+'_wave.csv').open('w') as stream:w=csv.DictWriter(stream,fieldnames=names,lineterminator='\n');w.writeheader();w.writerows(selected)
 result=analyze(target);results['fixtures'].append(dict(fixture=name,accepted=True,rows=result['rows'],u_start=result['u_start'],u_stop=result['u_stop'],gamma3=result['gamma3'],relative_gamma_change=(result['gamma3']-baseline['gamma3'])/abs(baseline['gamma3'])))
(out/'admission_checks.json').write_text(json.dumps(results,indent=2)+'\n');print(json.dumps(results,indent=2))
