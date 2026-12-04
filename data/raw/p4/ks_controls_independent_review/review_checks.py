"""One-pass scoped independent review checks; writes only this review directory."""
from pathlib import Path
import json,hashlib,csv,contextlib,io,os
import sympy as s
import mpmath as mp
import p4_complex_absorption as ca
import p4_complex_assembly as ass
import p4_complex_controls as controls
ROOT=Path.cwd(); OUT=ROOT/'data/raw/p4/ks_controls_independent_review';raw=ROOT/'data/raw/p4'
r=s.symbols('r',positive=True); U,H=s.symbols('U H'); tt,tr,rr,t,p,phi=s.symbols('tt tr rr t p phi')
f=1-2/r;b=2/r;fp=s.diff(f,r);bp=s.diff(b,r)
pde=-(1+b)*tt+2*b*tr+f*rr+fp*p+bp*t-U*phi
G=-rr+2*tr+(r+2)/(2*r)*(p-t)-tt+(U-H)/f*phi
lhs=s.Rational(1,2)*(p-t)+2*(tr-tt)-H*phi
assert s.factor(lhs-f*G-pde)==0
sol=s.solve(pde,tt)[0]
G4=(1+(r-2)/(r+2))*(tr-rr)-(r+4)/(2*(r+2))*(t-p)+((U-H)/f+U/(1+b))*phi
assert s.factor((G-G4).subs(tt,sol))==0
potential=[]
for ell in (2,4):
 L=s.Rational((ell-1)*(ell+2),2)
 ul=2*L**2*(2*L+3)/(3*(L*r+3)**2)+2*L/(3*r*r)+2/r**3
 uh=s.factor(ul.subs(r,2)); cl=s.cancel((ul-uh)/f)
 assert cl.subs(r,2).is_finite
 potential.append(dict(ell=ell,UH=str(uh),cancelled_c=str(cl)))
# Direct coordinate-square coefficients, without invoking production PDE helper.
assert s.factor((b*b-1)/f+(1+b))==0
mp.mp.dps=150
labels=('coarse','medium','fine','boundary','regulator','rescaling','exchange')
counts={}
for label in labels:
 pref=raw/f'complex_A_{label}'
 ca.validate_metadata(label,Path(str(pref)+'_metadata.txt').read_text())
 rows=ass._read(pref,'_channels.csv');tails=ass._read(pref,'_tails.csv')
 ca.validate_raw_geometry(label,rows,tails)
 counts[label]=dict(channels=len(rows),tails=len(tails))
manifest=json.loads((raw/'complex_controls_source_v1/provenance.json').read_text())
for name,rec in manifest['files'].items():
 assert hashlib.sha256((ROOT/rec['archive']).read_bytes()).hexdigest()==rec['sha256']
parts=[];tparts=[]
for first in range(0,64,8):
 pref=raw/f'complex_A_boundary_nodes{first}_{first+7}'
 res=json.loads(Path(str(pref)+'_resources.json').read_text())
 assert res['returncode']==0 and set(res['input_sha256'])==set(manifest['files'])
 for name,digest in res['input_sha256'].items():assert digest==manifest['files'][name]['sha256']
 ca.validate_metadata('boundary',Path(str(pref)+'_metadata.txt').read_text())
 rows=ass._read(pref,'_channels.csv');tails=ass._read(pref,'_tails.csv')
 assert sorted({int(x['node']) for x in rows})==list(range(first,first+8))
 parts.append(rows);tparts.append(tails)
rows,tails=ass.merge_records('boundary',parts,tparts)
assert ass._csv_text(rows)==(raw/'complex_A_boundary_channels.csv').read_text()
assert ass._csv_text(tails)==(raw/'complex_A_boundary_tails.csv').read_text()
for file,digest in json.loads((raw/'complex_A_boundary_assembly.json').read_text())['output_sha256'].items():
 assert hashlib.sha256((ROOT/file).read_bytes()).hexdigest()==digest
# Execute unchanged comparison implementation, directing its output into review-owned tree.
replay=OUT/'replay_root'; rp=replay/'data/raw/p4';rp.mkdir(parents=True,exist_ok=True)
for label in labels:
 path=raw/f'complex_A_{label}_evaluated.json';(rp/path.name).symlink_to(os.path.relpath(path,rp)) if not (rp/path.name).exists() else None
for label in ('fine','rescaling'):
 path=raw/f'complex_A_{label}_channels.csv';(rp/path.name).symlink_to(os.path.relpath(path,rp)) if not (rp/path.name).exists() else None
controls.ROOT=replay
with contextlib.redirect_stdout(io.StringIO()):controls.main()
existing=json.loads((raw/'complex_controls_comparison.json').read_text()); replayed=json.loads((rp/'complex_controls_comparison.json').read_text())
assert replayed==existing
# Input digests in comparisons and evaluated records are independently checked.
for name,digest in existing['input_sha256'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest
for label in labels:
 d=json.loads((raw/f'complex_A_{label}_evaluated.json').read_text())
 for name,digest in d['input_sha256'].items():assert hashlib.sha256((raw/name).read_bytes()).hexdigest()==digest
summary=dict(status='SCOPED_REVIEW_CHECKS_PASS_NOT_PHYSICAL_VALIDATION',identities_1_to_4='exact symbolic checks passed',potentials=potential,geometry=counts,boundary_assembly='all eight terminal chunks and byte-identical merged channel/tail outputs verified',comparisons='unchanged implementation replay exactly matches stored JSON; input hashes verified',limitations='No new Julia GR calculation or PDE evolution; no interval claims or held-out evaluations.')
(OUT/'checks.json').write_text(json.dumps(summary,indent=2)+'\n'); print(json.dumps(summary,indent=2))
