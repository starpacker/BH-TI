"""Assemble actual XYZ/XXZ/YYZ data and freeze the registered coarse phase."""
import argparse,csv,hashlib,json,re
from pathlib import Path
import mpmath as mp
from p5_campaign import ROOT,load_registration

def build():
    mp.mp.dps=90;c=load_registration(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02');result=[]
    batch=ROOT/'data/raw/p5/A_finite_coarse_batch_v1'
    resources=json.loads((batch/'resources.json').read_text())
    if len(resources['workers'])!=4 or any(r['returncode']!=0 for r in resources['workers']):raise ValueError('complete native batch required')
    pair=lambda z:[mp.nstr(z.real,55),mp.nstr(z.imag,55)]
    z=lambda r,k:mp.mpc(r[k+'_re'],r[k+'_im'])
    for witness in c['experiment_A']['witnesses']:
        terms={};lineage=[]
        for kind in ['XYZ','XXZ','YYZ']:
            directory=ROOT/f"data/raw/p5/A_finite/{witness['pair']}/coarse/{kind}/attempt1"
            claim=json.loads((directory/'claim.json').read_text());binding=json.loads((directory/'input_sha256.json').read_text())
            if (claim['pair'],claim['width'],claim['kind'],claim['order'])!=(witness['pair'],witness['width'],kind,24):raise ValueError('wrong registered compact case')
            if hashlib.sha256((directory/'grid.csv').read_bytes()).hexdigest()!=binding['grid']:raise ValueError('input grid changed')
            grid=list(csv.DictReader((directory/'grid.csv').open()));rows=list(csv.DictReader((directory/'data_nodes.csv').open()));meta=(directory/'data_complete.txt').read_text()
            if len(rows)!=576 or len(grid)!=576 or [int(r['index']) for r in rows]!=list(range(576)):raise ValueError('missing/duplicate native frequency rows')
            Cs=[mp.mpc(0)]*3;maximum_W=mp.mpf(0)
            for row,g in zip(rows,grid):
                if any(float(row[k])!=float(g[k]) for k in g):raise ValueError('native frequencies/weights differ from input')
                if any(not mp.isfinite(mp.mpf(v)) for v in row.values()):raise ValueError('nonfinite native row')
                C=[z(row,'C'+str(k)) for k in [1,2,3]];K=z(row,'K')
                if abs(sum(C)-K)>mp.mpf('1e-12')*max(sum(map(abs,C)),mp.mpf('1e-40')):raise ValueError('missing cyclic contribution')
                weight=z(row,'weight');Cs=[u+weight*v for u,v in zip(Cs,C)]
                maximum_W=max(maximum_W,*(mp.mpf(row['W'+str(k)]) for k in [1,2,3]))
            gamma=sum(Cs)/(4*mp.pi);native=mp.mpf(re.search(r'Gamma3=([^\s]+)',meta)[1])
            if abs(gamma.real-native)>mp.mpf('1e-12')*max(sum(map(abs,Cs))/(4*mp.pi),mp.mpf('1e-30')):raise ValueError('native integrated coefficient mismatch')
            terms[kind]=dict(weighted_C=list(map(pair,Cs)),complex_Gamma_phase_coefficient=pair(gamma),maximum_Wronskian_diagnostic=mp.nstr(maximum_W,30))
            lineage.append(dict(directory=str(directory.relative_to(ROOT)),sha256={f:hashlib.sha256((directory/f).read_bytes()).hexdigest() for f in ['claim.json','grid.csv','data_nodes.csv','data_complete.txt','input_sha256.json']}))
        G={k:mp.mpc(*v['complex_Gamma_phase_coefficient']) for k,v in terms.items()}
        A=G['XYZ']+(G['XXZ']+G['YYZ'])/2
        # The exact phase form follows from the angular/polarization proof.
        # Opposite grid points are exactly negatives, so resolve their
        # guaranteed absolute-value tie by the registered smallest index.
        first=[mp.re(A*mp.exp(2j*mp.pi*j/16)) for j in range(8)];values=first+[-v for v in first]
        selected=max(range(16),key=lambda j:(abs(values[j]),-j))
        result.append(dict(pair=witness['pair'],width=witness['width'],terms=terms,full_A3_complex_phase_coefficient=pair(A),phase_values=[mp.nstr(v,55) for v in values],selected_phase_index=selected,selected_phase_rule=f'2*pi*{selected}/16',selected_full_A3=mp.nstr(values[selected],55),BBB='ANALYTIC_EVEN_L_ODD_AXIAL_ZERO',scope='Complete cyclic and repeated-component coarse quadrature; unsampled spectral/soft errors and refinement still pending',lineage=lineage))
    return dict(status='FROZEN_COARSE_PHASES_NOT_WITNESS_ACCEPTANCE',preregistration='129dd04e8d224dac4bb8b8831b17540f6f5eeb02',rows=result,selection='smallest registered phase index maximizing measured coarse full-history absolute defect; no post-refinement retuning',full_history_formula='A3=GammaXYZ+GammaXXZ/2+GammaYYZ/2',analysis_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),scientific_gate_PASS=False)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);a=p.parse_args();r=build()
    with a.out.open('x') as f:json.dump(r,f,indent=2);f.write('\n')
    for row in r['rows']:print(row['pair'],row['selected_phase_index'],row['selected_full_A3'])
