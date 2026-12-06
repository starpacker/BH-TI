"""Independent replay of terminal D2 core cell artifacts after driver failure."""
import argparse,hashlib,json
from pathlib import Path
from flint import arb,acb,ctx
from p5_campaign import ROOT


def read(p):return json.loads(Path(p).read_text())
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def aggregate_core(selection,directory):
    ctx.prec=384;selection=Path(selection).resolve();directory=Path(directory).resolve();s=read(selection);claim=read(directory/'claim.json');progress=read(directory/'progress.json')
    if claim['selection_sha256']!=digest(selection) or s['total_cells']!=1681:raise ValueError('wrong intended core manifest')
    rows=s['rows'];keys={(r['j'],r['k']) for r in rows};selected=[r for r in rows if r['selected']]
    if keys!={(j,k) for j in range(-20,21) for k in range(-20,21)} or len(rows)!=1681:raise ValueError('core partition has gaps or duplicates')
    if len(selected)!=s['selected_cells'] or progress['completed']!=len(selected) or progress['total']!=len(selected):raise ValueError('core integration not terminal')
    expected={f"{r['j']+20:02d}_{r['k']+20:02d}.json" for r in selected}
    if {p.name for p in (directory/'cells').glob('*.json')}!=expected:raise ValueError('actual cell inventory differs from required selected partition')
    snapshot=directory.parent/(directory.name+'_implementation');sources=read(snapshot/'source_sha256.json')
    for name,sha in sources.items():
        if digest(snapshot/'src'/name)!=sha:raise ValueError('executed numerical source archive changed')
    core=acb(0);remaining=arb(0);lineage=[]
    for row in rows:
        if not row['selected']:remaining+=arb(row['H_modulus_upper']).upper();continue
        p=directory/'cells'/f"{row['j']+20:02d}_{row['k']+20:02d}.json";r=read(p)
        if r['status']!='RIGOROUS_ACTUAL_SINGLE_OUTPUT_PAIRING_CELL':raise ValueError('a selected cell has no full-source complex result')
        meta=r['kernel']
        if (r['j'],r['k'])!=(row['j'],row['k']) or r['degree']!=claim['degree'] or meta['physical_quantity']!='single_B' or meta['response_target']!=2:raise ValueError('wrong physical cell output')
        if meta['implementation_sha256']!=sources['p5_taylor_packet_kernel.py']:raise ValueError('wrong actual kernel source')
        if [q['path'] for q in meta['profile_lineage']]!=row['paths'] or [q['sha256'] for q in meta['profile_lineage']]!=row['kernel']['profile_sha256']:raise ValueError('cell canonical profile lineage differs from positive norm certificate')
        for profile in meta['profile_lineage']:
            if digest(profile['path'])!=profile['sha256']:raise ValueError('canonical field artifact changed')
        core+=acb(arb(r['real']),arb(r['imag']));lineage.append(dict(path=str(p.relative_to(ROOT)),sha256=digest(p)))
    if remaining.upper()>arb(s['uncomputed_H_modulus_upper']).upper():raise ValueError('uncomputed positive remainder exceeds frozen bound')
    remainder=arb(s['uncomputed_H_modulus_upper']).upper();whole_core=(core+acb(arb(0,remainder),arb(0,remainder))).conjugate()
    native_path=ROOT/'results/phase05/D2_N42_projection_main_fine_v1.json';nominal=read(native_path)['H_V1a_core'];estimate=acb(str(nominal[0]),str(nominal[1]));E=abs(whole_core-estimate).upper()
    return dict(status='INDEPENDENTLY_REPLAYED_RIGOROUS_INTENDED_CORE_PAIRING',computed_cells=len(selected),uncomputed_cells=1681-len(selected),
        H_V1a_core_real=whole_core.real.str(100,more=True),H_V1a_core_imag=whole_core.imag.str(100,more=True),native_fine_core_absolute_error_upper=E.str(100,more=True),
        native_estimate_scope='The exact decimal numeric center serialized in the independently computed native fine-projection JSON. Its entire discrepancy from the exact continuum core is enclosed; no native rounding/source/grid error is assigned zero.',
        uncomputed_H_modulus_upper=remainder.str(100,more=True),selection_sha256=digest(selection),producer_claim_sha256=digest(directory/'claim.json'),producer_progress_sha256=digest(directory/'progress.json'),native_projection_sha256=digest(native_path),source_snapshot_hashes=sources,actual_cell_hashes=lineage,
        driver_failure_scope='All355 actual cell futures completed with0 cell failures. Original driver exited1 afterward because its runtime snapshot omitted the results resource link. This independent analyzer reads the preserved immutable outputs; no cell is restarted and no child exit code is fabricated.',
        native_core_error_certified=True,whole_physical_waveform_error_certified=False,scientific_gate_awarded=False,implementation_sha256=digest(__file__))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--selection',required=True,type=Path);p.add_argument('--directory',required=True,type=Path);p.add_argument('--outdir',required=True,type=Path);a=p.parse_args();r=aggregate_core(a.selection,a.directory);a.outdir.mkdir(parents=True,exist_ok=False)
    (a.outdir/'executed_source.py').write_bytes(Path(__file__).read_bytes());(a.outdir/'certificate.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['computed_cells'],r['native_fine_core_absolute_error_upper'],flush=True)
