"""Full-continuum D2 coefficient disks; every uncomputed physical region is charged."""
import argparse,hashlib,json,math
from pathlib import Path
from flint import acb,arb,ctx
from p5_campaign import ROOT
from p3_v9_source import source_sha256,PINNED_SHA256
import p3_v9_jost_certificate as j


def read(path):return json.loads(Path(path).read_text())
def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def upper(value):return arb(value).upper()


def verify_positive_resum(value,recorded):
    # A saved outward upper endpoint need not overlap the interval sum
    # it bounds. Verify domination and keep the frozen larger bound.
    bound=upper(recorded)
    if not value.upper()<=bound:raise ValueError('uncomputed positive norm exceeds its frozen upper bound')
    return bound


def verify_lineage(kernel,row):
    records=kernel['profile_lineage']
    if [r['path'] for r in records]!=row['paths'] or [r['sha256'] for r in records]!=row['kernel']['profile_sha256']:
        raise ValueError('actual canonical profile lineage differs from the frozen certified selection')


def verify_upstream(certificate,path,base):
    base=Path(base);path=Path(path)
    for field,source in [('manifest_sha256',base/'manifest.json'),('profile_resources_sha256',base/'profile_resources.json'),
                         ('exact_convolution_audit_sha256',path.parent/'exact_convolution_audit.json')]:
        if digest(source)!=certificate[field]:raise ValueError('upstream correction/cross lineage changed: '+str(source))
    for name,sha in certificate['dependencies_sha256'].items():
        if digest(path.parent/(sha+'.py'))!=sha:raise ValueError('upstream executed source archive changed: '+name)
    upstream=read(base/'manifest.json')
    if len(upstream['cases'])!=len(certificate['cases']):raise ValueError('upstream physical case inventory changed')
    for specification,result in zip(upstream['cases'],certificate['cases']):
        for key in ['carriers','ells','magnetic']:
            if specification[key]!=result[key]:raise ValueError('upstream physical case metadata changed: '+key)
        if specification['width']!=96:raise ValueError('D2 registered width changed')
    if certificate['errors']:raise ValueError('upstream certificate has errors')


def combine_main_disk(core,parent_remainder,repeat_bounds,nonparent_bound,failed_bounds,divisor):
    # Divide first, charging the irrational angular divisor's rounding in
    # the complex coefficient ball; keep external disk errors as disks.
    scaled=core/divisor;center=acb(scaled.real.mid(),scaled.imag.mid())
    intrinsic=(scaled.real.rad()**2+scaled.imag.rad()**2).sqrt()
    repeated=sum(repeat_bounds,arb(0))/2
    external=upper(parent_remainder)+repeated+upper(nonparent_bound)+upper(failed_bounds)
    radius=j.up(intrinsic+external/divisor.lower())
    low=max(arb(0),center.abs_lower()-radius).lower();high=j.up(j.az(center)+radius)
    return dict(center_real=center.real.str(100,more=True),center_imag=center.imag.str(100,more=True),
        radius_upper=radius.str(100,more=True),modulus_lower=low.str(100,more=True),modulus_upper=high.str(100,more=True),
        parent_complex_arithmetic_radius=str(j.up(intrinsic)),
        complete_parent_uncomputed_Gamma_bound=str(upper(parent_remainder)),
        repeated_full_Gamma_bounds=list(map(str,repeat_bounds)),
        nonparent_XYZ_complete_Gamma_bound=str(upper(nonparent_bound)),
        failed_selected_Gamma_bound=str(upper(failed_bounds)),divisor=str(divisor))


def certify(selection,cells,corrections,cross,outdir):
    ctx.prec=384;paths=list(map(lambda p:Path(p).resolve(),[selection,cells,corrections,cross]));selection,cells,corrections,cross=paths
    if source_sha256()!=PINNED_SHA256:raise ValueError('published complete source changed')
    manifest=read(selection);claim=read(cells/'claim.json');terminal=read(cells/'result.json')
    if claim['selection_sha256']!=digest(selection) or terminal['claim_sha256']!=digest(cells/'claim.json'):
        raise ValueError('selected-cell lineage changed')
    source_dir=Path(claim['snapshot_directory'])/'src'
    if not source_dir.exists():source_dir=cells.parent/(cells.name+'_implementation')/'src'
    for name,sha in claim['implementation_sha256'].items():
        if digest(source_dir/name)!=sha:raise ValueError('executed numerical implementation changed')
    corrections_data=read(corrections);cross_data=read(cross)
    if corrections_data['status']!='RIGOROUS_COMPLETE_MAIN_HISTORY_CORRECTION_MODULUS_ENCLOSURES':raise ValueError('incomplete main corrections')
    if cross_data['status']!='RIGOROUS_COMPLETE_CROSS_COEFFICIENT_MODULUS_ENCLOSURES' or cross_data['errors']:raise ValueError('incomplete cross certificate')
    verify_upstream(corrections_data,corrections,ROOT/'data/raw/p5/D2_main_correction_campaign_v1')
    verify_upstream(cross_data,cross,ROOT/'data/raw/p5/D2_cross_core_campaign_v1')
    for ci,(carriers,kind) in enumerate([
        (['.15','.15','-.50'],'FULL_REPEATED_TRIPLE'),(['.35','.35','-.50'],'FULL_REPEATED_TRIPLE'),
        (['.23','.23','-.64'],'FULL_REPEATED_TRIPLE'),(['.41','.41','-.64'],'FULL_REPEATED_TRIPLE'),
        (['.15','.35','-.50'],'XYZ_OUTSIDE_PARENT_CORE'),(['.23','.41','-.64'],'XYZ_OUTSIDE_PARENT_CORE')]):
        row=corrections_data['cases'][ci]
        if row['ells']!=[2,2,4] or row['magnetic']!=[2,2,-4]:raise ValueError('main correction angular history changed')
        if row['carriers']!=carriers:raise ValueError('main correction physical history changed')
        # Existing producer's exact label is checked through structure below.
        if ci<4 and row['correction_kind']!='FULL_REPEATED_TRIPLE':raise ValueError('repeat correction incomplete')
        if ci>=4 and row['correction_kind']!='OUTSIDE_PARENT_CORE_OF_XYZ':raise ValueError('XYZ complement not identified')
    certificates={};audit=[];actual_files=[];expected_count=0
    for ci,c in enumerate(manifest['cases']):
        case=c['specification']
        if case['width']!=96 or case['carriers']!=[['.15','.35','-.50'],['.23','.41','-.64']][ci]:raise ValueError('registered main history changed')
        core=acb(0);fallback=arb(0);selected=0;unselected=arb(0)
        keys={(r['j'],r['k']) for r in c['cells']}
        if keys!={(a,b) for a in range(-17,18) for b in range(-17,18)} or len(c['cells'])!=1225:
            raise ValueError('parent cell coverage has a gap or duplicate')
        for row in c['cells']:
            if not row['selected']:
                unselected+=upper(row['original_absolute_Gamma_cell_bound']);continue
            selected+=1;path=cells/'cells'/f"{ci}_{row['j']+17:02d}_{row['k']+17:02d}.json";result=read(path)
            if (result['case_index'],result['j'],result['k'])!=(ci,row['j'],row['k']):raise ValueError('wrong actual coefficient cell')
            actual_files.append(dict(path=str(path.relative_to(ROOT)),sha256=digest(path)))
            if result['status']=='FAILED_CELL_RETAINS_ORIGINAL_COMPLETE_BOUND':fallback+=upper(row['original_absolute_Gamma_cell_bound']);continue
            if result['status']!='RIGOROUS_COMPLEX_PARENT_GAMMA_CELL' or result['degree']!=claim['degree']:raise ValueError('unrecognized cell result')
            verify_lineage(result['kernel'],row)
            if result['kernel']['implementation_sha256']!=claim['implementation_sha256']['p5_taylor_packet_kernel.py']:
                raise ValueError('kernel source binding changed')
            core+=acb(arb(result['real']),arb(result['imag']))
        if selected!=c['selected_cells']:raise ValueError('incomplete selected parent integral')
        expected_count+=selected
        unselected=verify_positive_resum(unselected,c['uncomputed_parent_Gamma_modulus_upper'])
        repeated=[upper(corrections_data['cases'][2*ci+k]['Gamma_complex_phase_modulus_upper']) for k in [0,1]]
        nonparent=upper(corrections_data['cases'][4+ci]['Gamma_complex_phase_modulus_upper'])
        divisor=arb(2) if ci==0 else arb(7).sqrt()
        certificates['f1' if ci==0 else 'f2']=combine_main_disk(core,unselected,repeated,nonparent,fallback,divisor)
        audit.append(dict(case=case['label'],core_real=core.real.str(100,more=True),core_imag=core.imag.str(100,more=True),
            selected_cells=selected,uncomputed_cells=1225-selected,failed_Gamma_bound=str(j.up(fallback))))
    if len(list((cells/'cells').glob('*.json')))!=expected_count or terminal['cells']!=expected_count:raise ValueError('cell inventory count changed')
    for label in ['f12','f122']:
        disk=cross_data[label+'_complex_disk'];R=upper(disk['radius_upper'])
        if disk['center_real']!='0' or disk['center_imag']!='0':raise ValueError('cross disk representation changed')
        certificates[label]=dict(**disk,modulus_lower='0',modulus_upper=str(R),scope='Rigorous full-continuum complex disk; center zero is a bound, not an assertion of a zero physical coefficient.')
    outdir=Path(outdir).resolve();outdir.mkdir(parents=True,exist_ok=False)
    result=dict(status='RIGOROUS_COMPLETE_FULL_CONTINUUM_D2_COEFFICIENT_DISKS',coefficients=certificates,
        all_four_D2_coefficients_completed=True,nonzero_main_coefficients=all(arb(certificates[k]['modulus_lower'])>0 for k in ['f1','f2']),
        phase_polynomial='F=c0+2Re[f1 exp(ix)+f2 exp(iy)+f12 exp(i(x-y))+f122 exp(i(x-2y))]',
        normalization='Gamma_complex=integral K Jhat1 Jhat2 Jhat3 domega1 domega2/(16 pi^3); K=C1+C2+C3; f1=(GammaXYZ+.5GammaXXZ+.5GammaYYZ)/2; f2=same_AH2/sqrt7.',
        spectral_scope='Entire original compact time window, full real frequency plane, all soft/noncompact leakage and every uncomputed cell retained in positive full-source bounds; no physical cutoffs imposed.',
        physical_scope='Full published exchange-summed Einstein EEE source; zero-past canonical fields; all signed sectors, cyclics, repeated/cross histories and physical real partners.',
        unchanged_preregistration=True,preregistration_sha256=digest(ROOT/'configs/p5_preregister.yaml'),source_sha256=PINNED_SHA256,
        evidence_sha256={str(p.relative_to(ROOT)):digest(p) for p in [selection,cells/'claim.json',cells/'result.json',corrections,cross]},
        cell_resource_ledger=actual_files,main_core_audit=audit,implementation_sha256=digest(__file__),
        scientific_gate_awarded=False,scope_limit='D2 coefficient and strict spectral-tail subtargets only. No assertion of an independently confirmed equal-absorption waveform pair or all Phase5 gates.')
    (outdir/'executed_source.py').write_bytes(Path(__file__).read_bytes());(outdir/'certificate.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k in ['status','coefficients','nonzero_main_coefficients']},indent=2))
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--selection',required=True);p.add_argument('--cells',required=True)
    p.add_argument('--corrections',required=True);p.add_argument('--cross',required=True);p.add_argument('--outdir',required=True);a=p.parse_args()
    certify(a.selection,a.cells,a.corrections,a.cross,a.outdir)
