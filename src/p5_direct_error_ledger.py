"""Positive empirical direct-path uncertainty ledger for all frozen parameters.

No contour-path input. Certified determinant conditioning is used only as
an independently computed error component, never to change the raw answer.
"""
import argparse,hashlib,json
from pathlib import Path
import mpmath as mp
from flint import ctx
from p5_campaign import ROOT,load_registration,direct_spec
from p3_v9_overlap import parse_acb_ball
from p4_residue_error_ledger import exact_mid
from p4_direct_residue import physical_residue

def build():
    mp.mp.dps=110;ctx.prec=512;c=load_registration(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02')
    source='f3e87b816478b8a540a6caf3668fb827cd205917623ff62be4f462c409045327'
    linear_path=ROOT/'data/raw/p4/actual_conditioning.json';linear=json.loads(linear_path.read_text())
    if linear['status']!='CERTIFIED_ACTUAL_LINEAR_CONDITIONING':raise ValueError('certified linear factor required')
    D=parse_acb_ball(linear['determinant_derivative']);Dmid=mp.mpc(exact_mid(D.real),exact_mid(D.imag));Drad=exact_mid((D.real.rad()+D.imag.rad()).upper())
    Dlower=mp.mpf(linear['Dprime_modulus_lower']);z=lambda p:mp.mpc(*p);text=lambda x:mp.nstr(x,60)
    labels=['coarse','medium','fine','boundary','regulator','rescaling','precision','tail8','tail12','tail16','horizon1e-7','horizon1e-9']
    sector_names=['finite_horizon','horizon_leading_tail','finite_vertical','infinity_tail'];rows=[];lineage=[]
    for parameter in c['experiment_B']['parameters']:
        a=parameter['a'];data={}
        for label in labels:
            directory=ROOT/f'data/raw/p5/B/a{a}/direct/{label}/attempt1'
            claim=json.loads((directory/'claim.json').read_text());resources=json.loads((directory/'resources.json').read_text());r=json.loads((directory/'result.json').read_text())
            if resources['returncode']!=0 or r['a']!=a or r['spec']!=direct_spec(c,label) or r['target_identity_used'] is not False or r['phase3_source_sha256']!=source:raise ValueError('invalid independent registered direct execution')
            if r['source_code_sha256']!=claim['input_sha256']['src/p5_direct_residue.py']:raise ValueError('direct code provenance mismatch')
            if not all(mp.isfinite(z(r[name])) for name in ['physical_B_residue','full_source_overlap',*sector_names]):raise ValueError('nonfinite direct evidence')
            for name,digest in claim['input_sha256'].items():
                archive=directory/'inputs'/digest
                if not archive.is_file() or hashlib.sha256(archive.read_bytes()).hexdigest()!=digest:raise ValueError('changed native input archive')
            data[label]=r
            lineage.append(dict(a=a,label=label,directory=str(directory.relative_to(ROOT)),sha256={name:hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in ['claim.json','resources.json','result.json']}))
        fine=data['fine'];B=z(fine['physical_B_residue']);I=z(fine['full_source_overlap']);q=z(fine['q']);aa=mp.mpf(a);bb=q-aa
        Ain=list(map(z,fine['parent_Ain']));P=physical_residue(1,z(fine['Aout_q']),z(fine['Dprime']),*Ain,aa,bb)
        if abs(P*I-B)>mp.mpf('1e-42'):raise ValueError('raw direct Bondi normalization inconsistent')
        errors={}
        for left,right in [('coarse','medium'),('medium','fine')]:errors[left+'_'+right]=abs(z(data[left]['physical_B_residue'])-z(data[right]['physical_B_residue']))
        for label in labels[3:]:errors[label]=abs(z(data[label]['physical_B_residue'])-B)
        errors['horizon_leading_consistency']=abs(P)*mp.mpf(fine['horizon_leading_consistency'])
        errors['independent_certified_Dprime_component']=abs(B)*(abs(z(fine['Dprime'])-Dmid)+Drad)/Dlower
        errors['Dprime_internal_step_sensitivity']=abs(B)*max(abs(z(x)-z(fine['Dprime'])) for x in fine['Dprime_step_variants'])/Dlower
        u=sum(errors.values());sector_moduli={k:abs(z(fine[k])) for k in sector_names}
        cancellation=sum(sector_moduli.values())/abs(z(fine['raw_scaled_source_overlap']))
        # Moving a domain split redistributes two exact integral pieces;
        # report these absolute changes rather than mistaking them for an
        # error on an unchanged integration domain. Same for regulator terms.
        diagnostics={}
        for label in labels:
            r=data[label];scales=list(map(z,r['homogeneous_scales']));s=scales[0]*scales[1]
            diagnostics[label]={name:text(abs(z(r[name])/s-z(fine[name]))) for name in sector_names}
        rows.append(dict(a=a,role=parameter.get('role'),physical_B_residue=fine['physical_B_residue'],estimated_absolute_uncertainty=text(u),positive_error_components={k:text(v) for k,v in errors.items()},fine_source_sector_moduli={k:text(v) for k,v in sector_moduli.items()},finite_sector_cancellation_amplification=text(cancellation),absolute_normalized_sector_variations=diagnostics,resolved_nonzero_empirical=bool(abs(B)>10*u),finest_two_relative_change=text(abs(z(data['medium']['physical_B_residue'])-B)/abs(B)),interval_certificate=False))
    return dict(status='ACTUAL_FIVE_PARAMETER_DIRECT_EMPIRICAL_LEDGER',rows=rows,lineage=lineage,linear_conditioning_sha256=hashlib.sha256(linear_path.read_bytes()).hexdigest(),source_sha256=source,ledger_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),scope='Positive sensitivities of full direct residues plus independent certified linear determinant component; not a rigorous total nonlinear enclosure',limitations=['DOP853 fields remain binary64 even when source_digits increases','Successive-resolution differences and endpoint/tail controls are empirical','Physical source pole-location dependence is not independently interval enclosed for the new parameters','Sector changes with moving boundaries/regulator are reported separately because their exact domains/representatives differ'],contour_kernel_input=False,gate_PASS=False)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args();r=build()
    with a.out.open('x') as f:json.dump(r,f,indent=2);f.write('\n')
    for row in r['rows']:print(row['a'],row['estimated_absolute_uncertainty'],row['resolved_nonzero_empirical'])
