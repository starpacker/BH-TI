"""Compare independently integrated gravitational residues to interval evidence.

This validates the direct gravitational path only, not a thermodynamic
reconstruction, not finite packets and not Phase4 completion.
"""
import json,math,hashlib
from pathlib import Path
import mpmath as mp
from flint import acb,arb,ctx
from p3_v9_source import source_sha256
from p3_v9_overlap import parse_acb_ball
ROOT=Path(__file__).resolve().parents[1]


def validate_runs(rows):
    if set(rows)!={'coarse','medium','fine','boundary','regulator','rescaling'}:raise ValueError('missing preregistered direct-path resolution/boundary run')
    for label,r in rows.items():
        if r.get('status')!='EXECUTED_DIRECT_GR_RESIDUE_ESTIMATED_ERRORS' or r.get('a')!='0.25' or r.get('target_identity_used') is not False:
            raise ValueError('invalid direct-path status, development label or forbidden identity shortcut')
        if r.get('phase3_source_sha256')!=source_sha256():raise ValueError('full source pin mismatch')
        if r['spec']['name']!=label:raise ValueError('wrong run identity')
        for key in ['physical_B_residue','full_source_overlap','Dprime']:
            if len(r[key])!=2 or any(not math.isfinite(float(x)) for x in r[key]):raise ValueError('nonfinite direct-path observable')
    return rows


def main():
    mp.mp.dps=70;ctx.prec=384
    rows=validate_runs({label:json.loads((ROOT/f'data/raw/p4/direct_residue_{label}.json').read_text()) for label in ('coarse','medium','fine','boundary','regulator','rescaling')})
    cert=json.loads((ROOT/'data/raw/p4/direct_residue_certificate.json').read_text())
    if cert['status']!='CERTIFIED_DIRECT_PHYSICAL_GR_RESIDUE' or cert['target_identity_used'] or cert['cyclic_kernel_input']:raise ValueError('invalid independent interval reference')
    bcert=parse_acb_ball(cert['physical_B_residue']);icert=parse_acb_ball(cert['source_overlap'])
    val=lambda r,k:mp.mpc(*r[k])
    fine=rows['fine'];bf=val(fine,'physical_B_residue');If=val(fine,'full_source_overlap');df=val(fine,'Dprime')
    b_envelope=sum(abs(val(r,'physical_B_residue')-bf) for k,r in rows.items() if k!='fine')
    i_envelope=sum(abs(val(r,'full_source_overlap')-If) for k,r in rows.items() if k!='fine')
    controls={label:abs(val(rows[label],'physical_B_residue')-bf)/abs(bf) for label in ('regulator','rescaling')}
    derivative_variation=sum(abs(mp.mpc(*x)-df) for x in fine['Dprime_step_variants'][:-1])
    if derivative_variation>=abs(df):raise ValueError('derivative uncertainty unresolved')
    b_derivative=abs(bf)*derivative_variation/(abs(df)-derivative_variation)
    horizon_error=mp.mpf(fine['horizon_leading_consistency'])
    b_horizon=abs(bf/If)*horizon_error
    uB=b_envelope+b_derivative+b_horizon
    uI=i_envelope+horizon_error
    to_mp=lambda x: mp.mpf(int(x.mid().man_exp()[0]))*mp.mpf(2)**int(x.mid().man_exp()[1])
    center=mp.mpc(to_mp(bcert.real),to_mp(bcert.imag))
    # Rigorous reference rectangle is charged by the l1 radius enclosing it.
    uref=to_mp((bcert.real.rad()+bcert.imag.rad()).upper())
    comparison=[]
    for name,r in rows.items():
        bp=acb(*r['physical_B_residue']);ip=acb(*r['full_source_overlap'])
        comparison.append(dict(variant=name,physical_B_interval_contains=bcert.contains(bp),
            source_overlap_interval_contains=icert.contains(ip),
            physical_B=[str(x) for x in r['physical_B_residue']],
            absolute_B_difference_from_fine=mp.nstr(abs(val(r,'physical_B_residue')-bf),25)))
    change=abs(bf-val(rows['medium'],'physical_B_residue'))/abs(bf)
    discrepancy=abs(bf-center)
    outcome=dict(status='DIRECT_GR_PATH_NUMERICALLY_VALIDATED_AT_DEVELOPMENT_ANCHOR',
        relative_fine_medium_change=mp.nstr(change,25),physical_B_fine=fine['physical_B_residue'],
        empirical_uB_absolute=mp.nstr(uB,25),empirical_uB_relative=mp.nstr(uB/abs(bf),25),
        empirical_uI_absolute=mp.nstr(uI,25),derivative_difference_contribution=mp.nstr(b_derivative,25),
        horizon_leading_contribution=mp.nstr(b_horizon,25),
        interval_reference_radius_upper=mp.nstr(uref,25),
        interval_comparison_absolute_difference=mp.nstr(discrepancy,25),
        agrees_with_combined_estimated_and_interval_error=discrepancy<=uB+uref,
        refinement_within_one_percent=change<=mp.mpf('.01'),estimated_error_within_one_percent=uB/abs(bf)<=mp.mpf('.01'),
        variants=comparison,coarse_not_in_sharp_interval='Retained coarse ODE result need not fit fine certified enclosure; no physical falsification inferred from unresolved coarse error.',
        uncertainty_scope='empirical convergence envelope plus derivative/horizon directions; separate interval reference is rigorous under stated proof inputs',
        control_relative_changes={k:mp.nstr(v,25) for k,v in controls.items()},
        regulator_and_rescaling_within_one_percent=all(v<=mp.mpf('.01') for v in controls.values()),
        thermodynamic_path_A_compared=False,finite_packet_time_evolution=False,
        source_sha256=source_sha256(),evidence_sha256={name:hashlib.sha256((ROOT/f'data/raw/p4/direct_residue_{name}.json').read_bytes()).hexdigest() for name in rows})
    if not outcome['agrees_with_combined_estimated_and_interval_error'] or not outcome['refinement_within_one_percent'] or not outcome['regulator_and_rescaling_within_one_percent']:raise ArithmeticError('direct-path comparison/refinement failed')
    (ROOT/'results/benchmarks/direct_residue_validation.json').write_text(json.dumps(outcome,indent=2)+'\n');print(json.dumps(outcome,indent=2))
if __name__=='__main__':main()
