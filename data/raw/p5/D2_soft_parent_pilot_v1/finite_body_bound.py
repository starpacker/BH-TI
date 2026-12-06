"""One auxiliary parent rectangle; no whole source convolution or waveform."""
import argparse
import hashlib
import json
from pathlib import Path
from flint import acb, arb, ctx
from p5_campaign import ROOT
from p5_packet_kernel_boxes import load_profile
from p5_soft_source_matrix import SoftSourceMatrix
from p3_v9_jost_certificate import az


def build():
    ctx.prec = 384
    paths = [ROOT/'data/raw/p5/D2_main_gauss_campaign_v1/profiles/898bcecef6937486/attempt1/profile.json.gz',
             Path(__file__).parent/'ell4_minus015/attempt1/profile.json.gz']
    records = [load_profile(str(p.resolve())) for p in paths]
    frequencies = [acb(arb(arb(3)/20, arb(1)/4096)), acb(arb(-arb(3)/20, arb(1)/4096))]
    for record, frequency, ell in zip(records, frequencies, [2, 4]):
        if record['ell'] != ell or not abs(frequency.real-record['_center']).upper() < record['_scale']:
            raise ValueError('auxiliary parent rectangle not covered by actual canonical fields')
    matrix = SoftSourceMatrix([2, 4, 4], [2, -4], *frequencies)
    if len(matrix.rows) != 4:
        raise ValueError('all four complete-source basis entries required')
    if len(records[0]['panels']) != len(records[1]['panels']):
        raise ValueError('different pilot radial partitions')
    rows = []
    maximum = arb(0)
    previous = arb(17)/8
    for left, right in zip(records[0]['panels'], records[1]['panels']):
        if (left['left'], left['right']) != (right['left'], right['right']):
            raise ValueError('pilot radial domains differ')
        lo, hi = arb(left['left']), arb(left['right'])
        if lo != previous or not hi > lo:
            raise ValueError('gap in the finite-body radial partition')
        previous = hi
        radius = (hi-lo)/2
        if any(not radius <= arb(p['radial_analytic_radius']) for p in [left, right]):
            raise ValueError('saved Cauchy bounds do not cover the radial interval')
        r = arb((lo+hi)/2, radius)
        fields = [[arb(p['normalized_n_cauchy_modulus']).upper(),
                   arb(p['normalized_psi_cauchy_modulus']).upper()] for p in [left, right]]
        bound = arb(0)
        for (basis, _, _), entry in zip(matrix.rows, matrix.entries_z(1/r)):
            bound += az(entry)*fields[0][basis[0]]*fields[1][basis[1]]
        bound = (hi**2*bound).upper()
        maximum = max(maximum, bound).upper()
        rows.append(dict(left=left['left'], right=left['right'],
                         numerator_r_squared_modulus_upper=bound.str(100, more=True)))
    if previous != 128:
        raise ValueError('pilot does not cover its entire declared finite body')
    dependencies = [*paths, matrix.path, Path(__file__), ROOT/'src/p5_soft_source_matrix.py',
                    ROOT/'src/p5_packet_kernel_boxes.py']
    return dict(status='INTERVAL_AUXILIARY_NUMERATOR_PILOT_PENDING_INDEPENDENT_REVIEW',
                quantity='r^2*|u*v*(u+v)*M_raw(n2,psi2,n4,psi4)|; M_raw=S_reg/f',
                angles=[2, 4, 4], magnetic=[2, -4],
                parent_frequency_centers_exact=['3/20', '-3/20'],
                independent_parent_halfwidth_exact='1/4096', radial_interval=['17/8', '128'],
                all_four_complete_source_basis_entries=True,
                uniform_interval_modulus_upper=maximum.str(100, more=True), panels=rows,
                dependencies_sha256={str(p.resolve().relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in dependencies},
                compact_chi_weights_folded=False, parent_frequency_convolution_computed=False,
                horizon_and_infinity_included=False, source_A_s_bound_computed=False,
                full_waveform_error_certified=False, physical_constraints_relaxed=False,
                scientific_gate_awarded=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    result = build()
    path = Path(__file__).with_name('finite_body_bound.json')
    if args.check:
        if result != json.loads(path.read_text()):
            raise ValueError('auxiliary interval-numerator replay differs')
    else:
        with path.open('x') as handle:
            json.dump(result, handle, indent=2)
            handle.write('\n')
    print(json.dumps({k: result[k] for k in ['status', 'uniform_interval_modulus_upper',
                    'source_A_s_bound_computed', 'scientific_gate_awarded']}))
