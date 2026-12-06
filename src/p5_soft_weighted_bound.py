"""All-radius physical soft bound from the potential-weighted modulus identity.

The analytic proof in SOFT_WEIGHTED_RADIAL_BOUND.md is essential. These
outward calculations check constants and apply it to unchanged full-source
convolutions; they do not certify an unknown response-class norm.
"""
import argparse
import hashlib
import json
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx
from p5_campaign import ROOT
from p3_v9_source import PINNED_SHA256


def ball(value):
    if isinstance(value, arb):
        return value
    value = Fraction(value)
    return arb(value.numerator)/value.denominator


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def weighted_radial_bound(ell, k):
    if ell not in [2, 4]:
        raise ValueError('only the approved physical even l2/l4 potentials')
    k = ball(k)
    if not 0 < k <= arb(1)/64:
        raise ValueError('the proved domain is 0<k<=1/64')
    C = {2: 17, 4: 29}[ell]
    L = ell*(ell+1)
    return (k*(arb(16)/L+C*(arb(12)/L).sqrt()+64*C*k/L)).upper()


def verify_constants():
    margins = {}
    for ell, C in [(2, 17), (4, 29)]:
        L = ell*(ell+1)
        d = arb(1)/64
        values = dict(two_turning_radii=arb(L)/54-2*d*d,
                      radial_coefficient=32-weighted_radial_bound(ell, d)/d)
        if any(not value > 0 for value in values.values()):
            raise ArithmeticError('physical weighted-soft constant not verified')
        margins[str(ell)] = {key: value.str(100, more=True) for key, value in values.items()}
    return dict(status='VERIFIED_CONSTANTS_FOR_POTENTIAL_WEIGHTED_SOFT_BOUND',
                all_fixed_potential_constants_verified=True, margins=margins,
                inverse_response_prior_added=False, scientific_gate_awarded=False)


def transfer_complete_source_bound(old):
    if (old['status'] != 'RIGOROUS_COMPLETE_SOURCE_SOFT_WAVEFORM_NORM_UPPER_BOUND'
            or len(old['ells']) != 3 or any(ell not in [2, 4] for ell in old['ells'])
            or old['source_lineage']['source_sha256'] != PINNED_SHA256
            or old['source_lineage']['complete_source_rows'] != 115):
        raise ValueError('wrong physical source/potential certificate scope')
    d = ball(old['soft_radius'])
    if not 0 < d <= arb(1)/64:
        raise ValueError('the complete soft interval must lie within 1/64')
    K = {i: (arb(old[f'K{i}']).upper()/18).upper() for i in [0, 1]}
    if any(not value >= 0 for value in K.values()):
        raise ValueError('positive complete-source constants required')
    norm = ((K[1]+d*K[0])*(2*d/arb.pi()).sqrt()).upper()
    return dict(status='RIGOROUS_POTENTIAL_WEIGHTED_COMPLETE_SOURCE_SOFT_NORM_BOUND',
                parent_carriers=old['parent_carriers'], width=old['width'],
                ells=old['ells'], magnetic=old['magnetic'], soft_radius=old['soft_radius'],
                K0=K[0].str(100, more=True), K1=K[1].str(100, more=True),
                single_B_physical_real_pair_soft_L2_upper=norm.str(100, more=True),
                source_lineage=old['source_lineage'], parent_frequencies_omitted=0,
                inverse_response_prior_added=False, scientific_gate_awarded=False,
                physical_scope='Entire physical soft-output region and parent-frequency line. Single B real pair; mixed/phase factors still separate. No claim that the precision requirement is met.')


def certify(outdir):
    ctx.prec = 384
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=False)
    cases = {}
    evidence = {}
    for name in ['main', 'V1b', 'V2']:
        directory = ROOT/f'data/raw/p5/D2_N42_soft_source_{name}_v1'
        path = directory/'certificate.json'
        old = json.loads(path.read_text())
        if digest(directory/'executed_source.py') != old['implementation_sha256']:
            raise ValueError('original executed parent-convolution source changed')
        for relative, sha in old['dependency_sha256'].items():
            if digest(ROOT/relative) != sha:
                raise ValueError('original soft-convolution dependency changed: '+relative)
        source = ROOT/f"data/raw/p5/D2_cross_sources/{''.join(map(str,old['ells']))}/attempt1"
        for filename, key in [('complete_time_source_KS.csv', 'source_csv_sha256'),
                              ('certificate.json', 'source_certificate_sha256')]:
            if digest(source/filename) != old['source_lineage'][key]:
                raise ValueError('original complete source inventory changed')
        cases[name] = transfer_complete_source_bound(old)
        evidence[str(path.relative_to(ROOT))] = digest(path)
    dependencies = ['src/p5_soft_weighted_bound.py',
                    'theory/phase5/SOFT_WEIGHTED_RADIAL_BOUND.md',
                    'theory/phase5/SOFT_OUTPUT_TRANSFER_BOUND.md']
    result = dict(status='RIGOROUS_THREE_INTERACTION_SOFT_NORM_BOUNDS',
                  cases=cases, constant_check=verify_constants(),
                  evidence_sha256=evidence,
                  dependency_sha256={p: digest(ROOT/p) for p in dependencies},
                  scientific_gate_awarded=False)
    (outdir/'executed_source.py').write_bytes(Path(__file__).read_bytes())
    (outdir/'certificate.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({name: case['single_B_physical_real_pair_soft_L2_upper']
                      for name, case in cases.items()}, indent=2))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--outdir', type=Path, required=True)
    certify(parser.parse_args().outdir)
