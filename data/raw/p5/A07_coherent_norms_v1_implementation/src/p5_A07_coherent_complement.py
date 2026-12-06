"""Exact-decimal full-spectrum complement of the ORIGINAL coherent A07 input.

Positive exact integer sums retain all repeated/cross terms. The far
domain is enlarged outward after shifting to each original input's own
carrier coordinates; no derivative/physical prior is added.
"""
import argparse
import hashlib
import json
import math
import time
from fractions import Fraction as F
from pathlib import Path

from flint import arb, ctx, fmpz_poly
from p5_campaign import ROOT
from p5_compact_complement import old, far_bound, upper_rational
from p5_input_bounds import normalization_interval
from p5_A07_coherent_core import global_polynomial


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def shifted_indices(index, sign):
    if sign not in [-1, 1]:
        raise ValueError('one original parent carrier shift required')
    step = arb.pi()/8
    if not 0 < arb(16)/5-8*step < step/2:
        raise ArithmeticError('translated Fourier cell coverage not verified')
    return [index+8, index+9] if sign == 1 else [index-9, index-8]


def verified_inputs():
    names = ['data/raw/p4/input_fourier_envelope/fourier_attempt2/fourier.json',
             'data/raw/p4/input_fourier_envelope/attempt3/derivatives.json']
    approved = json.loads((ROOT/'reports/phase_05/approved_baseline_sha256.json').read_text())['files']
    for name in names:
        if digest(ROOT/name) != approved[name]:
            raise ValueError('approved compact Fourier data changed')
    return [json.loads((ROOT/name).read_text()) for name in names]


def far_constants():
    _, derivatives = verified_inputs()
    M = [row['strict_integer_bound'] for row in derivatives['bounds']]
    P = global_polynomial()
    # Beyond midpoint max|tau|>255, at least one own parent coordinate
    # exceeds255-3.2. This ENLARGES the omitted domain for each triple.
    T = F(1259, 5)
    rows = []
    result = F(0)
    for kind, carriers, factor in [
            ('XXZ', [F(1, 4), F(1, 4), -F(3, 5)], F(1, 2)),
            ('XYZ', [F(1, 4), F(7, 20), -F(3, 5)], F(1)),
            ('YYZ', [F(7, 20), F(7, 20), -F(3, 5)], F(1, 2))]:
        chi = F(64)
        for ell, c in zip([2, 2, 4], carriers):
            g = old.GLOW[ell]
            if not old.ball(g*g) < (12 if ell == 2 else 180):
                raise ArithmeticError('physical chi normalization lower factor invalid')
            chi *= upper_rational(normalization_interval(old.ball(c), 64))/g
        value, choices = far_bound(P, carriers, 64, chi, M, T)
        result += factor*value
        rows.append(dict(kind=kind, exact_carriers=list(map(str, carriers)),
                         coherent_weight=str(factor), own_coordinate_far_start=str(T),
                         Gamma_far_exact=str(value), choices=choices))
    return old.ball(result).upper(), rows


def certify(outdir):
    ctx.prec = 384
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()
    fd, _ = verified_inputs()
    B = [old.quantize_upper(arb(row['Fourier_modulus_ball_upper']), 128) for row in fd['records']]
    J, n = 651, 29
    step = arb.pi()/8
    if not (J+arb(1)/2)*step > 255 or 2*J+1 >= len(B) or J+9 >= len(B):
        raise ArithmeticError('complete finite/far Fourier-cell coverage lost')
    coeff = []
    for ell, c in [(2, F(1, 4)), (2, F(7, 20)), (4, -F(3, 5))]:
        g = old.GLOW[ell]
        if not old.ball(g*g) < (12 if ell == 2 else 180):
            raise ArithmeticError('physical input chi normalization changed')
        coeff.append(old.quantize_upper(normalization_interval(old.ball(c), 64)/old.ball(g), 128))
    indices = list(range(-J, J+1))
    sums = list(range(-2*J, 2*J+1))
    # Each parent coefficient has denominator2^256, and already includes
    # BOTH prescribed carriers with their independently normalized chi.
    parent = [coeff[0]*max(B[abs(i)] for i in shifted_indices(j, 1))
              +coeff[1]*max(B[abs(i)] for i in shifted_indices(j, -1)) for j in indices]
    target = [coeff[2]*max(B[abs(q+d)] for d in [-1, 0, 1]) for q in sums]
    Q = [old.quantize_upper(abs(arb(3)/10+j*step/64)+step/(2*64), 40) for j in indices]
    Q3 = [old.quantize_upper(abs(-arb(3)/5-q*step/64)+step/64, 40) for q in sums]
    A = [[f*w**p for f, w in zip(parent, Q)] for p in range(12)]
    D = [[f*w**p for f, w in zip(target, Q3)] for p in range(12)]
    total = F(0)
    cache = {}
    for (p, q, r), coefficient in sorted(global_polynomial().items()):
        if (p, q) not in cache:
            cache[p, q] = list(fmpz_poly(A[p])*fmpz_poly(A[q]))
        whole = int(sum(v*w for v, w in zip(cache[p, q], D[r])))
        core = old.weighted_convolution(A[p][J-n:J+n+1], A[q][J-n:J+n+1],
                                        D[r][2*J-2*n:2*J+2*n+1])
        if whole < core:
            raise ArithmeticError('positive complement has overlapping core cells')
        total += coefficient*F(whole-core, 2**(3*256+40*(p+q+r)))
    # W³ from chi spectra, W^-2 from two Fourier variables, and physical
    # factor1/2 from G=.5 Gamma(P,P,Z). P contains the physical pi factors.
    finite = (32*old.ball(total)*step**2).upper()
    far, far_rows = far_constants()
    complete = (finite+far).upper()
    bindings = ['src/p5_A07_coherent_complement.py', 'src/p5_A07_coherent_core.py',
                'src/p5_compact_complement.py', 'src/p5_input_bounds.py',
                'data/raw/p4/input_fourier_envelope/spectral_complement_bound.py',
                'configs/p5_preregister.yaml', 'configs/p5_A_frozen_phases_v1.json',
                'data/raw/p5/A07_coherent_gauss_v1/manifest.json',
                'data/raw/p4/input_fourier_envelope/fourier_attempt2/fourier.json',
                'data/raw/p4/input_fourier_envelope/attempt3/derivatives.json']
    source_rows = old.polynomial()[1]
    bindings.extend(source_rows)
    result = dict(status='RIGOROUS_EXACT_INPUT_COHERENT_A07_CORE_COMPLEMENT',
                  physical_packet_carriers=['.25', '.35', '-.60'], width=64, frozen_phase_index=0,
                  finite_G_complement_upper=finite.str(100, more=True),
                  far_G_complement_upper=far.str(100, more=True),
                  complete_G_complement_upper=complete.str(100, more=True),
                  numerical_midpoint_only='.30', numerical_parent_indices=[-29, 29],
                  finite_sum_indices=[-J, J], midpoint_far_start='255',
                  physical_carrier_offsets_in_midpoint_tau=['16/5', '-16/5'],
                  far_expanded_original_input_domains=far_rows,
                  input_convention='EXACT_REGISTERED_DECIMALS_AND_CONTINUUM_NORMALIZATION',
                  whole_real_plane_and_soft_axes_retained=True,
                  all_coherent_cross_and_repeated_terms_retained=True,
                  dependencies_sha256={p: digest(ROOT/p) for p in bindings},
                  approved_complete_source_csv_sha256=source_rows,
                  source_rows_retained=345, full_core_integral_certified=False,
                  scientific_gate_awarded=False, elapsed_seconds=time.monotonic()-start)
    (outdir/'executed_source.py').write_bytes(Path(__file__).read_bytes())
    archive = outdir/'dependency_archive'
    archive.mkdir()
    for name, sha in result['dependencies_sha256'].items():
        path = ROOT/name
        (archive/(sha+path.suffix)).write_bytes(path.read_bytes())
    (outdir/'certificate.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: result[k] for k in ['status', 'finite_G_complement_upper',
                                          'far_G_complement_upper', 'complete_G_complement_upper']}, indent=2))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--outdir', required=True, type=Path)
    certify(parser.parse_args().outdir)
