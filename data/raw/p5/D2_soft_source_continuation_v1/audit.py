"""Exact-source algebra audit; the quantitative soft source norm is absent."""
import argparse
import hashlib
import json
from pathlib import Path
import sympy as sp
from flint import acb, arb, ctx
from p5_campaign import ROOT
from p3_v9_source import source_sha256, PINNED_SHA256
from p5_soft_source_matrix import SoftSourceMatrix, source_record, leading_branch_polynomials
from p5_raw_source_matrix import RawSourceMatrix


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def build():
    ctx.prec = 256
    if source_sha256() != PINNED_SHA256:
        raise ValueError('published physical source changed')
    u, v = sp.symbols('u v', real=True)
    cases = []
    dependencies = {}
    for angles, ms in [([2, 4, 4], [2, -4]), ([4, 4, 4], [-4, 2])]:
        path, record = source_record(angles)
        branches = leading_branch_polynomials(angles)
        general = {str(sig): str(value) for sig, value in branches.items()}
        soft = {str(sig): str(sp.factor(value.subs(v, -u))) for sig, value in branches.items()}
        new = SoftSourceMatrix(angles, ms, acb('.35'), acb('-.50'))
        old = RawSourceMatrix(angles, ms, acb('.35'), acb('-.50'))
        for r in [3, 10, 128]:
            values = [acb(1, '.2'), acb('.3', '-.1'), acb('.7', '.4'), acb('-.2', '.1')]
            a = new.source(*values, arb(r))
            b = old.source(*values, arb(r))*acb('.35')*acb('-.50')*acb('-.15')
            if not a.overlaps(b):
                raise ValueError('exact old-source pole-clearing identity failed')
        zero = SoftSourceMatrix(angles, ms, acb('.35'), acb('-.35'))
        if any(not value.is_finite() for value in zero.entries_z(arb(1)/10)):
            raise ValueError('continued matrix is not finite at output zero')
        cases.append(dict(angles=angles, magnetic=ms, complete_basis_entries=4,
                          exact_leading_branch_polynomials_before_common_angular_factor=general,
                          exact_v_equal_minus_u_branch_polynomials_before_common_angular_factor=soft,
                          nonsoft_identity_checks=3, output_zero_matrix_finite=True,
                          matrix_sha256=digest(path)))
        for p in [path, path.parent/'executed_source.py']:
            dependencies[str(p.relative_to(ROOT))] = digest(p)
        dependencies.update(record['approved_source_bindings'])
    for name in ['src/p5_soft_source_matrix.py', 'src/p5_raw_source_matrix.py',
                 'theory/phase5/SOFT_SOURCE_CONTINUATION.md',
                 'theory/phase5/SOFT_WEIGHTED_RADIAL_BOUND.md',
                 'data/raw/p5/D2_soft_source_continuation_v1/audit.py']:
        dependencies[name] = digest(ROOT/name)
    return dict(status='EXACT_COMPLETE_SOURCE_SOFT_CONTINUATION_ALGEBRA_NOT_WAVEFORM_NORM',
                source_sha256=PINNED_SHA256, cases=cases, dependencies_sha256=dependencies,
                numerator_representation='Qred=omega1*omega2*s*M_raw; M_raw=S_reg/f. Physical single-B formula retains1/s and both compact chi spectra.',
                quantitative_A_s_norm_computed=False, physical_memory_amplitude_computed=False,
                full_waveform_error_certified=False, physical_constraints_relaxed=False,
                scientific_gate_awarded=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    output = Path(__file__).with_name('certificate.json')
    result = build()
    if args.check:
        if result != json.loads(output.read_text()):
            raise ValueError('exact source-continuation replay changed')
    else:
        with output.open('x') as handle:
            json.dump(result, handle, indent=2)
            handle.write('\n')
    print(json.dumps(dict(status=result['status'], cases=len(result['cases']), replay_check=args.check,
                         quantitative_A_s_norm_computed=False)))
