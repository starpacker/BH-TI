"""Transfer the full-continuum physical coefficient certificate to frozen AH2.

No input/phase selection is made here. This closes the cubic component of
one registered witness, not its remaining numerical A2/control requirements
or the distinct A07 witness.
"""
import argparse
import contextlib
import hashlib
import io
import json
from pathlib import Path

from flint import acb, arb, ctx
from p5_campaign import ROOT, load_registration


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def validate_witness(witness):
    if (witness['pair'], witness['width'], witness['selected_phase_index']) != ('AH2', 96, 0):
        raise ValueError('conversion is only for the unchanged frozen AH2 width96 phase0')


def cubic_enclosure(f2, phase_index, native):
    if phase_index != 0:
        raise ValueError('the frozen AH2 phase is exactly zero')
    scale = arb(7).sqrt()
    scaled = acb(arb(f2['center_real']), arb(f2['center_imag']))*scale
    center = acb(scaled.real.mid(), scaled.imag.mid())
    intrinsic = (scaled.real.rad()**2+scaled.imag.rad()**2).sqrt()
    radius = (arb(f2['radius_upper']).upper()*scale.upper()+intrinsic).upper()
    native = acb(*map(arb, native))
    # Charge the actual independent native centering, not merely the
    # upstream disk radius. The scalar frozen-phase defect is Re(G).
    error = (radius+abs(native.real-center.real)).upper()
    complex_error = (radius+abs(native-center)).upper()
    lower = (center.real-radius).lower()
    upper = (center.real+radius).upper()
    resolved = lower > 10*error
    return dict(full_G_center_real=center.real.str(100, more=True),
                full_G_center_imag=center.imag.str(100, more=True),
                full_G_complex_disk_radius_upper=radius.str(100, more=True),
                actual_cubic_defect_lower=lower.str(100, more=True),
                actual_cubic_defect_upper=upper.str(100, more=True),
                native_fine_real=native.real.str(100, more=True),
                native_fine_imag=native.imag.str(100, more=True),
                native_fine_absolute_error_upper=error.str(100, more=True),
                native_fine_complex_error_upper=complex_error.str(100, more=True),
                actual_signal_over_native_scalar_error_lower=(lower/error).lower().str(100, more=True),
                cubic_defect_exceeds_ten_complete_errors=resolved,
                BBB='ANALYTIC_EVEN_L_ODD_AXIAL_ZERO')


def certify(outdir):
    from p5_d2_complete_coefficients import certify as replay_coefficients
    from p5_d2_theory_audit import audit
    ctx.prec = 384
    registration = load_registration(ROOT, '129dd04e8d224dac4bb8b8831b17540f6f5eeb02')
    if registration['experiment_A']['witnesses'] != [dict(pair='A07', width=64), dict(pair='AH2', width=96)]:
        raise ValueError('original two finite witnesses changed')
    frozen_path = ROOT/'configs/p5_A_frozen_phases_v1.json'
    frozen = json.loads(frozen_path.read_text())
    witness = next(row for row in frozen['rows'] if row['pair'] == 'AH2')
    validate_witness(witness)
    hierarchy_path = ROOT/'results/phase05/A_compact_core_hierarchy_v1.json'
    hierarchy = json.loads(hierarchy_path.read_text())
    if hierarchy['phase_freeze_sha256'] != digest(frozen_path):
        raise ValueError('native hierarchy did not use the frozen phase')
    row = next(row for row in hierarchy['rows'] if row['pair'] == 'AH2')
    if row['width'] != 96 or row['frozen_phase_index'] != 0:
        raise ValueError('native width/phase changed')
    native_files = {}
    for item in row['lineage']:
        directory = ROOT/item['directory']
        for filename, sha in item['sha256'].items():
            path = directory/filename
            if digest(path) != sha:
                raise ValueError('actual native hierarchy artifact changed: '+str(path))
            native_files[str(path.relative_to(ROOT))] = sha
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=False)
    upstream_path = ROOT/'data/raw/p5/D2_complete_coefficients_v1/certificate.json'
    upstream = json.loads(upstream_path.read_text())
    # Replay the established full-continuum integrator/aggregator, rather
    # than inferring a rigorous error from the native hierarchy agreement.
    with contextlib.redirect_stdout(io.StringIO()):
        replay = replay_coefficients(
            ROOT/'data/raw/p5/D2_main_parent_selection_v1/selection_manifest.json',
            ROOT/'data/raw/p5/D2_main_complex_cells_v1',
            ROOT/'data/raw/p5/D2_main_actual_corrections_v1/certificate.json',
            ROOT/'data/raw/p5/D2_cross_actual_coefficients_v1/certificate.json',
            outdir/'coefficient_replay')
    if replay != upstream:
        raise ValueError('full-continuum coefficient replay changed')
    # Bind every actual saved core cell as well as the parent declarations.
    for item in upstream['cell_resource_ledger']:
        if digest(ROOT/item['path']) != item['sha256']:
            raise ValueError('saved coefficient cell changed')
    symbolic = audit()
    (outdir/'angular_audit.json').write_text(json.dumps(symbolic, indent=2)+'\n')
    ctx.prec = 384
    bound = cubic_enclosure(upstream['coefficients']['f2'], 0,
                           row['levels']['fine']['full_complex_A3_coefficient'])
    bindings = ['configs/p5_preregister.yaml', str(frozen_path.relative_to(ROOT)),
                str(hierarchy_path.relative_to(ROOT)), str(upstream_path.relative_to(ROOT)),
                'src/p5_AH2_cubic_certificate.py', 'src/p5_d2_theory_audit.py',
                'theory/phase5/FLUX_MATCHING_AND_RESTRICTED_SYMMETRY.md']
    result = dict(status='RIGOROUS_FROZEN_AH2_FULL_CONTINUUM_CUBIC_DEFECT',
                  pair='AH2', width=96, frozen_phase_index=0,
                  physical_input_carriers=['.23', '.41', '-.64'],
                  conversion='G_AH2=sqrt(7)*f2; G=GammaXYZ+(GammaXXZ+GammaYYZ)/2; actual phase0 A3_EEE=Re(G), A3_BBB=0 by parity',
                  bound=bound,
                  analytical_incident_energy_and_A2_matching=True,
                  background_O3_time_translation_equivalence_excluded=True,
                  numerical_A2_finite_packet_comparison_complete=False,
                  remaining_requirements=['finite-packet numerical A2 comparison at original tolerance',
                                          'registered boundary/precision/control accounting',
                                          'separate A07 width64 witness and independent evolution closure'],
                  full_continuum_coefficient_replay_exact=True,
                  all_cyclic_repeated_and_soft_noncompact_terms_retained=True,
                  dependencies_sha256={p: digest(ROOT/p) for p in bindings},
                  native_files_sha256=native_files,
                  P5_2_awarded=False, scientific_gate_awarded=False)
    (outdir/'executed_source.py').write_bytes(Path(__file__).read_bytes())
    (outdir/'certificate.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(dict(status=result['status'], bound=bound, P5_2_awarded=False), indent=2))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--outdir', type=Path, required=True)
    certify(parser.parse_args().outdir)
