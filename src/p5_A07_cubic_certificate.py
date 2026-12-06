"""Replay all three actual coherent A07 cyclic contractions before cancellation.

No coefficient/gate is awarded until the full intended partition, every
selected return and the independently certified entire complement exist.
"""
import argparse
import hashlib
import json
from pathlib import Path

from flint import acb, arb, ctx
from p5_campaign import ROOT
from p5_A07_coherent_core import (physical_cell, coherent_weight, exchange_weight,
                                 cell_filename, verified_tasks)
from p5_waveform_core_error import deserialize_model
from p5_frequency_taylor_model import TM
from p5_compact_complement import old


def read(path):
    return json.loads(Path(path).read_text())


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def verified_native_fine(hierarchy_path):
    """Authenticate and independently reassemble the actual native center."""
    import mpmath as mp
    from p5_campaign import load_registration
    from p5_compact_hierarchy_analysis import assemble
    registration = load_registration(ROOT, '129dd04e8d224dac4bb8b8831b17540f6f5eeb02')
    frozen_path = ROOT/'configs/p5_A_frozen_phases_v1.json'
    hierarchy = read(hierarchy_path)
    frozen = next(r for r in read(frozen_path)['rows'] if r['pair'] == 'A07')
    if (hierarchy['phase_freeze_sha256'] != digest(frozen_path)
            or frozen['width'] != 64 or frozen['selected_phase_index'] != 0):
        raise ValueError('native comparison requires the original frozen physical phase')
    row = next(r for r in hierarchy['rows'] if r['pair'] == 'A07')
    if row['width'] != 64 or row['frozen_phase_index'] != 0:
        raise ValueError('original A07 frozen native witness changed')
    directories = {str(ROOT/f'data/raw/p5/A_finite/A07/{level}/{kind}/attempt1')
                   for level in ['medium', 'fine'] for kind in ['XYZ', 'XXZ', 'YYZ']}
    if ({str(ROOT/r['directory']) for r in row['lineage']} != directories
            or len(row['lineage']) != 6):
        raise ValueError('native comparison requires all six original cyclic/repeated runs')
    filenames = {'claim.json', 'input_sha256.json', 'profile.csv', 'grid.csv',
                 'data_nodes.csv', 'data_complete.txt'}
    lineage = {}
    for item in row['lineage']:
        directory = ROOT/item['directory']
        if set(item['sha256']) != filenames:
            raise ValueError('native source/data lineage is incomplete')
        for filename, sha in item['sha256'].items():
            path = directory/filename
            if digest(path) != sha:
                raise ValueError('actual native hierarchy artifact changed: '+str(path))
            lineage[str(path.relative_to(ROOT))] = sha
    profiles = {r['name']: r for r in registration['numerics']['real_stationary_profiles']}
    with mp.workdps(90):
        for label, level in [('medium', (32, 7, 1024)), ('fine', (48, 8, 2048))]:
            terms = {kind: assemble(ROOT/f'data/raw/p5/A_finite/A07/{label}/{kind}/attempt1',
                                    'A07', 64, kind, level, profiles[label])[0]
                     for kind in ['XYZ', 'XXZ', 'YYZ']}
            actual = sum(terms['XYZ'])+(sum(terms['XXZ'])+sum(terms['YYZ']))/2
            recorded = row['levels'][label]['full_complex_A3_coefficient']
            # The hierarchy stores 55 significant decimal digits. This is
            # only their round-trip tolerance, never physical solver error.
            if abs(actual-mp.mpc(*recorded)) > mp.mpf('1e-54'):
                raise ValueError('native hierarchy center differs from actual raw cyclic replay')
    return acb(*map(arb, row['levels']['fine']['full_complex_A3_coefficient'])), lineage


def replay_cyclic_cell(cell, row):
    if (cell['status'] != 'RIGOROUS_A07_COHERENT_FULL_K_CELL'
            or (cell['j'], cell['k'], cell.get('subcell')) != (row['j'], row['k'], row.get('subcell'))):
        raise ValueError('actual source cell does not match the selected physical domain')
    degree = cell['degree']
    TM.DEGREE, TM.STRIDE = degree, 2*degree+1
    metadata = cell['kernel']
    if metadata['physical_quantity'] != 'cyclic_K' or [r['target'] for r in metadata['channels']] != [0, 1, 2]:
        raise ValueError('complete three-cyclic physical source required')
    if [r['sha256'] for r in metadata['profile_lineage']] != row['kernel']['profile_sha256']:
        raise ValueError('kernel canonical lineage differs from the frozen real norm')
    fs, H = physical_cell(row['j'], row['k'], row.get('subcell'))
    weight = coherent_weight(fs, row['j'], row['k'], row.get('subcell'))
    pref = old.ball(exchange_weight(row['j'], row['k'], row.get('subcell')))*H**2/(16*arb.pi()**3)
    values = [(deserialize_model(channel['C'])*weight).integral()*pref
              for channel in metadata['channels']]
    if not sum(values, acb(0)).overlaps(acb(arb(cell['real']), arb(cell['imag']))):
        raise ArithmeticError('independent before-cancellation replay misses saved full-K integral')
    return values


def combine_cyclic_enclosures(values, external, native):
    if len(values) != 3 or not arb(external) >= 0:
        raise ValueError('three absolute complex cyclic errors and positive external bound required')
    radii = [(value.real.rad()**2+value.imag.rad()**2).sqrt().upper() for value in values]
    summed_centers = sum((acb(value.real.mid(), value.imag.mid()) for value in values), acb(0))
    center = acb(summed_centers.real.mid(), summed_centers.imag.mid())
    rounding = (summed_centers.real.rad()**2+summed_centers.imag.rad()**2).sqrt()
    R = (sum(radii, arb(0))+arb(external).upper()+rounding).upper()
    native = acb(native)
    error = (abs(native.real-center.real)+R).upper()
    lower = max(arb(0), (abs(center.real).lower()-R).lower())
    return dict(full_G_center_real=center.real.str(100, more=True),
                full_G_center_imag=center.imag.str(100, more=True),
                full_complex_disk_radius_upper=R.str(100, more=True),
                actual_cubic_defect_lower=lower.str(100, more=True),
                native_fine_scalar_error_upper=error.str(100, more=True),
                native_fine_complex_error_upper=(abs(native-center)+R).upper().str(100, more=True),
                per_cyclic_complex_error_upper=[r.str(100, more=True) for r in radii],
                per_cyclic_core_centers=[dict(real=v.real.mid().str(100, more=True), imag=v.imag.mid().str(100, more=True)) for v in values],
                unallocated_positive_external_error_upper=arb(external).upper().str(100, more=True),
                cubic_defect_exceeds_ten_complete_errors=lower > 10*error,
                actual_signal_over_scalar_error_lower=(lower/error).lower().str(100, more=True))


def verify_snapshot(directory, claim):
    snapshot = directory.parent/(directory.name+'_implementation')
    record = read(snapshot/'source_sha256.json')
    if record != claim['source_sha256']:
        raise ValueError('actual numerical source snapshot manifest changed')
    for name, sha in record.items():
        if digest(snapshot/'src'/name) != sha:
            raise ValueError('actual executed numerical source changed: '+name)
    return record


def certify(norms, cells, complement, outdir):
    ctx.prec = 384
    norms, cells, complement = Path(norms).resolve(), Path(cells).resolve(), Path(complement).resolve()
    selection = read(norms/'selection.json')
    nclaim, cclaim = read(norms/'claim.json'), read(cells/'claim.json')
    terminal = read(cells/'result.json')
    if selection['claim_sha256'] != digest(norms/'claim.json') or cclaim['selection_sha256'] != digest(norms/'selection.json'):
        raise ValueError('actual selected-cell computation provenance changed')
    if terminal['claim_sha256'] != digest(cells/'claim.json'):
        raise ValueError('actual complex campaign terminal ledger changed')
    expected = {(j, k, su, sv) for j in range(-29, 30) for k in range(j, 30)
                for su in [0, 1] for sv in [0, 1] if j != k or su <= sv}
    actual = {(r['j'], r['k'], *r['subcell']) for r in selection['rows']}
    if actual != expected or len(selection['rows']) != 7021 or selection['total_cells'] != 7021:
        raise ValueError('intended whole coherent core has a gap, omission or duplicate')
    base = Path(nclaim['base'])
    if nclaim['manifest_sha256'] != digest(base/'manifest.json') or nclaim['profile_resources_sha256'] != digest(base/'profile_resources.json'):
        raise ValueError('coherent field manifest/resources changed')
    refined = Path(nclaim['target_refinement'])
    if (nclaim['target_refinement_manifest_sha256'] != digest(refined/'manifest.json')
            or nclaim['target_refinement_resources_sha256'] != digest(refined/'profile_resources.json')):
        raise ValueError('refined actual target fields changed')
    tasks, field_failures = verified_tasks(base, refined)
    geometry = {(j, k, *tile): paths for j, k, paths, failed, tile in tasks}
    for row in selection['rows']:
        if geometry[(row['j'], row['k'], *row['subcell'])] != row['paths']:
            raise ValueError('selected canonical field mapping differs from full real core')
    nsource = verify_snapshot(norms, nclaim)
    csource = verify_snapshot(cells, cclaim)
    selected = [r for r in selection['rows'] if r['selected']]
    files = {cell_filename(r) for r in selected}
    if (len(selected) != selection['selected_cells'] or terminal['cells'] != len(selected)
            or {p.name for p in (cells/'cells').glob('*.json')} != files):
        raise ValueError('selected actual complex-cell campaign is incomplete')
    core = [acb(0), acb(0), acb(0)]
    uncomputed = arb(0)
    failed = arb(0)
    lineage = []
    failures = []
    for row in selection['rows']:
        if not row['selected']:
            uncomputed += arb(row['G_cell_modulus_upper']).upper()
            continue
        path = cells/'cells'/cell_filename(row)
        item = read(path)
        lineage.append(dict(path=str(path), sha256=digest(path)))
        if item['status'] == 'FAILED_COMPLEX_CELL_RETAINS_COMPLETE_NORM':
            failed += arb(row['G_cell_modulus_upper']).upper()
            failures.append(dict(j=row['j'], k=row['k'], subcell=row['subcell'], exception=item['exception']))
            continue
        if item['kernel']['implementation_sha256'] != csource['p5_taylor_packet_kernel.py']:
            raise ValueError('actual physical kernel implementation mismatch')
        vals = replay_cyclic_cell(item, row)
        core = [a+b for a, b in zip(core, vals)]
    if uncomputed.upper() > arb(selection['uncomputed_G_modulus_upper']).upper():
        raise ValueError('uncomputed positive norm exceeds its frozen upper bound')
    # Keep the larger frozen endpoint, not a smaller re-sum from rounding.
    uncomputed = arb(selection['uncomputed_G_modulus_upper']).upper()
    tail = read(complement)
    if (tail['status'] != 'RIGOROUS_EXACT_INPUT_COHERENT_A07_CORE_COMPLEMENT'
            or tail['physical_packet_carriers'] != ['.25', '.35', '-.60']
            or tail['width'] != 64 or tail['numerical_parent_indices'] != [-29, 29]
            or tail['input_convention'] != 'EXACT_REGISTERED_DECIMALS_AND_CONTINUUM_NORMALIZATION'):
        raise ValueError('wrong physical input/domain spectral complement')
    for relative, sha in tail['dependencies_sha256'].items():
        if digest(ROOT/relative) != sha:
            raise ValueError('exact complement dependency changed: '+relative)
    outside = arb(tail['complete_G_complement_upper']).upper()
    native_path = ROOT/'results/phase05/A_compact_core_hierarchy_v1.json'
    estimate, native_files = verified_native_fine(native_path)
    bound = combine_cyclic_enclosures(core, uncomputed+failed+outside, estimate)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=False)
    result = dict(status='RIGOROUS_FROZEN_A07_FULL_CONTINUUM_CUBIC_ENCLOSURE',
                  physical_packet_carriers=['.25', '.35', '-.60'], width=64, frozen_phase_index=0,
                  bound=bound, intended_core_rectangles=7021, actual_complex_cells=len(selected)-len(failures),
                  failed_complex_cells_retaining_full_norm=failures, original_field_failures_preserved=field_failures,
                  uncomputed_core_G_upper=uncomputed.str(100, more=True),
                  failed_selected_G_upper=failed.upper().str(100, more=True),
                  entire_spectral_complement_G_upper=outside.str(100, more=True),
                  every_physical_cyclic_and_repeated_term_included=True,
                  input_energy_and_A2_analytic_matching=True, BBB='ANALYTIC_EVEN_L_ODD_AXIAL_ZERO',
                  evidence_sha256={str(p): digest(p) for p in [norms/'selection.json', norms/'claim.json', cells/'claim.json', cells/'result.json', complement, native_path]},
                  actual_cell_lineage=lineage, norm_source_sha256=nsource, complex_source_sha256=csource,
                  native_files_sha256=native_files,
                  implementation_sha256=digest(__file__),
                  P5_2_awarded=False, P5_3_awarded=False, scientific_gate_awarded=False,
                  scope='Full exact-input cubic enclosure with absolute per-cyclic errors before cancellation. Original finite-witness/control and independent-PDE gates require separate acceptance review; no full Phase5 claim.')
    (outdir/'executed_source.py').write_bytes(Path(__file__).read_bytes())
    (outdir/'certificate.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(dict(status=result['status'], bound=bound), indent=2))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--norms', type=Path, required=True)
    parser.add_argument('--cells', type=Path, required=True)
    parser.add_argument('--complement', type=Path, required=True)
    parser.add_argument('--outdir', type=Path, required=True)
    certify(**vars(parser.parse_args()))
