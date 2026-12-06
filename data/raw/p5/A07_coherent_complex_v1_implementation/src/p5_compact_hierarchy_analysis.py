"""Actual compact core hierarchy, with no claim to control its missing spectrum."""
import argparse
import csv
import hashlib
import json
import re
from pathlib import Path
import mpmath as mp
from p5_campaign import ROOT, load_registration
from p5_reflection_jobs import CORE_SHA

PREREG = '129dd04e8d224dac4bb8b8831b17540f6f5eeb02'


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def assemble(directory, pair, width, kind, level, source_profile):
    claim = json.loads((directory/'claim.json').read_text())
    binding = json.loads((directory/'input_sha256.json').read_text())
    if (claim['pair'], claim['width'], claim['kind'], claim['order']) != (pair, width, kind, level[0]):
        raise ValueError('registered compact input/level mismatch')
    if claim['native_core_commit'] != CORE_SHA or claim['preregistration'] != PREREG:
        raise ValueError('wrong native core or registration')
    if claim['core_sigmas'] != level[1] or claim['input_Fourier_order'] != level[2]:
        raise ValueError('wrong physical frequency domain/input quadrature')
    if claim['source_profile'] != source_profile:
        raise ValueError('wrong source solver profile')
    for name in ['grid', 'profile']:
        if digest(directory/(name+'.csv')) != binding[name]:
            raise ValueError('native input changed')
    grid = list(csv.DictReader((directory/'grid.csv').open()))
    rows = list(csv.DictReader((directory/'data_nodes.csv').open()))
    if len(rows) != level[0]**2 or len(rows) != len(grid):
        raise ValueError('missing actual node data')
    z = lambda row, key: mp.mpc(row[key+'_re'], row[key+'_im'])
    cyclic = [mp.mpc(0) for _ in range(3)]
    absolute_mass = mp.mpf(0)
    for index, (row, original) in enumerate(zip(rows, grid)):
        if int(row['index']) != index or any(float(row[k]) != float(original[k]) for k in original):
            raise ValueError('native rows and physical grid disagree')
        if any(not mp.isfinite(mp.mpf(value)) for value in row.values()):
            raise ValueError('nonfinite physical data')
        values = [z(row, 'C'+str(k)) for k in (1, 2, 3)]
        if abs(sum(values)-z(row, 'K')) > mp.mpf('1e-12')*max(sum(map(abs, values)), mp.mpf('1e-40')):
            raise ValueError('incomplete cyclic kernel')
        for k in range(3):
            term = z(row, 'weight')*values[k]/(4*mp.pi)
            cyclic[k] += term
            absolute_mass += abs(term)
    native = mp.mpf(re.search(r'Gamma3=([^\s]+)', (directory/'data_complete.txt').read_text())[1])
    # This validates serial binary64 summation against high-precision replay;
    # it is not a physical solver-error tolerance. Strong cancellation occurs
    # inside AH2 diagonal quadratures. Scale rounding by the un-cancelled node
    # mass, using a conservative standard gamma_n model for products, serial
    # accumulation, decimal round trips and the final physical conversion.
    unit_roundoff = mp.mpf(2)**-53
    operations = 16*len(rows)+64
    gamma = operations*unit_roundoff/(1-operations*unit_roundoff)
    rounding = gamma*absolute_mass+64*len(rows)*mp.mpf(2)**-1074
    mismatch = abs(native-sum(cyclic).real)
    if mismatch > rounding:
        raise ValueError('native independent contraction differs')
    lineage = dict(directory=str(directory.relative_to(ROOT)), sha256={name:digest(directory/name) for name in [
        'claim.json', 'input_sha256.json', 'profile.csv', 'grid.csv', 'data_nodes.csv', 'data_complete.txt']})
    lineage['native_replay_arithmetic'] = dict(
        observed_absolute_gap=mp.nstr(mismatch,55),
        pre_integration_absolute_weighted_mass=mp.nstr(absolute_mass,55),
        conservative_gamma_n=mp.nstr(gamma,55),
        binary64_arithmetic_consistency_bound=mp.nstr(rounding,55),
        scope='Conditional standard IEEE normal-arithmetic forward summation check, with subnormal absolute allowance; NOT a total physical-error bound or change to scientific acceptance.')
    return cyclic, lineage


def build():
    mp.mp.dps = 90
    c = load_registration(ROOT, PREREG)
    resource_path = ROOT/'data/raw/p5/A_finite_refine_batch_v1/resources.json'
    resources = json.loads(resource_path.read_text())
    if len(resources['workers']) != 4 or any(row['returncode'] != 0 for row in resources['workers']):
        raise ValueError('completed native refinement batch required')
    frozen_path = ROOT/'configs/p5_A_frozen_phases_v1.json'
    frozen = json.loads(frozen_path.read_text())
    pair_text = lambda z: [mp.nstr(z.real, 55), mp.nstr(z.imag, 55)]
    profiles = {p['name']:p for p in c['numerics']['real_stationary_profiles']}
    result = []
    for witness in c['experiment_A']['witnesses']:
        pair, width = witness['pair'], witness['width']
        coarse = next(row for row in frozen['rows'] if row['pair'] == pair)
        # Coarse values are the immutable phase-freeze record; new levels are
        # independently rebuilt from actual terminal native rows below.
        values = {'coarse': {kind:[mp.mpc(*v)/(4*mp.pi) for v in data['weighted_C']]
                             for kind,data in coarse['terms'].items()}}
        lineage = []
        for label, level in [('medium', (32, 7, 1024)), ('fine', (48, 8, 2048))]:
            values[label] = {}
            for kind in ['XYZ', 'XXZ', 'YYZ']:
                directory = ROOT/f'data/raw/p5/A_finite/{pair}/{label}/{kind}/attempt1'
                values[label][kind], record = assemble(directory, pair, width, kind, level, profiles[label])
                lineage.append(record)
        full = {label:[data['XYZ'][k]+(data['XXZ'][k]+data['YYZ'][k])/2 for k in range(3)]
                for label,data in values.items()}
        phase = 2*mp.pi*coarse['selected_phase_index']/16
        sensitivities = []
        for left,right in [('coarse','medium'),('medium','fine')]:
            # Positive changes are combined before cyclic or repeated-parent
            # cancellation. Changing both grid and core is an empirical test.
            per_cyclic = [sum(abs(values[right][kind][k]-values[left][kind][k])*factor
                              for kind,factor in [('XYZ',1),('XXZ',mp.mpf('.5')),('YYZ',mp.mpf('.5'))])
                          for k in range(3)]
            sensitivities.append(dict(left=left,right=right,
                per_cyclic_absolute_change=[mp.nstr(v,55) for v in per_cyclic],
                positive_total_change=mp.nstr(sum(per_cyclic),55)))
        result.append(dict(pair=pair,width=width,frozen_phase_index=coarse['selected_phase_index'],
            levels={label:dict(full_complex_A3_coefficient=pair_text(sum(full[label])),
                              actual_A3_at_frozen_phase=mp.nstr(mp.re(sum(full[label])*mp.exp(1j*phase)),55),
                              full_cyclic_coefficients=[pair_text(z) for z in full[label]],
                              individual_terms={kind:[pair_text(z) for z in zs] for kind,zs in data.items()})
                    for label,data in values.items()},
            empirical_hierarchy_sensitivities=sensitivities,lineage=lineage))
    return dict(status='ACTUAL_PARENT_CORE_HIERARCHY_NOT_FULL_SPECTRAL_ACCEPTANCE',rows=result,
        scope='Complete three cyclic terms and repeated-parent contractions on the registered parent-frequency rectangles. Their omitted spectrum is NOT zero or bounded by this hierarchy.',
        required_spectral_control='Existing parent-only repeated-parent complement bounds are too broad. Supplemental reference-chart integration and/or stronger proved estimates are required before accepting a finite witness.',
        source_sha256=digest(Path(__file__)),phase_freeze_sha256=digest(frozen_path),
        batch_resources_sha256=digest(resource_path),scientific_gate_awarded=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    r = build()
    with args.out.open('x') as stream:
        json.dump(r, stream, indent=2)
        stream.write('\n')
    for row in r['rows']:
        print(row['pair'], {label:v['actual_A3_at_frozen_phase'] for label,v in row['levels'].items()})
