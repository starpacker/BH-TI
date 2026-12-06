"""Fail-closed replay of actual finite-input E/B linear measurements."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

from flint import arb, ctx
from p5_finite_A2 import ROOT, source_frequency_complement


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def reduce_rows(grid, rows):
    expected = {(int(row['index']), parity) for row in grid for parity in ['even', 'odd']}
    keys = [(int(row['index']), row['parity']) for row in rows]
    if set(keys) != expected or len(keys) != len(expected):
        raise ValueError('missing/duplicate actual parity probability')
    inputs = {int(row['index']): row for row in grid}
    totals = {'even': 0., 'odd': 0.}
    probabilities = {}
    flux = 0.
    for row in rows:
        index = int(row['index'])
        g = inputs[index]
        if (int(row['ell']) != int(g['ell']) or float(row['omega']) != float(g['omega'])
                or float(row['spectral_weight']) != float(g['spectral_weight'])):
            raise ValueError('native node/physical spectral weight changed')
        T = float(row['T'])
        residual = float(row['flux_residual'])
        if row['retcode'] != 'Success' or not all(map(math.isfinite, [T, residual])) or T < 0:
            raise ValueError('failed/nonfinite native probability')
        totals[row['parity']] += float(g['spectral_weight'])*T/(32*math.pi**2)
        probabilities[index, row['parity']] = T
        flux = max(flux, residual)
    normalized_differences = []
    for index in inputs:
        TE, TB = [probabilities[index, p] for p in ['even', 'odd']]
        # Below the original resolved-probability scale use its original
        # absolute tolerance. Either parity reaching it requires relative.
        tolerance = 1e-4*TE if max(TE, TB) >= 1e-6 else 1e-10
        normalized_differences.append(abs(TE-TB)/tolerance if tolerance > 0 else math.inf)
    return dict(A2_core_E=totals['even'], A2_core_B=totals['odd'],
                absolute_core_E_B_difference=abs(totals['even']-totals['odd']),
                incoming_energy_core=sum(float(row['spectral_weight']) for row in grid)/(32*math.pi**2),
                maximum_flux_residual=flux,
                maximum_original_probability_tolerance_ratio=max(normalized_differences),
                pointwise_original_P4_2_tolerance_met=flux <= 1e-6 and max(normalized_differences) <= 1,
                rigorous_total_error_certificate=False)


def analyze(directory, outpath):
    ctx.prec = 384
    directory = Path(directory)
    resource = json.loads((directory/'resources.json').read_text())
    if any(row['returncode'] != 0 for row in resource['workers']):
        raise ValueError('native linear batch is incomplete or failed')
    cases = []
    evidence = {str((directory/'resources.json').relative_to(ROOT)): digest(directory/'resources.json')}
    for pair in ['A07', 'AH2']:
        levels = {}
        for label in ['coarse', 'medium', 'fine', 'boundary', 'horizon_regulator']:
            base = directory/pair/label
            claim = json.loads((base/'claim.json').read_text())
            if digest(base/'grid.csv') != claim['grid_sha256']:
                raise ValueError('physical input grid changed')
            marker = (base/'linear.csv.complete').read_text()
            if ('input_sha256='+digest(base/'grid.csv') not in marker
                    or 'output_sha256='+digest(base/'linear.csv') not in marker):
                raise ValueError('actual native output is incomplete/changed')
            complement = source_frequency_complement(pair, label)
            if complement != claim['spectral_complement']:
                raise ValueError('full-frequency component replay changed')
            grid = list(csv.DictReader((base/'grid.csv').open()))
            rows = list(csv.DictReader((base/'linear.csv').open()))
            result = reduce_rows(grid, rows)
            result['rigorous_omitted_spectrum_A2_upper'] = complement['A2_absolute_omitted_frequency_bound']
            levels[label] = result
            for filename in ['claim.json', 'grid.csv', 'linear.csv', 'linear.csv.complete']:
                evidence[str((base/filename).relative_to(ROOT))] = digest(base/filename)
        fine = levels['fine']
        errors = {}
        for parity in ['E', 'B']:
            key = 'A2_core_'+parity
            components = dict(coarse_medium=abs(levels['coarse'][key]-levels['medium'][key]),
                              medium_fine=abs(levels['medium'][key]-fine[key]))
            components.update({label: abs(levels[label][key]-fine[key])
                               for label in ['boundary', 'horizon_regulator']})
            components['rigorous_input_spectrum_complement'] = float(arb(fine['rigorous_omitted_spectrum_A2_upper']).upper())
            errors[parity] = dict(components=components, positive_empirical_sum=sum(components.values()))
        cases.append(dict(pair=pair, levels=levels, absolute_error_ledger=errors,
                          all_profiles_meet_original_P4_2=all(row['pointwise_original_P4_2_tolerance_met'] for row in levels.values()),
                          quadratic_matching_proof='theory/phase5/FLUX_MATCHING_AND_RESTRICTED_SYMMETRY.md',
                          error_scope='Full omitted spectrum rigorous; native ODE/quadrature/input Fourier convergence and boundary controls empirical. No total rigorous solver-error claim.'))
    result = dict(status='ACTUAL_FINITE_A2_PARITY_COMPARISON_EMPIRICAL_CORE_RIGOROUS_SPECTRAL_COMPLEMENT',
                  cases=cases, evidence_sha256=evidence, implementation_sha256=digest(__file__),
                  P5_2_awarded=False, scientific_gate_awarded=False)
    with Path(outpath).open('x') as handle:
        json.dump(result, handle, indent=2)
        handle.write('\n')
    print(json.dumps({case['pair']: dict(all_profiles_P4_2=case['all_profiles_meet_original_P4_2'],
           fine_A2_E=case['levels']['fine']['A2_core_E'], fine_A2_B=case['levels']['fine']['A2_core_B']) for case in cases}, indent=2))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--directory', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    analyze(args.directory.resolve(), args.out)
