"""Independent polar/axial linear solves on the two registered finite inputs.

Only linear probabilities are computed here. Same-angular input interference
and the entire omitted Fourier spectrum are retained. No cubic gate is awarded.
"""
import argparse
import concurrent.futures
import csv
import hashlib
import json
import math
import os
import subprocess
import time
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np
from flint import arb, ctx
from p4_packet_inputs import Packet
from p5_campaign import ROOT, load_registration
from p5_input_bounds import normalization_interval, derivative_bounds
from p5_reflection_jobs import CORE_SHA

PREREG = '129dd04e8d224dac4bb8b8831b17540f6f5eeb02'


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def verify_committed_bytes(root, reference, paths):
    for relative in paths:
        try:
            approved = subprocess.check_output(['git', 'show', reference+':'+relative],
                                               cwd=root, stderr=subprocess.DEVNULL)
        except subprocess.CalledProcessError as exc:
            raise ValueError('executed source is not committed: '+relative) from exc
        if (Path(root)/relative).read_bytes() != approved:
            raise ValueError('executed source differs from committed bytes: '+relative)


@lru_cache(None)
def registration():
    return load_registration(ROOT, PREREG)


def profile_spec(label):
    level = {'coarse': (24, 6, 512), 'medium': (32, 7, 1024),
             'fine': (48, 8, 2048), 'boundary': (48, 8, 2048),
             'horizon_regulator': (48, 8, 2048)}
    if label not in level:
        raise ValueError('unregistered finite linear profile')
    physical = next(row for row in registration()['numerics']['real_stationary_profiles'] if row['name'] == label)
    n, sigma, fourier = level[label]
    return dict(**physical, quadrature_order=n, sigma=sigma,
                Fourier_order=fourier, parities=['even', 'odd'])


def witness_spec(pair):
    witness = next((row for row in registration()['experiment_A']['witnesses'] if row['pair'] == pair), None)
    if witness is None:
        raise ValueError('only the two preregistered finite witnesses')
    p = next(row for row in registration()['experiment_A']['pairs'] if row['id'] == pair)
    return witness['width'], Fraction(p['omega1']), Fraction(p['omega2'])


def merge_intervals(intervals):
    result = []
    for a, b in sorted(intervals):
        if not result or a > result[-1][1]:
            result.append([a, b])
        else:
            result[-1][1] = max(b, result[-1][1])
    return result


def make_grid(pair, label):
    width, a, b = witness_spec(pair)
    spec = profile_spec(label)
    half = spec['sigma']/width
    packets = [Packet(ell, float(w), width) for ell, w in [(2, a), (2, b), (4, -a-b)]]
    x, weights = np.polynomial.legendre.leggauss(spec['quadrature_order'])
    rows = []
    for ell, carriers in [(2, [float(a), float(b)]), (4, [float(a+b)])]:
        panels = []
        for low, high in merge_intervals([(c-half, c+half) for c in carriers]):
            # Retain the registered Gauss order per panel while avoiding
            # loss of resolution when the two actual parent cores overlap.
            midpoints = [(left+right)/2 for left, right in zip(carriers, carriers[1:])
                         if low < (left+right)/2 < high]
            boundaries = [low]+midpoints+[high]
            panels.extend(zip(boundaries, boundaries[1:]))
        for low, high in panels:
            if low <= 0:
                raise ValueError('these prescribed numerical cores must be positive')
            frequencies = (high+low)/2+(high-low)/2*x
            qweights = (high-low)/2*weights
            if ell == 2:
                plus = sum((p.news_spectrum(frequencies, spec['Fourier_order']) for p in packets[:2]))
                minus = sum((p.news_spectrum(-frequencies, spec['Fourier_order']) for p in packets[:2]))
            else:
                plus = packets[2].news_spectrum(frequencies, spec['Fourier_order'])
                minus = packets[2].news_spectrum(-frequencies, spec['Fourier_order'])
            for omega, q, density in zip(frequencies, qweights, abs(plus)**2+abs(minus)**2):
                rows.append(dict(index=len(rows), ell=ell, omega=float(omega),
                                 spectral_weight=float(q*density)))
    return rows


def source_frequency_complement(pair, label):
    """Passivity times exact compact-input L2 bounds, with no spectral cut."""
    width, a, b = witness_spec(pair)
    spec = profile_spec(label)
    # Charge binary carrier/domain rounding outward in the positive bound.
    sigma = arb(spec['sigma'])-arb(1)/10**10
    path = ROOT/'data/raw/p4/input_fourier_envelope/fourier_attempt2/fourier.json'
    approved = json.loads((ROOT/'reports/phase_05/approved_baseline_sha256.json').read_text())['files']
    if digest(path) != approved[str(path.relative_to(ROOT))]:
        raise ValueError('approved full Fourier envelope changed')
    records = json.loads(path.read_text())['records']
    M = derivative_bounds()
    step = arb.pi()/8
    T = arb(511)
    if not (len(records)-arb(1)/2)*step > T:
        raise ValueError('finite/far parent spectrum coverage lost')
    packet_bounds = []
    for carrier in [a, b, a+b]:
        om = arb(carrier.numerator)/carrier.denominator
        A = normalization_interval(om, width).upper()
        finite = arb(0)
        for j, item in enumerate(records):
            endpoint = (j+arb(1)/2)*step
            if endpoint.upper() <= sigma.lower():
                continue
            Fup = arb(item['Fourier_modulus_ball_upper']).upper()
            finite += Fup**2*(om+endpoint/width)**4
        finite = (2*A*A*width*step*finite).upper()
        candidates = []
        for p, Mp in enumerate(M):
            if 2*p <= 5:
                continue
            moment = sum((math.comb(4, h)*om**(4-h)/width**h
                          *T**(h+1-2*p)/(2*p-h-1) for h in range(5)), arb(0))
            candidates.append((2*A*A*width*Mp*Mp*moment).upper())
        far = min(candidates, key=lambda value: float(value.mid()))
        packet_bounds.append((finite+far).upper())
    # Outside the union, each parent is outside its own carrier core.
    # |Ja+Jb|²<=2|Ja|²+2|Jb|² retains all coherent interference.
    bound = ((2*packet_bounds[0]+2*packet_bounds[1]+packet_bounds[2])/(32*arb.pi()**2)).upper()
    return dict(A2_absolute_omitted_frequency_bound=bound.str(100, more=True),
                individual_complex_news_spectral_L2_bounds=[v.str(100, more=True) for v in packet_bounds],
                unbounded_Fourier_tail_included=True,
                same_angular_Cauchy_factor_included=True,
                mathematical_scope='Rigorous prescribed exact-input spectral component using physical 0<=T<=1. Numerical core integration/ODE errors are separate.',
                original_physical_spectrum_changed=False,
                positive_domain_rounding_charge='carrier-core radius sigma-1e-10 in dimensionless Fourier coordinates',
                Fourier_envelope_sha256=digest(path))


def run_worker(index, jobs, base, snapshot, config, driver):
    directory = base/f'worker{index}'
    directory.mkdir()
    manifest = directory/'jobs.csv'
    with manifest.open('x', newline='') as handle:
        writer = csv.writer(handle, lineterminator='\n')
        writer.writerow(['grid', 'output', 'radius', 'tolerance', 'horizon'])
        for case, profile in jobs:
            writer.writerow([str(case/'grid.csv'), str(case/'linear.csv'),
                             profile['radius'], profile['tolerance'], profile['horizon_exponent']])
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', JULIA_NUM_THREADS='1',
               JULIA_DEPOT_PATH=config['resources']['depot'], P5_CORE_SNAPSHOT=str(snapshot))
    command = [config['resources']['julia'], '--startup-file=no',
               '--project='+str(snapshot/'external/BlackHoleNonlinearities.jl'), str(driver), str(manifest)]
    start = time.monotonic()
    with (directory/'stdout.log').open('x') as log:
        child = subprocess.Popen(command, cwd=snapshot, env=env, stdout=log, stderr=subprocess.STDOUT)
        (directory/'pid.json').write_text(json.dumps(dict(pid=child.pid, parent_pid=os.getpid()))+'\n')
        code = child.wait()
    result = dict(returncode=code, wall_seconds=time.monotonic()-start, command=command)
    (directory/'resources.json').write_text(json.dumps(result, indent=2)+'\n')
    return result


def dispatch(outdir, snapshot, workers=4):
    ctx.prec = 384
    config = registration()
    snapshot = Path(snapshot).resolve()
    if subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=snapshot, text=True).strip() != CORE_SHA:
        raise ValueError('wrong immutable linear solver snapshot')
    sources = ['src/p5_finite_A2.py', 'src/jl/p5_finite_A2.jl', 'configs/p5_preregister.yaml']
    verify_committed_bytes(ROOT, 'HEAD', sources)
    native_sources = ['external/BlackHoleNonlinearities.jl/jl/HomogeneousSolutions.jl',
                      'external/BlackHoleNonlinearities.jl/Project.toml',
                      'external/BlackHoleNonlinearities.jl/Manifest.toml']
    verify_committed_bytes(snapshot, CORE_SHA, native_sources)
    outdir = Path(outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=False)
    inputs = outdir/'inputs'
    inputs.mkdir()
    for relative in sources:
        data = (ROOT/relative).read_bytes()
        (inputs/hashlib.sha256(data).hexdigest()).write_bytes(data)
    source = ROOT/'src/jl/p5_finite_A2.jl'
    driver = inputs/digest(source)
    claim = dict(status='RUNNING_LINEAR_FINITE_A2_NOT_VALIDATED', workers=workers,
                 preregistration=PREREG, core_commit=CORE_SHA,
                 implementation_commit=subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip(),
                 source_sha256={p: digest(ROOT/p) for p in sources},
                 native_homogeneous_sha256=digest(snapshot/'external/BlackHoleNonlinearities.jl/jl/HomogeneousSolutions.jl'),
                 scope='Independent actual E/B linear probabilities on coherent compact finite inputs. Not a nonlinear solver or gate award.')
    (outdir/'claim.json').write_text(json.dumps(claim, indent=2)+'\n')
    jobs = []
    for witness in config['experiment_A']['witnesses']:
        pair = witness['pair']
        for label in ['coarse', 'medium', 'fine', 'boundary', 'horizon_regulator']:
            spec = profile_spec(label)
            case = outdir/pair/label
            case.mkdir(parents=True)
            grid = make_grid(pair, label)
            with (case/'grid.csv').open('x', newline='') as handle:
                writer = csv.DictWriter(handle, fieldnames=list(grid[0]), lineterminator='\n')
                writer.writeheader()
                writer.writerows(grid)
            complement = source_frequency_complement(pair, label)
            (case/'claim.json').write_text(json.dumps(dict(pair=pair, width=witness['width'], spec=spec,
                grid_sha256=digest(case/'grid.csv'), spectral_complement=complement,
                physical_news_rule='2/(32pi)*1/(2pi) integral_R T_l |J_lm,total_hat|²; parent total includes Ja+Jb before modulus square'), indent=2)+'\n')
            jobs.append((case, spec))
    start = time.monotonic()
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(run_worker, i, jobs[i::workers], outdir, snapshot, config, driver) for i in range(workers)]
        results = [future.result() for future in futures]
    terminal = dict(workers=results, wall_seconds=time.monotonic()-start,
                    status='TERMINAL_LINEAR_FINITE_A2_NOT_VALIDATED')
    (outdir/'resources.json').write_text(json.dumps(terminal, indent=2)+'\n')
    return 0 if all(row['returncode'] == 0 for row in results) else 1


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--outdir', type=Path, required=True)
    parser.add_argument('--snapshot', type=Path, required=True)
    raise SystemExit(dispatch(**vars(parser.parse_args())))
