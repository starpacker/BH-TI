"""Complete coherent-parent A07 contractions on a numerical midpoint lattice.

The midpoint .30 is never an incident carrier. Every selected computation
and every failed/uncomputed cell is charged before any witness acceptance.
"""
import argparse
import concurrent.futures
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
import traceback
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

from flint import acb, arb, ctx
from p5_campaign import ROOT
from p5_compact_complement import old
from p5_frequency_taylor_model import TM
from p5_packet_input_models import packet_news_model, fourier_model
from p5_input_bounds import normalization_interval
from p5_taylor_signed_tail import real_frequency_box
from p5_main_parent_norm import parent_kernel_modulus
from p5_frequency_profile_campaign import request_is_covered
import p3_v9_jost_certificate as jost


def read(path):
    return json.loads(Path(path).read_text())


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def validate_manifest(manifest):
    if manifest['status'] != 'FROZEN_MAIN_PARENT_FIELD_REQUESTS_NOT_PACKET_COEFFICIENTS' or len(manifest['cases']) != 1:
        raise ValueError('unchanged A07 coherent field request required')
    case = manifest['cases'][0]
    if (case['physical_packet_carriers'] != ['.25', '.35', '-.60']
            or case['computational_frequency_anchor'] != ['.30', '.30', '-.60']
            or case['width'] != 64 or case['frozen_phase_index'] != 0
            or case['parent_indices'] != [-29, 29] or not case['parent_coherent_sum']):
        raise ValueError('physical A07 input/phase or declared numerical geometry changed')
    for name, key in [('configs/p5_preregister.yaml', 'preregistration_sha256'),
                      ('configs/p5_A_frozen_phases_v1.json', 'phase_freeze_sha256')]:
        if digest(ROOT/name) != manifest[key]:
            raise ValueError('frozen physical input bytes changed')


def physical_cell(j, k):
    if not -29 <= j <= k <= 29:
        raise ValueError('upper-triangle registered numerical core cell required')
    step = arb.pi()/(8*64)
    H = step/2
    fs = [TM(arb(3)/10+j*step)+H*TM.variable(0),
          TM(arb(3)/10+k*step)+H*TM.variable(1)]
    fs.append(-fs[0]-fs[1])
    return fs, H


def nearest_indices(index):
    step = arb.pi()/8
    if not 8*step < arb(16)/5 < (8+arb(1)/2)*step:
        raise ArithmeticError('actual compact-input Fourier-center shift not proved')
    return index+8, index-8


def coherent_weight(fs, j, k):
    parents = []
    for f, index in zip(fs[:2], [j, k]):
        a, b = nearest_indices(index)
        parents.append(packet_news_model(f, '.25', 64, a)
                       +packet_news_model(f, '.35', 64, b))
    return parents[0]*parents[1]*packet_news_model(fs[2], '-.60', 64, -j-k)


def exchange_weight(j, k):
    if not -29 <= j <= k <= 29:
        raise ValueError('exchange reduction requires upper-triangle cell')
    return Fraction(1, 2) if j == k else Fraction(1)


@lru_cache(None)
def global_polynomial():
    path = ROOT/'data/raw/p4/input_fourier_envelope/spectral_complement_bound.py'
    baseline = read(ROOT/'reports/phase_05/approved_baseline_sha256.json')['files']
    if digest(path) != baseline[str(path.relative_to(ROOT))]:
        raise ValueError('approved complete-source majorant changed')
    return old.polynomial()[0]


def global_source_cell_bound(j, k):
    fs, H = physical_cell(j, k)
    omega = [real_frequency_box(f).abs_upper() for f in fs]
    P = sum((old.ball(coefficient)*omega[0]**a*omega[1]**b*omega[2]**c
             for (a, b, c), coefficient in global_polynomial().items()), arb(0))
    g2 = arb(12).sqrt()
    g4 = arb(180).sqrt()
    chi = []
    for f, index in zip(fs[:2], [j, k]):
        ia, ib = nearest_indices(index)
        pa = normalization_interval(arb('.25'), 64)*64/g2*fourier_model(64*(f-arb('.25')), ia)
        pb = normalization_interval(arb('.35'), 64)*64/g2*fourier_model(64*(f-arb('.35')), ib)
        chi.append(pa.abs_bound()+pb.abs_bound())
    pc = normalization_interval(arb('-.60'), 64)*64/g4*fourier_model(64*(fs[2]+arb('.60')), -j-k)
    # P ALREADY contains the physical cyclic/Fourier/energy constants.
    # Do not divide by16pi³ a second time here.
    return (old.ball(exchange_weight(j, k))*4*H**2*P*chi[0]*chi[1]*pc.abs_bound()).upper()


def norm_job(task):
    j, k, paths, failed_ids = task
    ctx.prec = 384
    TM.DEGREE, TM.STRIDE = 6, 13
    original = global_source_cell_bound(j, k)
    result = dict(j=j, k=k, paths=paths, failed_profile_ids=failed_ids,
                  global_source_G_cell_bound=original.str(100, more=True),
                  exchange_weight=str(exchange_weight(j, k)))
    if any(path is None for path in paths):
        return dict(result, status='FAILED_FIELD_RETAINS_COMPLETE_SOURCE_BOUND',
                    G_cell_modulus_upper=original.str(100, more=True))
    try:
        fs, H = physical_cell(j, k)
        kernel = parent_kernel_modulus(paths, list(map(real_frequency_box, fs)), [2, 2, 4], [2, 2, -4])
        mass = (old.ball(exchange_weight(j, k))*4*H**2*coherent_weight(fs, j, k).abs_bound()/(16*arb.pi()**3)).upper()
        candidate = (mass*arb(kernel['K_modulus_upper']).upper()).upper()
        bound = candidate if candidate < original else original
        return dict(result, status='COMPLETE_COHERENT_CELL_NORM', kernel=kernel,
                    physical_news_product_L1_mass_upper=mass.str(100, more=True),
                    G_cell_modulus_upper=bound.str(100, more=True))
    except Exception as error:
        return dict(result, status='NORM_FAILURE_RETAINS_COMPLETE_SOURCE_BOUND',
                    exception=repr(error), traceback=traceback.format_exc(),
                    G_cell_modulus_upper=original.str(100, more=True))


def verified_tasks(base):
    base = Path(base)
    manifest = read(base/'manifest.json')
    validate_manifest(manifest)
    resources = read(base/'profile_resources.json')
    if resources['manifest_sha256'] != digest(base/'manifest.json'):
        raise ValueError('actual field resource manifest changed')
    requests = {r['id']: r for r in manifest['profiles']}
    if len(resources['results']) != len(requests) or {r['id'] for r in resources['results']} != set(requests):
        raise ValueError('field campaign is incomplete or has duplicate returns')
    profiles = {}
    failures = []
    for item in resources['results']:
        if item['returncode'] != 0:
            profiles[item['id']] = None
            failures.append(item)
            continue
        path = ROOT/item['directory']/'profile.json.gz'
        if digest(path) != item['profile_sha256']:
            raise ValueError('actual canonical field bytes changed')
        with gzip.open(path, 'rt') as handle:
            profile = json.load(handle)
        if not request_is_covered(profile, requests[item['id']]):
            raise ValueError('actual canonical field domain misses part of its request')
        profiles[item['id']] = str(path.resolve())
    case = manifest['cases'][0]
    tasks = []
    for j in range(-29, 30):
        for k in range(j, 30):
            ids = [case['profile_ids']['u'][str(j)], case['profile_ids']['v'][str(k)],
                   case['profile_ids']['w'][str(-j-k)]]
            tasks.append((j, k, [profiles[key] for key in ids], [key for key in ids if profiles[key] is None]))
    ctx.prec = 384
    return tasks, failures


def select_cells(rows, budget):
    # Work ordering can use floating keys. The proof is the independent
    # positive outward re-sum of ALL rows left uncomputed.
    rows.sort(key=lambda r: float(arb(r['G_cell_modulus_upper']).upper()), reverse=True)
    remainder = sum((arb(r['G_cell_modulus_upper']).upper() for r in rows), arb(0))
    for row in rows:
        row['selected'] = False
    for row in rows:
        if not remainder > arb(budget):
            break
        if row['status'] != 'COMPLETE_COHERENT_CELL_NORM':
            continue
        row['selected'] = True
        remainder -= arb(row['G_cell_modulus_upper']).upper()
    return sum((arb(r['G_cell_modulus_upper']).upper() for r in rows if not r['selected']), arb(0)).upper()


def run_norms(base, outdir, workers, budget):
    ctx.prec = 384
    base, outdir = Path(base).resolve(), Path(outdir).resolve()
    tasks, failures = verified_tasks(base)
    outdir.mkdir(parents=True, exist_ok=False)
    (outdir/'cells').mkdir()
    sources = {p.name: digest(p) for p in Path(__file__).parent.glob('*.py')}
    claim = dict(status='RUNNING_A07_COHERENT_REAL_NORMS_NOT_COEFFICIENT', workers=workers,
                 base=str(base), manifest_sha256=digest(base/'manifest.json'),
                 profile_resources_sha256=digest(base/'profile_resources.json'),
                 physical_packet_carriers=['.25', '.35', '-.60'], width=64,
                 source_sha256=sources, pid=os.getpid(), field_failures_preserved=failures)
    (outdir/'claim.json').write_text(json.dumps(claim, indent=2)+'\n')
    start = time.monotonic()
    rows = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(norm_job, task) for task in tasks]
        for future in concurrent.futures.as_completed(futures):
            result = future.result()
            rows.append(result)
            (outdir/'cells'/f"{result['j']+29:02d}_{result['k']+29:02d}.json").write_text(json.dumps(result, indent=2)+'\n')
            progress = dict(completed=len(rows), total=len(tasks),
                            failed_or_fallback=sum(r['status'] != 'COMPLETE_COHERENT_CELL_NORM' for r in rows),
                            elapsed_seconds=time.monotonic()-start)
            (outdir/'progress.json').write_text(json.dumps(progress)+'\n')
            if len(rows) % 32 == 0 or len(rows) == len(tasks):
                print(json.dumps(progress), flush=True)
    remainder = select_cells(rows, budget)
    result = dict(status='FROZEN_A07_COHERENT_CELL_SELECTION_WITH_FULL_REMAINDER',
                  rows=rows, total_cells=len(rows), selected_cells=sum(r['selected'] for r in rows),
                  uncomputed_G_modulus_upper=remainder.str(100, more=True),
                  computational_budget=budget, computational_budget_met=remainder <= arb(budget),
                  claim_sha256=digest(outdir/'claim.json'), elapsed_seconds=time.monotonic()-start,
                  scientific_gate_awarded=False, full_spectrum_coefficient_certified=False)
    (outdir/'selection.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: result[k] for k in ['total_cells', 'selected_cells', 'uncomputed_G_modulus_upper', 'computational_budget_met']}), flush=True)


def complex_job(task):
    from p5_taylor_packet_kernel import kernel_taylor
    row, degree = task
    ctx.prec = 384
    TM.DEGREE, TM.STRIDE = degree, 2*degree+1
    started = time.monotonic()
    j, k = row['j'], row['k']
    fs, H = physical_cell(j, k)
    kernel, metadata = kernel_taylor(row['paths'], fs, [2, 2, 4], [2, 2, -4])
    integrand = kernel*coherent_weight(fs, j, k)
    value = integrand.integral()*old.ball(exchange_weight(j, k))*H**2/(16*arb.pi()**3)
    if not value.is_finite():
        raise ArithmeticError('nonfinite actual coherent full-K integral')
    return dict(status='RIGOROUS_A07_COHERENT_FULL_K_CELL', j=j, k=k, degree=degree,
                real=value.real.str(100, more=True), imag=value.imag.str(100, more=True),
                kernel=metadata, elapsed_seconds=time.monotonic()-started)


def run_complex(selection, outdir, workers, degree):
    ctx.prec = 384
    selection, outdir = Path(selection).resolve(), Path(outdir).resolve()
    manifest = read(selection)
    selected = [r for r in manifest['rows'] if r['selected']]
    outdir.mkdir(parents=True, exist_ok=False)
    (outdir/'cells').mkdir()
    sources = {p.name: digest(p) for p in Path(__file__).parent.glob('*.py')}
    claim = dict(status='RUNNING_ACTUAL_COHERENT_A07_COMPLEX_CELLS', selection=str(selection),
                 selection_sha256=digest(selection), workers=workers, degree=degree,
                 source_sha256=sources, pid=os.getpid())
    (outdir/'claim.json').write_text(json.dumps(claim, indent=2)+'\n')
    start = time.monotonic()
    done = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(complex_job, (row, degree)): row for row in selected}
        for future in concurrent.futures.as_completed(futures):
            row = futures[future]
            try:
                result = future.result()
            except Exception as error:
                result = dict(status='FAILED_COMPLEX_CELL_RETAINS_COMPLETE_NORM', j=row['j'], k=row['k'],
                    exception=repr(error), traceback=traceback.format_exc(),
                    retained_G_modulus_upper=row['G_cell_modulus_upper'])
            done.append(result)
            (outdir/'cells'/f"{row['j']+29:02d}_{row['k']+29:02d}.json").write_text(json.dumps(result, indent=2)+'\n')
            progress = dict(completed=len(done), total=len(selected),
                failures=sum(r['status'] != 'RIGOROUS_A07_COHERENT_FULL_K_CELL' for r in done),
                elapsed_seconds=time.monotonic()-start)
            (outdir/'progress.json').write_text(json.dumps(progress)+'\n')
            print(json.dumps(progress), flush=True)
    result = dict(status='TERMINAL_A07_COHERENT_COMPLEX_CELLS_NOT_FULL_COEFFICIENT',
                  cells=len(done), failures=sum(r['status'] != 'RIGOROUS_A07_COHERENT_FULL_K_CELL' for r in done),
                  claim_sha256=digest(outdir/'claim.json'), elapsed_seconds=time.monotonic()-start,
                  scientific_gate_awarded=False)
    (outdir/'result.json').write_text(json.dumps(result, indent=2)+'\n')


def bootstrap(args):
    outdir = Path(args.outdir).resolve()
    snapshot = outdir.parent/(outdir.name+'_implementation')
    snapshot.mkdir(exist_ok=False)
    (snapshot/'src').mkdir()
    for path in (ROOT/'src').glob('*.py'):
        shutil.copyfile(path, snapshot/'src'/path.name)
    for name in ['data', 'external', 'reports', 'configs', 'theory', 'results']:
        (snapshot/name).symlink_to(ROOT/name, target_is_directory=True)
    sources = {p.name: digest(p) for p in (snapshot/'src').glob('*.py')}
    (snapshot/'source_sha256.json').write_text(json.dumps(sources, indent=2)+'\n')
    env = dict(os.environ, PYTHONPATH=str(snapshot/'src')+os.pathsep+os.environ.get('PYTHONPATH', ''),
               OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    argv = [sys.executable, str(snapshot/'src'/Path(__file__).name), args.mode,
            '--outdir', str(outdir), '--workers', str(args.workers), '--snapshot-execution']
    if args.mode == 'norms':
        argv += ['--base', str(Path(args.base).resolve()), '--budget', args.budget]
    else:
        argv += ['--selection', str(Path(args.selection).resolve()), '--degree', str(args.degree)]
    return subprocess.run(argv, cwd=ROOT, env=env).returncode


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('mode', choices=['norms', 'complex'])
    parser.add_argument('--base', type=Path)
    parser.add_argument('--selection', type=Path)
    parser.add_argument('--outdir', required=True, type=Path)
    parser.add_argument('--workers', type=int, default=12)
    parser.add_argument('--budget', default='0.000002')
    parser.add_argument('--degree', type=int, default=8)
    parser.add_argument('--snapshot-execution', action='store_true')
    args = parser.parse_args()
    if not 1 <= args.workers <= 16:
        parser.error('at most16 one-thread numerical workers')
    if not args.snapshot_execution:
        raise SystemExit(bootstrap(args))
    if args.mode == 'norms':
        run_norms(args.base, args.outdir, args.workers, args.budget)
    else:
        run_complex(args.selection, args.outdir, args.workers, args.degree)
