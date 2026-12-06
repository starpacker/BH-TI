"""Actual continuous-kernel cell bounds and complete D2 cross coefficients.

Waits for canonical profiles, then uses a separate bounded process pool.
Original positive bounds remain for every uncomputed/failed cell and all
spectral complements. A zero-centered enclosure never means exact zero.
"""
import argparse,concurrent.futures,hashlib,json,os,subprocess,time
from pathlib import Path
from flint import arb,ctx
from p5_campaign import ROOT
from p5_profile_kernel_bound import bound_from_profiles
from p5_frequency_profile_campaign import request_is_covered


def verified_profile_path(entry):
    if entry['returncode']!=0:raise ValueError('canonical profile failed')
    path=ROOT/entry['directory']/'profile.json'
    if hashlib.sha256(path.read_bytes()).hexdigest()!=entry['profile_sha256']:raise ValueError('completed canonical profile changed')
    return path


def cell_job(task):
    case,index,paths,ells,ms=task
    return case,index,bound_from_profiles(paths,ells,ms)


def run(base,outdir,workers=16,wait=False):
    ctx.prec=256;base=Path(base).resolve();outdir=Path(outdir).resolve()
    if not 1<=workers<=16:raise ValueError('at most16independent kernel workers')
    outdir.mkdir(parents=True,exist_ok=False)
    start=time.monotonic();bindings={}
    for name in ['data/raw/p5/D2_N42_tight_core_campaign_v1_setup/private_pairing_aggregate_v2.py','src/p5_profile_kernel_bound.py','src/p5_regular_source_matrix.py',
        'src/p5_raw_source_matrix.py','src/p5_frequency_profile_campaign.py']:
        payload=(ROOT/name).read_bytes();digest=hashlib.sha256(payload).hexdigest();bindings[name]=digest
        (outdir/(digest+'.py')).write_bytes(payload)
    claim=dict(status='WAITING_FOR_PROFILES_NOT_A_COEFFICIENT',pid=os.getpid(),workers=workers,dependencies_sha256=bindings,
        source_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip())
    (outdir/'claim.json').write_text(json.dumps(claim,indent=2)+'\n')
    resource_path=base/'profile_resources_repaired_v1.json'
    while not resource_path.exists():
        if not wait:raise FileNotFoundError('profile campaign is not terminal')
        time.sleep(10)
    resource=json.loads(resource_path.read_text());manifest_path=base/'manifest.json';data=manifest_path.read_bytes()
    if hashlib.sha256(data).hexdigest()!=resource['manifest_sha256']:raise ValueError('frozen core manifest changed')
    manifest=json.loads(data);requests={r['id']:r for r in manifest['profiles']};profiles={}
    audit_path=base/'exact_convolution_audit.json';audit=json.loads(audit_path.read_text())
    if audit['manifest_sha256']!=hashlib.sha256(data).hexdigest() or not all(c['exact_positive_convolution_identity'] for c in audit['cases']):
        raise ValueError('exact spectral-cell/convolution coverage has not been verified')
    (outdir/'exact_convolution_audit.json').write_bytes(audit_path.read_bytes())
    if len(resource['results'])!=len(requests):raise ValueError('profile resource ledger is incomplete')
    for result in resource['results']:
        path=verified_profile_path(result);record=json.loads(path.read_text())
        if not request_is_covered(record,requests[result['id']]):raise ValueError('canonical profile does not cover the full requested cell')
        profiles[result['id']]=str(path)
    tasks=[];selected={};answers={};errors=[]
    for case_index,case in enumerate(manifest['cases']):
        answers[case_index]={}
        for index,row in enumerate(case['cells']):
            if not row['selected']:continue
            paths=[profiles[key] for key in row['profiles']]
            tasks.append((case_index,index,paths,case['ells'],case['magnetic']));selected[case_index,index]=row
    cellsdir=outdir/'cells';cellsdir.mkdir()
    for i in range(len(manifest['cases'])):(cellsdir/f'case{i}').mkdir()
    completed=0
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as executor:
        pending={executor.submit(cell_job,task):(task[0],task[1]) for task in tasks}
        for future in concurrent.futures.as_completed(pending):
            key=pending[future]
            try:
                case,index,result=future.result();answers[case][index]=result
                path=cellsdir/f'case{case}'/f'{index:05d}.json'
                with path.open('x') as h:json.dump(result,h,indent=2);h.write('\n')
            except Exception as exception:
                errors.append(dict(case=key[0],cell_index=key[1],error=repr(exception),scope='Entire original full-source cell bound retained'))
            completed+=1
            if completed%32==0 or completed==len(tasks):
                progress=dict(status='COMPUTING_ACTUAL_CONTINUOUS_CELL_BOUNDS',completed=completed,total=len(tasks),
                    errors=len(errors),elapsed_seconds=time.monotonic()-start)
                (outdir/'progress.json').write_text(json.dumps(progress,indent=2)+'\n');print(json.dumps(progress),flush=True)
    cases=[]
    for i,case in enumerate(manifest['cases']):
        total=arb(case['total_remaining_original_source_bound']).upper();source_fallback=0;improved=0
        core=arb(0);fallback=arb(0)
        for index,row in enumerate(case['cells']):
            if not row['selected']:continue
            original=arb(row['original_majorant_cell_upper']).upper()
            if index in answers[i]:
                candidate=(arb(row['physical_native_K_input_mass_upper']).upper()*arb(answers[i][index]['K_modulus_upper']).upper()).upper()
                contribution=min(original,candidate)
                if candidate<original:improved+=1
            else:contribution=original;source_fallback+=1;fallback+=original
            core+=contribution
        total+=core
        cases.append(dict(ells=case['ells'],magnetic=case['magnetic'],carriers=case['carriers'],
            Gamma_complex_phase_modulus_upper=str(total.upper()),original_uncomputed_and_spectral_complement_upper=case['total_remaining_original_source_bound'],
            computed_selected_cell_sum_upper=str(core.upper()),failed_selected_original_source_fallback_upper=str(fallback.upper()),
            improved_cells=improved,actual_certified_selected_cells=len(answers[i]),failed_selected_cells=source_fallback))
    g=[arb(c['Gamma_complex_phase_modulus_upper']).upper() for c in cases]
    result=dict(status='RIGOROUS_FULL_CONTINUUM_OUTPUT_PAIRING_MODULUS_BOUNDS',cases=cases,
        H_V1b_complex_disk=dict(center_real='0',center_imag='0',radius_upper=str((4*arb.pi()*g[0]).upper())),
        H_V2_complex_disk=dict(center_real='0',center_imag='0',radius_upper=str((4*arb.pi()*g[1]).upper())),
        coefficient_normalization='R-free source-overlap B bound; H=4pi times the old Gamma-normalized positive envelope. Cases are exact real-partner conjugates, all m even; moduli unchanged. No f12/f122 factors apply.',
        physical_scope='Original complete Einstein source and compact-time inputs. Every uncomputed or failed cell retains its original source majorant. Entire noncompact and low-frequency complement included.',
        zero_scope='Complex disks are rigorous enclosures, not assertions of exact zero.',
        manifest_sha256=hashlib.sha256(data).hexdigest(),profile_resources_sha256=hashlib.sha256(resource_path.read_bytes()).hexdigest(),
        exact_convolution_audit_sha256=hashlib.sha256(audit_path.read_bytes()).hexdigest(),
        dependencies_sha256=bindings,errors=errors,elapsed_seconds=time.monotonic()-start,
        waveform_difference_certified=False,scientific_gate_awarded=False)
    with (outdir/'certificate.json').open('x') as h:json.dump(result,h,indent=2);h.write('\n')
    print(json.dumps({key:result[key] for key in ['H_V1b_complex_disk','H_V2_complex_disk','waveform_difference_certified']}),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--base',required=True,type=Path);p.add_argument('--outdir',required=True,type=Path)
    p.add_argument('--workers',type=int,default=16);p.add_argument('--wait',action='store_true');a=p.parse_args()
    run(a.base,a.outdir,a.workers,a.wait)
