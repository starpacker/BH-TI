"""Full-frequency positive majorants; transfer to output B awaits explicit review."""
import importlib.util,json,hashlib,time
from pathlib import Path
from flint import arb,ctx
from p5_campaign import ROOT,load_registration
from p5_d2_cross_coefficient_bounds import bound_case
ctx.prec=256;start=time.monotonic();load_registration(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02')
source=ROOT/'data/raw/p4/input_fourier_envelope/spectral_complement_bound.py';spec=importlib.util.spec_from_file_location('_p5_output_majorant',source);old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
fpath=ROOT/'data/raw/p4/input_fourier_envelope/fourier_attempt2/fourier.json';dpath=ROOT/'data/raw/p4/input_fourier_envelope/attempt3/derivatives.json'
baseline=json.loads((ROOT/'reports/phase_05/approved_baseline_sha256.json').read_text())['files']
for path in [source,fpath,dpath]:
 if hashlib.sha256(path.read_bytes()).hexdigest()!=baseline[str(path.relative_to(ROOT))]:raise ValueError('approved forward bound dependency changed')
fd=json.loads(fpath.read_text());ds=json.loads(dpath.read_text());answers=[]
for label,ells,ms,carriers in [('V1b',[2,4,4],[-2,4,-2],['-.35','.50','-.35']),('V2',[4,4,4],[4,-2,-2],['.50','-.64','-.35'])]:
 row=bound_case(ells,ms,carriers,96,old,fd,ds)
 row['component']=label;row['putative_H_modulus_upper_if_B_transfer_verified']=str((4*arb.pi()*arb(row['Gamma_complex_phase_modulus_bound']).upper()).upper());answers.append(row)
 print(label,row['putative_H_modulus_upper_if_B_transfer_verified'],flush=True)
result=dict(status='FULL_SOURCE_POSITIVE_MAJORANTS_COMPUTED_B_OUTPUT_TRANSFER_PENDING_REVIEW',cases=answers,
 scope='Full old positive source polynomial, all cyclic positive terms retained as a conservative envelope. Actual output pairing uses one B channel without reflected reference. The R-independent source-overlap derivation and factor4pi must be reviewed before these numbers are used as B bounds.',
 frequency_cutoff_imposed=False,scientific_gate_awarded=False,implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
 dependency_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [source,fpath,dpath,ROOT/'src/p5_d2_cross_coefficient_bounds.py',ROOT/'src/p5_compact_complement.py',ROOT/'src/p5_input_bounds.py']},elapsed_seconds=time.monotonic()-start)
(Path(__file__).parent/'certificate.json').write_text(json.dumps(result,indent=2)+'\n')
