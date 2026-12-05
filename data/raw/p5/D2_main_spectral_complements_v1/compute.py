"""Replay existing complete224 source majorants for the fixed D2 main inputs."""
import hashlib,json,time
from pathlib import Path
from flint import ctx,arb
from p5_campaign import ROOT,load_registration
from p5_compact_complement import old
from p5_d2_cross_coefficient_bounds import bound_case

ctx.prec=256
load_registration(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02')
started=time.monotonic();out=Path(__file__).resolve().parent
fdpath=ROOT/'data/raw/p4/input_fourier_envelope/fourier_attempt2/fourier.json'
dpath=ROOT/'data/raw/p4/input_fourier_envelope/attempt3/derivatives.json'
baseline=json.loads((ROOT/'reports/phase_05/approved_baseline_sha256.json').read_text())['files']
names=[fdpath,dpath,ROOT/'data/raw/p4/input_fourier_envelope/spectral_complement_bound.py']
for name in names:
    if hashlib.sha256(name.read_bytes()).hexdigest()!=baseline[str(name.relative_to(ROOT))]:raise ValueError('approved forward/input evidence changed')
P,sources=old.polynomial()
for name,digest in sources.items():
    if digest!=baseline[name]:raise ValueError('approved complete source inventory changed')
fd=json.loads(fdpath.read_text());ds=json.loads(dpath.read_text());rows=[]
for label,u,v in [('f1','.15','.35'),('f2_transfer','.23','.41')]:
    reference=str(-arb(u)-arb(v))
    for term,a,b in [('XYZ',u,v),('XXZ',u,u),('YYZ',v,v)]:
        # Exact decimal closure carrier, not a rounded float or display.
        ref='-.50' if label=='f1' else '-.64'
        row=bound_case([2,2,4],[2,2,-4],[a,b,ref],96,old,fd,ds,polynomial_override=P,inner_union=7)
        rows.append(dict(main=label,term=term,**row))
        print(json.dumps(dict(main=label,term=term,bound=row['Gamma_complex_phase_modulus_bound'])),flush=True)
result=dict(status='STRICT_D2_MAIN_SPECTRAL_COMPLEMENTS_REQUIRING_ACTUAL_INTERIOR_CERTIFICATES',rows=rows,
    source_inventory_sha256=sources,input_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in names},
    bound_helper_sha256=hashlib.sha256((ROOT/'src/p5_d2_cross_coefficient_bounds.py').read_bytes()).hexdigest(),
    helper_scope='Approved complete224/242/422 polynomial and actual original compact-time input spectra. All three cyclics; no physical frequency cutoff.',
    coefficient_conversion='Full main Gamma=XYZ+XXZ/2+YYZ/2; f1=Gamma_A01/2; f2=Gamma_AH2/sqrt(7). This file bounds complements only.',
    execution_source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),elapsed_seconds=time.monotonic()-started,
    all_four_D2_coefficients_completed=False,scientific_gate_awarded=False)
with (out/'complements.json').open('x') as h:json.dump(result,h,indent=2);h.write('\n')
