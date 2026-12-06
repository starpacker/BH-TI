"""Actual single-output pilot on the unchanged main D2 pairing chart."""
import json,hashlib,time
from pathlib import Path
from flint import arb,ctx
from p5_campaign import ROOT
from p5_taylor_packet_kernel import kernel_taylor
from p5_frequency_taylor_model import TM
from p5_packet_input_models import convolve_kernel_cell
from p5_main_parent_campaign import physical_cell
out=Path(__file__).parent
manifest=json.loads((ROOT/'data/raw/p5/D2_main_gauss_campaign_v1/manifest.json').read_text())
resources=json.loads((ROOT/'data/raw/p5/D2_main_gauss_campaign_v1/profile_resources.json').read_text())
profiles={r['id']:ROOT/r['directory']/'profile.json.gz' for r in resources['results'] if r['returncode']==0}
case=manifest['cases'][0]
paths=[profiles[case['profile_ids']['u']['0']],profiles[case['profile_ids']['w']['0']],out/'target_profile/attempt1/profile.json.gz']
ctx.prec=384;TM.DEGREE=8;TM.STRIDE=17
fs,H=physical_cell(dict(width=96,carriers=['.15','-.50','.35']),0,0)
started=time.monotonic();model,meta=kernel_taylor(paths,fs,[2,4,4],[2,-4,2],response_target=2)
point=model.value(arb(0),arb(0))
value,integrand=convolve_kernel_cell(model,fs,['.15','-.50','.35'],96,[0,0,0],H)
# H uses the Fourier measure(2pi)^-2, whereas Gamma adds1/(4pi).
value*=4*arb.pi()
r=dict(status='ACTUAL_SINGLE_OUTPUT_B_CORE_PILOT_NOT_FULL_PAIRING',B_center=str(point),H_conjugate_cell_real=str(value.real),H_conjugate_cell_imag=str(value.imag),
 H_cell_model_error=str((4*H**2*integrand.error/(4*arb.pi()**2)).upper()),kernel=meta,elapsed_seconds=time.monotonic()-started,
 implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),scientific_gate_awarded=False)
(out/'certificate.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps({k:v for k,v in r.items() if k!='kernel'},indent=2))
