import hashlib,json
from fractions import Fraction as F
from pathlib import Path
from flint import ctx
from p5_campaign import ROOT,load_registration
from p5_B_finite_packets import packet_jobs
from p5_finite_packet_normalization import compact_overlap
ctx.prec=384
c=load_registration(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02');out=Path(__file__).parent;rows=[]
for job in packet_jobs(c):
 a=F(job['a']);s=F(job['s']);carriers=[a,s-a,-s];Z,metadata=compact_overlap(carriers,job['width'])
 native=[float(job['a']),float(job['s'])-float(job['a']),-float(job['s'])]
 rows.append(dict(job,exact_rational_carriers=list(map(str,carriers)),native_carrier_rounding_defects=list(map(str,[F(x)-q for x,q in zip(native,carriers)])),**metadata))
bindings={}
for name in ['src/p5_finite_packet_normalization.py','src/p5_input_bounds.py','src/p5_B_finite_packets.py']:
 data=(ROOT/name).read_bytes();sha=hashlib.sha256(data).hexdigest();(out/(sha+'.py')).write_bytes(data);bindings[name]=sha
r=dict(status='RIGOROUS_COMPACT_INPUT_OVERLAPS_FOR_ALL170_B_PACKET_REQUESTS',rows=rows,preregistration_sha256=hashlib.sha256((ROOT/'configs/p5_preregister.yaml').read_bytes()).hexdigest(),dependencies_sha256=bindings,implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),bits=ctx.prec,
 scope='Only the exact prescribed compact inputs. Every overlap includes the full cutoff transition and continuum normalization. Native carrier/grid/input quadrature errors require separate forward propagation; no zero values are assigned to them.',
 physical_residue_reconstruction_certified=False,uniform_inverse_response_prior=False,scientific_gate_awarded=False)
(out/'certificate.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],len(rows),flush=True)
