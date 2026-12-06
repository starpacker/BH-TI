"""Exact old convolution audit, then bounded output-pairing norm aggregation."""
import inspect,json,hashlib,subprocess,sys
from fractions import Fraction as F
from pathlib import Path
from flint import ctx
from p5_campaign import ROOT
import p5_d2_cross_coefficient_bounds as cross
from p5_compact_complement import old
ctx.prec=256;base=ROOT/'data/raw/p5/D2_N42_tight_core_campaign_v1';setup=Path(__file__).parent
source=inspect.getsource(cross.bound_case)
source=source.replace('sums={};total=F(0)','sums={};total=F(0);removed_total=F(0)')
source=source.replace('            value-=covered','            removed_total+=coefficient*F(covered,2**(384+Qbits*(p+q+r)))\n            value-=covered')
source=source.replace('return dict(ells=ells,magnetic=ms,','return dict(removed_coefficient_of_step_squared=str(chi*removed_total),ells=ells,magnetic=ms,')
(setup/'private_audit_bound_function.py').write_text(source)
namespace=dict(vars(cross));exec(compile(source,str(setup/'private_audit_bound_function.py'),'exec'),namespace)
fd=json.loads((ROOT/'data/raw/p4/input_fourier_envelope/fourier_attempt2/fourier.json').read_text());ds=json.loads((ROOT/'data/raw/p4/input_fourier_envelope/attempt3/derivatives.json').read_text())
payload=(base/'manifest.json').read_bytes();manifest=json.loads(payload);audit=[]
for c in manifest['cases']:
    r=namespace['bound_case'](c['ells'],c['magnetic'],c['carriers'],96,old,fd,ds,inner_union=7)
    explicit=sum((F(x['positive_majorant_coefficient_of_step_squared']) for x in c['cells']),F(0));removed=F(r['removed_coefficient_of_step_squared'])
    if explicit!=removed:raise ValueError('exact positive convolution/cell identity failed')
    audit.append(dict(carriers=c['carriers'],exact_positive_convolution_identity=True,removed_coefficient_of_step_squared=str(removed),explicit_cell_coefficient_of_step_squared=str(explicit)))
(base/'exact_convolution_audit.json').write_text(json.dumps(dict(status='EXACT_RATIONAL_DISJOINT_CELL_CONVOLUTION_IDENTITIES_VERIFIED',cases=audit,manifest_sha256=hashlib.sha256(payload).hexdigest(),audit_source_sha256=hashlib.sha256(source.encode()).hexdigest()),indent=2)+'\n')
s=(ROOT/'src/p5_cross_profile_aggregate.py').read_text()
s=s.replace("'src/p5_cross_profile_aggregate.py'","'data/raw/p5/D2_N42_tight_core_campaign_v1_setup/private_pairing_aggregate.py'")
s=s.replace("status='RIGOROUS_COMPLETE_CROSS_COEFFICIENT_MODULUS_ENCLOSURES'","status='RIGOROUS_FULL_CONTINUUM_OUTPUT_PAIRING_MODULUS_BOUNDS'")
a=s.index('        f12_complex_disk=');b=s.index("        physical_scope=",a)
s=s[:a]+'''        H_V1b_complex_disk=dict(center_real='0',center_imag='0',radius_upper=str((4*arb.pi()*g[0]).upper())),
        H_V2_complex_disk=dict(center_real='0',center_imag='0',radius_upper=str((4*arb.pi()*g[1]).upper())),
        coefficient_normalization='R-free source-overlap B bound; H=4pi times the old Gamma-normalized positive envelope. Cases are exact real-partner conjugates, all m even; moduli unchanged. No f12/f122 factors apply.',
''' +s[b:]
s=s.replace('all_four_D2_coefficients_completed=False','waveform_difference_certified=False')
s=s.replace("['f12_complex_disk','f122_complex_disk','all_four_D2_coefficients_completed']","['H_V1b_complex_disk','H_V2_complex_disk','waveform_difference_certified']")
p=setup/'private_pairing_aggregate.py';p.write_text(s)
subprocess.run([sys.executable,str(p),'--base',str(base),'--outdir',str(ROOT/'data/raw/p5/D2_N42_other_pairing_tight_bounds_v1'),'--workers','16','--wait'],check=True)
