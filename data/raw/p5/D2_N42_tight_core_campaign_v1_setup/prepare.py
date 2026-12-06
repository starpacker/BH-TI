"""Same complete source; conjugate real partners reuse canonical norm requests."""
import json,hashlib,importlib.util
from pathlib import Path
from flint import ctx
from p5_campaign import ROOT
from p5_d2_cross_coefficient_bounds import bound_case
from p5_compact_complement import old
ctx.prec=256;base=ROOT/'data/raw/p5/D2_N42_tight_core_campaign_v1_setup'
fd=json.loads((ROOT/'data/raw/p4/input_fourier_envelope/fourier_attempt2/fourier.json').read_text());ds=json.loads((ROOT/'data/raw/p4/input_fourier_envelope/attempt3/derivatives.json').read_text())
cases=[([2,4,4],[2,-4,2],['.35','-.50','.35']),([4,4,4],[-4,2,2],['-.50','.64','.35'])]
# This is an exact real-partner conjugation of the two actual H pairings.
# Every participating m is even, so no extra signed-reality factor occurs.
rows=[bound_case(ells,ms,carriers,96,old,fd,ds,inner_union=7) for ells,ms,carriers in cases]
p=base/'union7_complements.json';p.write_text(json.dumps(dict(cases=rows,scope='Original complete source and full spectra. Conjugated physical inputs give conjugate H, hence identical modulus. No frequency region is discarded.'),indent=2)+'\n')
source=(ROOT/'src/p5_cross_core_cells.py').read_text();start=source.index('CASES=');end=source.index('\n\n\ndef native_kernel_mass_factor',start)
source=source[:start]+'CASES='+repr(cases)+source[end:]
source=source.replace("ROOT/'data/raw/p5/D2_cross_bounds/union7_complement_v1.json'","ROOT/'data/raw/p5/D2_N42_tight_core_campaign_v1_setup/union7_complements.json'")
private=base/'private_core_manifest.py';private.write_text(source);spec=importlib.util.spec_from_file_location('_d2_output_core',private);module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
module.build(ROOT/'data/raw/p5/D2_N42_tight_core_campaign_v1',budget='1e-9',minimum_frequency='.06')
