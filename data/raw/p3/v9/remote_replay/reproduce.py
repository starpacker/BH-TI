"""Independent v9 proof replays; never replace author proof artifacts.

From repository root:
PYTHONPATH=/tmp/bhti-v9-python:src python3 data/raw/p3/v9/independent_review/reproduce.py
"""
from pathlib import Path
import hashlib
import json
import os
import platform
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[5]
OUT = Path(__file__).resolve().parent
os.chdir(ROOT)
sys.path.insert(0, str(ROOT / 'src'))
import flint
import sympy
import mpmath

commands = []
def run(name, args):
    command = [sys.executable, *args]
    commands.append({'name': name, 'argv': command, 'cwd': str(ROOT),
                     'PYTHONPATH': os.environ.get('PYTHONPATH', '')})
    with (OUT / (name + '.log')).open('w') as log:
        p = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
    if p.returncode:
        raise RuntimeError(f'{name}: exit {p.returncode}; see {name}.log')

metadata = {'python': sys.version, 'platform': platform.platform(),
            'python_flint': flint.__version__, 'FLINT': flint.__FLINT_VERSION__,
            'sympy': sympy.__version__, 'mpmath': mpmath.__version__,
            'scope': 'Independent re-execution of published algorithms, not an independent algorithm implementation.'}
(OUT / 'software.json').write_text(json.dumps(metadata, indent=2) + '\n')

run('source_tests', ['tests/test_p3_v9_source.py'])
run('parent_tests', ['tests/test_p3_v9_parent.py'])
run('jost', ['src/p3_v9_jost_certificate.py', '--center',
            'data/raw/p3/v9/jost_certificate_final.json', '--out',
            str(OUT / 'independent_v9_jost.json')])
run('finite', ['src/p3_v9_overlap.py', '--certified-finite', '--T', '80',
               '--eps', '.001', '--bits', '384', '--order', '60', '--gauss', '32',
               '--out', str(OUT / 'independent_v9_finite.json')])
run('horizon', ['-c', 'from p3_v9_overlap import certified_horizon_tail; '
                 f'certified_horizon_tail(fields_path={str(OUT / "independent_v9_finite_fields.json")!r}, '
                 f'out={str(OUT / "independent_v9_horizon.json")!r})'])
# The published infinity arithmetic routine has one hardcoded output path.
# Redirect that write only; its read dependencies and all calculation code remain unchanged.
run('infinity', ['-c',
    'from pathlib import Path; from unittest.mock import patch; '
    'import p3_v9_tail_bound as t; '
    'original=Path.write_text; '
    f'target=Path({str(ROOT / "data/raw/p3/v9/infinity_tail_certificate.json")!r}); '
    f'archive=Path({str(OUT / "independent_v9_infinity.json")!r}); '
    'redirect=lambda self,data,*a,**kw: original(archive if self==target else self,data,*a,**kw); '
    '\nwith patch.object(Path,"write_text",redirect): t.certificate()'])

from flint import arb, ctx
from p3_v9_overlap import parse_acb_ball
ctx.prec = 384
finite, horizon, infinity = [json.loads((OUT / ('independent_v9_' + k + '.json')).read_text())
                              for k in ['finite', 'horizon', 'infinity']]
center = parse_acb_ball(finite['finite_integral']) + parse_acb_ball(horizon['integral'])
radius = arb(infinity['bound']).upper()
lower = (abs(center).lower() - radius).lower()
assert lower > arb('.54')
result = {'status': 'INDEPENDENT_REPLAY_NONZERO_OVERLAP', 'center': str(center),
          'infinity_radius': str(radius), 'full_modulus_lower': str(lower),
          'scope': 'Recomputed finite/horizon/infinity-certificate arithmetic. The infinity rational jets are published proof inputs, not regenerated here.'}
(OUT / 'independent_v9_combined.json').write_text(json.dumps(result, indent=2) + '\n')
(OUT / 'combined.log').write_text(json.dumps(result, indent=2) + '\n')
(OUT / 'commands.json').write_text(json.dumps(commands, indent=2) + '\n')
inputs = ['src/p3_v9_jost_certificate.py', 'src/p3_v9_parent_certificate.py',
          'src/p3_v9_source.py', 'src/p3_v9_overlap.py', 'src/p3_v9_tail_bound.py',
          'data/raw/p3/v9/jost_certificate_final.json',
          'data/raw/p3/v9/tail_bound_preparation.json',
          'data/raw/p3/v9/overlap_finite_T80_fields.json',
          'theory/research_v9/SOURCE_TAIL_IDENTITIES.jsonl',
          'theory/research_v9/SOURCE_HORIZON_IDENTITIES.jsonl',
          'external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl']
manifest = {p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in inputs}
(OUT / 'input_sha256.json').write_text(json.dumps(manifest, indent=2) + '\n')
print(json.dumps(result, indent=2))
