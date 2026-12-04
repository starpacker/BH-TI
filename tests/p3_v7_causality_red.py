"""Regression reproducer: the v7 multiplier cannot pass causal admissibility."""
import importlib.util
from pathlib import Path
spec=importlib.util.spec_from_file_location('v7',Path(__file__).parent/'verify_phase3_route_o.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
y=5.0
# Any claim of this representative degree20 polynomial bound already fails here;
# the independent analytic argument proves failure for every fixed polynomial.
growth=abs(m.Phi_sym(1j*y,1j*y,-2j*y))
assert growth <= (1+y)**20, f'v7 CAUSAL GROWTH FAILURE: |Phi(iy,iy,-2iy)|={growth:.6e}; polynomial20={(1+y)**20:.6e}'
