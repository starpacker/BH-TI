"""Actual Zerilli probe invariants; these tests do not certify an overlap."""
import unittest
import importlib.util
from pathlib import Path
import sys
import mpmath as mp
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
P=ROOT/'src/p3_v9_overlap.py'
def module():
    assert P.exists(),'missing actual QNM overlap probe'
    spec=importlib.util.spec_from_file_location('overlap',P)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
class OverlapTests(unittest.TestCase):
    def test_horizon_recurrence_solves_actual_zerilli(self):
        m=module()
        with mp.workdps(50):
            w=mp.mpc('.559','-.094');r=mp.mpf('2.05');f=1-2/r
            for ell in (2,4):
                c=m.horizon_coeffs(w,ell,80);u=r-2
                n=m.polynomial(c,u)
                nr=m.polynomial([j*v for j,v in enumerate(c) if j],u)
                nrr=m.polynomial([j*(j-1)*v for j,v in enumerate(c) if j>=2],u)
                residual=f*nrr+(2/r**2-2j*w)*nr-m.potential_u(r,ell)*n
                self.assertLess(abs(residual),mp.mpf('1e-42'))
    def test_l4_potential_matches_certified_linear_engine(self):
        m=module()
        with mp.workdps(40):
            r=mp.mpc(3,5)
            self.assertLess(abs(m.potential_u(r,4)-(126/(3*r+1)**2+6/r**2+2/r**3)),mp.mpf('1e-38'))
    def test_ball_snapshot_roundtrip_preserves_radii(self):
        m=module()
        import flint
        with flint.ctx.workprec(128):
            value=flint.acb(flint.arb('1.234','.01'),flint.arb('-.56','.02'))
            self.assertTrue(m.parse_acb_ball(str(value)).contains(value))
    def test_ball_laurent_rational_coefficients(self):
        m=module()
        import flint
        with flint.ctx.workprec(128):
            y=m.BallLaurent({1:1})
            expansion=1/(2+y)
            self.assertGreaterEqual(expansion.precision,30)
            for n in range(30):
                exact=flint.acb((-1)**n)/2**(n+1)
                self.assertTrue(expansion.terms[n].contains(exact))
    def test_canonical_incoming_outgoing_wronskian(self):
        m=module()
        with mp.workdps(35):
            w=mp.mpf('.25');plus,minus=m._parts(w,2,60,3,28,24,120)
            mval,pm=plus(mp.mpf(3));k,pk=minus(mp.mpf(3))
            W=k*pm-pk*mval+2j*w*k*mval
            self.assertLess(abs(W-2j*w),mp.mpf('1e-10'))
if __name__=='__main__':unittest.main()
