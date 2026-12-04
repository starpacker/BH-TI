"""Pinned full EEE source regression, independent Julia fixture and linearity."""
import csv
import importlib.util
from pathlib import Path
import unittest

ROOT=Path(__file__).resolve().parents[1]
P=ROOT/'src/p3_v9_source.py'
def module():
    assert P.exists(), 'missing full EEE evaluator'
    spec=importlib.util.spec_from_file_location('p3_v9_source',P)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    return m
class SourceTests(unittest.TestCase):
    def test_implementation_exists(self):
        module()
    def test_julia_fixture(self):
        m=module();cf=m.coefficients_eee(2,2,4,2,2,.25,.35)
        with (ROOT/'data/raw/p3/v9/source_fixture.csv').open() as stream:
            rows=list(csv.DictReader(stream))
        self.assertEqual(len(rows),5)
        # Fixture is Julia Float64; cancellation in the generated expression is
        # deliberately allowed 2e-11 relative + 2e-12 absolute (not an Arb bound).
        for row in rows:
            reference=complex(float(row['re']),float(row['im']))
            actual=m.source_eee(cf,1.2+.3j,-.4+.6j,.7-.2j,.1+.8j,float(row['r']))
            self.assertLess(abs(actual-reference),2e-12+2e-11*abs(reference))
    def test_feedback_complex_frequencies(self):
        m=module();cf=m.coefficients_eee(2,4,2,-2,4,.25+.01j,.6-.02j)
        value=m.source_eee(cf,1,.2j,.3,.4,8)
        self.assertTrue(abs(value)<1e20)
        self.assertEqual(m.source_eee(cf,0,0,.3,.4,8),0)
    def test_bilinearity(self):
        m=module();cf=m.coefficients_eee(2,2,4,2,2,.25,.35)
        p=(1.2+.3j,-.4+.6j,.7-.2j,.1+.8j)
        z=m.source_eee(cf,*p,8)
        self.assertLess(abs(m.source_eee(cf,2*p[0],2*p[1],*p[2:],8)-2*z),1e-10*max(1,abs(z)))
        self.assertLess(abs(m.source_eee(cf,*p[:2],3*p[2],3*p[3],8)-3*z),1e-10*max(1,abs(z)))
    def test_complex_disk_denominators_remain_finite(self):
        m=module()
        import flint
        with flint.ctx.workprec(256):
            cf=m.coefficients_eee(2,2,4,2,2,'0.25','0.559178377532239',backend='acb')
            # Primitive denominator factors all avoid zero on this compact
            # complex disk. Multiplying their rectangular balls first used to
            # produce a spurious zero divisor despite the source being analytic.
            r=flint.acb(flint.arb(3,'.1'),flint.arb(3,'.1'))
            parent=flint.acb(flint.arb(0,10),flint.arb(0,10))
            derivative=flint.acb(flint.arb(0,100),flint.arb(0,100))
            self.assertTrue(m.source_eee(cf,parent,derivative,parent,derivative,r).is_finite())
    def test_arb_precision_stability(self):
        m=module()
        import flint
        values=[]
        for bits in (128,256):
            with flint.ctx.workprec(bits):
                cf=m.coefficients_eee(2,2,4,2,2,'0.25','0.35',backend='acb')
                vals=[flint.acb('1.2','.3'),flint.acb('-.4','.6'),flint.acb('.7','-.2'),flint.acb('.1','.8')]
                values.append(m.source_eee(cf,*vals,flint.acb(8)))
        self.assertTrue(values[0].overlaps(values[1]))
        self.assertGreater(values[1].rel_accuracy_bits(),180)
if __name__=='__main__':unittest.main()
