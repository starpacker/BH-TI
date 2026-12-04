"""Check the exact source change of variables and enclosed rational jets."""
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'src'))
import p3_v9_tail_bound as tb


class TailBoundTests(unittest.TestCase):
    def test_laurent_division_and_formal_precision(self):
        w = tb.Series({1: 1})
        q = 1/(1-w)
        self.assertEqual(q.precision, tb.CAP)
        self.assertTrue(all(q.terms[k] == 1 for k in range(tb.CAP)))
        z = (w**(-3))*q
        self.assertEqual(z.valuation(), -3)
        self.assertEqual(z.precision, tb.CAP-3)

    def test_complete_source_algebraic_change_of_variables(self):
        a = tb.acb('.25')
        b = tb.acb('.55917837753223914', '-.09416396098892325')
        cf = tb.src.coefficients_eee(2, 2, 4, 2, 2, a, b, backend='acb')
        aa, ab = tb.incoming_coefficients(a), tb.incoming_coefficients(b)
        r = tb.acb(3, 80)
        w = 1/r
        f = 1-2*w
        ns = [tb.acb('1.2', '.3'), tb.acb('-.7', '.2')]
        ps = [tb.acb('.01', '-.03'), tb.acb('-.02', '.01')]
        es = []
        for n, p, coeff in zip(ns, ps, [aa, ab]):
            pr = sum((-k*c*w**(k+1) for k, c in enumerate(coeff) if k), tb.acb(0))
            es.append(p-f*pr/tb.polyval(coeff, w)*n)
        E, B, C, D = [tb.expression(cf, a, b, aa, ab, w, lab) for lab in 'EBCD']
        expected = tb.src.source_eee(cf, ns[0], (ps[0]-tb.I*a*ns[0])/f,
                                    ns[1], (ps[1]-tb.I*b*ns[1])/f, r)
        result = E*ns[0]*ns[1]+B*ns[0]*es[1]+C*es[0]*ns[1]+D*es[0]*es[1]
        self.assertTrue(result.overlaps(expected))
        self.assertTrue(abs(result-expected) < tb.arb('1e-70'))

    def test_stored_bound_is_sufficient_and_source_pinned(self):
        c = json.loads((ROOT/'data/raw/p3/v9/infinity_tail_certificate.json').read_text())
        self.assertEqual(c['source_sha256'], tb.src.source_sha256())
        self.assertEqual(c['status'], 'CERTIFIED_ABSOLUTE_INFINITY_TAIL_BOUND')
        self.assertTrue(tb.arb(c['bound']) < tb.arb('.651'))
        pole = json.loads((ROOT/'data/raw/p3/v9/overlap_nonzero_certificate.json').read_text())
        self.assertTrue(tb.arb(pole['full_modulus_lower']) > tb.arb('.54'))


if __name__ == '__main__':
    unittest.main(verbosity=2)
