import unittest
from flint import acb, arb, ctx
from p5_frequency_taylor_model import TM


class ContinuedSoftSourceTests(unittest.TestCase):
    def test_exact_full_source_identity_away_from_the_three_soft_lines(self):
        from p5_soft_source_matrix import SoftSourceMatrix
        from p5_raw_source_matrix import RawSourceMatrix
        ctx.prec = 256
        for angles, ms in [([2, 4, 4], [2, -4]), ([4, 4, 4], [-4, 2])]:
            u, v = acb('.35'), acb('-.50')
            source = SoftSourceMatrix(angles, ms, u, v)
            raw = RawSourceMatrix(angles, ms, u, v)
            for r in [arb(3), arb(10), arb(128)]:
                a = source.source(acb(1, '.2'), acb('.3', '-.1'), acb('.7', '.4'), acb('-.2', '.1'), r)
                b = raw.source(acb(1, '.2'), acb('.3', '-.1'), acb('.7', '.4'), acb('-.2', '.1'), r)*u*v*(u+v)
                self.assertTrue(a.overlaps(b))

    def test_output_zero_is_analytically_continued_without_declaring_source_zero(self):
        from p5_soft_source_matrix import SoftSourceMatrix
        ctx.prec = 256
        TM.DEGREE, TM.STRIDE = 6, 13
        u = TM('.35')+TM('.001')*TM.variable(0)
        v = -u+TM('.001')*TM.variable(1)
        matrix = SoftSourceMatrix([4, 4, 4], [-4, 2], u, v, convert=TM)
        value = matrix.source(TM(1), TM(0), TM(1), TM(0), arb(10))
        self.assertTrue(value.is_finite())
        self.assertTrue(value.value(0, 0).is_finite())
        # Continuation is not an imposed zero-memory condition.
        scalar = SoftSourceMatrix([4, 4, 4], [-4, 2], acb('.35'), acb('-.35'))
        self.assertTrue(value.value(0, 0).overlaps(scalar.source(acb(1), acb(0), acb(1), acb(0), arb(10))))

    def test_exact_asymptotic_branch_cancellations_retain_physical_memory_terms(self):
        from p5_soft_source_matrix import leading_branch_polynomials
        import sympy as s
        u, v = s.symbols('u v', real=True)
        for angles, expected in [([2, 4, 4], 6), ([4, 4, 4], s.Rational(110, 9))]:
            branches = leading_branch_polynomials(angles)
            self.assertEqual(s.expand(branches[-1, -1].subs(v, -u)-expected*s.I*u**4), 0)
            self.assertEqual(s.expand(branches[1, 1].subs(v, -u)+expected*s.I*u**4), 0)
        branches = leading_branch_polynomials([4, 4, 4])
        self.assertEqual(s.simplify(branches[-1, 1].subs(v, -u)), 0)
        self.assertEqual(s.simplify(branches[1, -1].subs(v, -u)), 0)
        branches = leading_branch_polynomials([2, 4, 4])
        self.assertEqual(s.expand(branches[-1, 1].subs(v, -u)-s.Rational(21, 5)*s.I*u**4), 0)
        self.assertEqual(s.expand(branches[1, -1].subs(v, -u)+s.Rational(21, 5)*s.I*u**4), 0)


if __name__ == '__main__':
    unittest.main()
