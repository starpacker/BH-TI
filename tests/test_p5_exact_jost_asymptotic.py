import unittest
from flint import acb, arb, ctx


class ExactJostTests(unittest.TestCase):
    def test_exact_residual_agrees_with_differentiated_ode(self):
        from p5_exact_jost_asymptotic import exact_polynomials
        ctx.prec=300
        for ell in [2,4]:
            a,residual=exact_polynomials(ell,12)
            self.assertTrue(all(not p for p in residual[:14]))
            w=acb('.23');Y=1/(2*acb(0,1)*w);r=arb(80);L=arb((ell-1)*(ell+2))/2
            evaluate=lambda p: sum((acb(c)*Y**k for k,c in enumerate(p)),acb(0))
            values=list(map(evaluate,a))
            P=sum((v/r**n for n,v in enumerate(values)),acb(0))
            Pr=sum((-n*v/r**(n+1) for n,v in enumerate(values)),acb(0))
            Prr=sum((n*(n+1)*v/r**(n+2) for n,v in enumerate(values)),acb(0))
            U=2*L**2*(2*L+3)/(3*(L*r+3)**2)+2*L/(3*r**2)+2/r**3
            direct=(1-2/r)*Prr+2/r**2*Pr+2*acb(0,1)*w*Pr-U*P
            exact=sum((evaluate(p)/r**n for n,p in enumerate(residual)),acb(0))/(L+3/r)**2
            self.assertTrue(direct.overlaps(exact))

    def test_frequency_box_residual_retains_exact_cancellation(self):
        from p5_exact_jost_asymptotic import outgoing_state
        import p5_certified_real_kernel as old
        ctx.prec=300
        box=acb(arb('.23','.01'))
        state,meta=outgoing_state(box,2)
        self.assertLess(float(arb(meta['remainder_m'])),1e-10)
        for w in ['.22','.23','.24']:
            reference,_=old.outgoing_state(acb(w),2)
            self.assertTrue(all(a.overlaps(b) for a,b in zip(state,reference)))
        self.assertEqual(meta['exact_cancelled_residual_degrees'],42)


if __name__=='__main__':unittest.main()
