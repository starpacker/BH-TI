import unittest
from flint import acb,arb,ctx


class TaylorModelTests(unittest.TestCase):
    def test_model_domain_is_exactly_the_closed_unit_square(self):
        from p5_frequency_taylor_model import TM
        ctx.prec=384
        model=TM.variable(0)**7
        self.assertTrue(model.value(arb(1),arb(0)).real.contains(1))
        with self.assertRaises(ValueError):model.value(arb('1.000000005'),arb(0))

    def test_regular_source_backend_preserves_the_complete_basis_identity(self):
        from p5_frequency_taylor_model import TM
        from p5_regular_source_matrix import RegularSourceMatrix
        from p3_v9_source import coefficients_eee,source_eee
        ctx.prec=256
        u=TM('.23')+TM('.002')*TM.variable(0);v=TM('.41')+TM('.002')*TM.variable(1)
        matrix=RegularSourceMatrix((2,2,4),(2,2),u,v,convert=TM)
        fields=[TM('.4'),TM('.2'),TM('.7'),TM('-.1')];r=arb(3);model=matrix.source(*fields,r)
        for xs,ys in [('-1','1'),('0','0'),('1','-1')]:
            a=acb('.23')+acb('.002')*acb(xs);b=acb('.41')+acb('.002')*acb(ys);f=1-2/r
            A=lambda w:2*arb(27)/28/(1-4*acb(0,1)*w)
            n1,z1,n2,z2=list(map(acb,['.4','.2','.7','-.1']))
            p1=(A(a)-acb(0,1)*a/f)*n1+f*z1;p2=(A(b)-acb(0,1)*b/f)*n2+f*z2
            c=coefficients_eee(2,2,4,2,2,a,b,backend='acb');exact=source_eee(c,n1,p1,n2,p2,r)/f
            self.assertTrue(model.value(arb(xs),arb(ys)).overlaps(exact))

    def test_exponential_integral_contains_independent_closed_form(self):
        from p5_frequency_taylor_model import TM
        ctx.prec=256
        x=TM.variable(0);y=TM.variable(1)
        model=(acb('.2')*x+acb('.3')*y).exp()
        integral=model.integral()
        exact=4*arb('.2').sinh()/arb('.2')*arb('.3').sinh()/arb('.3')
        self.assertTrue(integral.overlaps(acb(exact)))
        self.assertLess(float(model.error),.002)

    def test_nonlinear_inverse_and_conjugation_cover_parameter_domain(self):
        from p5_frequency_taylor_model import TM
        ctx.prec=256
        x=TM.variable(0);y=TM.variable(1);u=acb('.23')+acb('.002')*x;v=acb('.41')+acb('.002')*y
        model=(1/(1-u*v)+acb(0,1)*u/v).conjugate()
        for xs in ['-1','-.3','0','.7','1']:
            for ys in ['-1','0','1']:
                a=acb('.23')+acb('.002')*acb(xs);b=acb('.41')+acb('.002')*acb(ys)
                exact=(1/(1-a*b)+acb(0,1)*a/b).conjugate()
                self.assertTrue(model.value(arb(xs),arb(ys)).overlaps(exact))

    def test_published_complete_source_preserves_frequency_correlations(self):
        from p5_frequency_taylor_model import TM
        from p5_raw_source_matrix import RawSourceMatrix
        from p3_v9_source import coefficients_eee,source_eee
        ctx.prec=256
        x=TM.variable(0);y=TM.variable(1);u=TM('.23')+TM('.002')*x;v=TM('.41')+TM('.002')*y
        matrix=RawSourceMatrix((2,2,4),(2,2),u,v,convert=TM)
        r=arb(3);n1=(acb(0,1)*u).exp();n2=(-acb(0,1)*v).exp()
        model=matrix.source(n1,acb(0,1)*u*n1,n2,-acb(0,1)*v*n2,r)
        for xs,ys in [('-1','-1'),('-1','1'),('0','0'),('1','-1'),('1','1')]:
            a=acb('.23')+acb('.002')*acb(xs);b=acb('.41')+acb('.002')*acb(ys)
            c=coefficients_eee(2,2,4,2,2,a,b,backend='acb');h=(acb(0,1)*a).exp();k=(-acb(0,1)*b).exp()
            exact=source_eee(c,h,acb(0,1)*a*h,k,-acb(0,1)*b*k,r)/(1-2/r)
            self.assertTrue(model.value(arb(xs),arb(ys)).overlaps(exact))


if __name__=='__main__':unittest.main()
