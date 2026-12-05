import unittest
from flint import acb,arb,ctx


class RegularSourceTests(unittest.TestCase):
    def test_regular_source_equals_literal_complete_source(self):
        from p5_regular_source_matrix import RegularSourceMatrix
        from p3_v9_source import coefficients_eee,source_eee
        ctx.prec=256;I=acb(0,1)
        fields=[acb('.4','.2'),acb('-.3','.6'),acb('.7','-.1'),acb('.2','.5')]
        for ls,ms,us,vs in [((2,2,4),(2,2),'.23','.41'),((2,4,2),(2,-4),'.41','-.64'),
                ((4,2,2),(-4,2),'-.64','.23'),((2,4,4),(2,-4),'.15','-.50'),
                ((4,2,4),(2,2),'.64','.15'),((4,4,2),(-4,2),'-.50','.64'),((4,4,4),(-4,2),'-.50','.64')]:
            u=acb(us);v=acb(vs);M=RegularSourceMatrix(ls,ms,u,v)
            cf=coefficients_eee(*ls,*ms,u,v,backend='acb')
            for r in [arb(2)+arb(1)/1024,arb(3),arb(80)]:
                f=1-2/r;n1,z1,n2,z2=fields
                a=lambda w,l:2*arb(27 if l==2 else 121)/28/(1-4*I*w)
                p1=(a(u,ls[0])-I*u/f)*n1+f*z1
                p2=(a(v,ls[1])-I*v/f)*n2+f*z2
                original=source_eee(cf,n1,p1,n2,p2,r)/f
                actual=M.source(*fields,r)
                self.assertTrue(original.overlaps(actual),(ls,r,original,actual))
                self.assertLess(float(actual.real.rad()),1e-40)


if __name__=='__main__':unittest.main()
