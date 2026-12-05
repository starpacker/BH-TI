import unittest
import numpy as np


class ReferenceChartTests(unittest.TestCase):
    def module(self):
        import p5_reference_charts as m
        return m

    def test_union_inner_cores_and_no_double_counting(self):
        m=self.module()
        for a,b,w in [(.25,.35,64),(.23,.41,96)]:
            for kind in ['XYZ','XXZ','YYZ']:
                om=m.carriers(a,b,kind)
                for t1,t2 in [(0,0),(9,0),(0,9),(-7,7),(7,-7),(15,-15)]:
                    fs=[om[0]+t1/w,om[1]+t2/w]
                    fs.append(-sum(fs))
                    p=m.partition_weights(fs,om,w,8)
                    self.assertGreaterEqual(sum(p),0)
                    self.assertLessEqual(sum(p),1+1e-15)
                    tau=np.array(fs)*w-np.array(om)*w
                    if sum(abs(tau)<=7-1e-12)>=2:
                        self.assertAlmostEqual(sum(p),1,places=14)

    def test_active_grid_never_requests_a_soft_zero(self):
        m=self.module()
        active,full=m.reference_grid(.25,.35,64,'B',24,6)
        self.assertEqual(len(full),24**2)
        self.assertTrue(any(r['status']=='WEIGHT_ZERO_NO_RADIAL_CALL' for r in full))
        ids={int(r['index']) for r in active}
        self.assertEqual(ids,{r['index'] for r in full if r['status']=='ACTUAL_UNIT_NEWS_KERNEL_REQUEST'})
        self.assertTrue(all(abs(r['omega1'])>.005 for r in active))
        self.assertTrue(all(r['weight_re']==1 and r['weight_im']==0 for r in active))

    def test_chart_coordinates_have_unit_jacobian(self):
        m=self.module()
        active,full=m.reference_grid(.23,.41,96,'A',24,6)
        self.assertTrue(active)
        self.assertTrue(all(abs(r['omega1']+r['omega2']+r['omega3'])<2e-16 for r in active))
        # The stored measure is exactly the two independent parent/reference
        # Gauss measures. Its full-rectangle integral is geometric, not fitted.
        self.assertAlmostEqual(sum(r['measure'] for r in full),(12/96)**2/(2*np.pi)**2,places=16)


if __name__=='__main__':unittest.main()
