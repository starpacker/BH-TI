import unittest
from flint import arb,ctx

class OutputCoreCampaignTests(unittest.TestCase):
    def test_exact_rectangular_partition_includes_fractional_boundary_cells(self):
        from p5_output_core_campaign import dimensionless_interval
        ctx.prec=384
        intervals=[dimensionless_interval(j) for j in range(-20,21)]
        self.assertEqual(intervals[0][0],arb(-8));self.assertEqual(intervals[-1][1],arb(8))
        for (a,b),(c,d) in zip(intervals,intervals[1:]):
            self.assertEqual(b.mid(),c.mid());self.assertEqual(b.rad(),c.rad());self.assertTrue(a<b);self.assertTrue(c<d)
        self.assertTrue((sum((b-a for a,b in intervals),arb(0))).contains(16))
        with self.assertRaises(ValueError):dimensionless_interval(21)

    def test_non_square_boundary_geometry_keeps_exact_closure_and_jacobian(self):
        from p5_output_core_campaign import cell_geometry
        ctx.prec=384
        fs,hx,hy=cell_geometry(20,0)
        self.assertTrue(hx<hy);self.assertTrue((fs[0]+fs[1]+fs[2]).abs_bound()<arb('1e-100'))
        self.assertTrue(fs[0].value(arb(1),arb(0)).real.contains(arb('.15')+arb(8)/96))

    def test_uncomputed_cells_are_retained_in_a_complex_disk(self):
        from p5_output_core_campaign import select_cells
        rows=[dict(j=0,k=0,H_modulus_upper='3'),dict(j=1,k=0,H_modulus_upper='2'),dict(j=2,k=0,H_modulus_upper='1')]
        selected,remaining=select_cells(rows,arb('1.1'))
        self.assertEqual(len(selected),2);self.assertTrue(remaining.contains(1))

if __name__=='__main__':unittest.main()

class OutputCoreWeightTests(unittest.TestCase):
    def test_actual_compact_cell_weight_matches_independent_frequency_quadrature(self):
        import numpy as np
        from p4_packet_inputs import Packet
        from p5_output_core_campaign import cell_geometry,convolve_output_cell
        from p5_frequency_taylor_model import TM
        ctx.prec=384;old=(TM.DEGREE,TM.STRIDE);TM.DEGREE=10;TM.STRIDE=21
        try:
            fs,hx,hy=cell_geometry(20,0)
            actual,_=convolve_output_cell(TM(1),fs,hx,hy,20,0)
            x,w=np.polynomial.legendre.leggauss(20)
            u=float(fs[0].poly[0].real.mid())+float(hx.mid())*x[:,None]
            v=float(fs[1].poly[0].real.mid())+float(hy.mid())*x[None,:]
            weights=Packet(2,.15,96).news_spectrum(u,1024)*Packet(4,-.50,96).news_spectrum(v,1024)*Packet(4,.35,96).news_spectrum(-u-v,1024)
            reference=float(hx.mid())*float(hy.mid())*np.sum(w[:,None]*w[None,:]*weights)/(4*np.pi**2)
            self.assertLess(abs(complex(actual.real.mid(),actual.imag.mid())-reference),max(1e-12,abs(reference)*1e-6))
        finally:TM.DEGREE,TM.STRIDE=old

class OutputCoreDispatchTests(unittest.TestCase):
    def test_reused_field_retains_new_request_id_and_old_provenance_without_keyword_collision(self):
        import json,tempfile
        from pathlib import Path
        from p5_output_core_campaign import profiles
        with tempfile.TemporaryDirectory() as directory:
            base=Path(directory)
            (base/'manifest.json').write_text(json.dumps(dict(status='FROZEN_FULL_SOURCE_SINGLE_OUTPUT_CORE_CERTIFICATION_REQUESTS',profiles=[dict(id='new:u:0',reuse=dict(id='old:id',directory='old/field',returncode=0,profile_sha256='abc',elapsed_seconds=30))])))
            profiles(base,1)
            row=json.loads((base/'profile_resources.json').read_text())['results'][0]
            self.assertEqual(row['id'],'new:u:0');self.assertEqual(row['reused_original_id'],'old:id')
            self.assertEqual(row['directory'],'old/field');self.assertEqual(row['profile_sha256'],'abc')

class OutputCoreUnavailableTests(unittest.TestCase):
    def test_unavailable_field_cells_cannot_be_selected_or_removed_from_remainder(self):
        from p5_output_core_campaign import select_cells
        rows=[dict(j=0,k=0,H_modulus_upper='3',selectable=False),dict(j=1,k=0,H_modulus_upper='2',selectable=True)]
        chosen,remainder=select_cells(rows,arb(1))
        self.assertEqual([(r['j'],r['k']) for r in chosen],[(1,0)])
        self.assertTrue(remainder.contains(3))

class OutputCoreSnapshotTests(unittest.TestCase):
    def test_executed_snapshot_includes_native_result_reference_without_recomputing_cells(self):
        import tempfile
        from pathlib import Path
        from unittest.mock import patch
        import p5_output_core_campaign as m
        with tempfile.TemporaryDirectory() as td:
            root=Path(td)/'repo';root.mkdir();(root/'src').mkdir();(root/'src/minimal.py').write_text('x=1\n')
            for name in ['data','external','reports','configs','theory','results']:(root/name).mkdir()
            (root/'results/native.json').write_text('{"H":[1,2]}')
            out=root/'run'
            def inspected_call(*args,**kwargs):
                self.assertEqual((root/'run_implementation/results/native.json').read_text(),'{"H":[1,2]}')
            with patch.object(m,'ROOT',root),patch('subprocess.run',side_effect=inspected_call):
                m.bootstrap('integrate',root,out,1,8,'1e-7',None)
