import csv,json,shutil,tempfile,unittest
from pathlib import Path
import numpy as np
from p4_packet_reference_analysis import analyze_fd,fourier_coefficients,compare

ROOT=Path(__file__).resolve().parents[1]
class PacketReferenceAnalysisTests(unittest.TestCase):
    def test_signed_fourier_measure_and_absolute_clock_phase(self):
        u=np.linspace(-30,30,6001);center=2.4;width=2.1;w=np.array([-.25,-.35,.6]);A=np.array([1+2j,-.7+.4j,.3-.8j])
        news=A*np.exp(-((u[:,None]-center)/width)**2/2)*np.exp(-1j*w*(u[:,None]-center))
        targets=[dict(reference_slot=k+1,offset=d,output_frequency=float(w[k]+d)) for k in range(3) for d in (-1/64,0,1/64)]
        values=fourier_coefficients(u,news,targets)
        for r in values:
            k=r['reference_slot']-1;s=r['output_frequency']
            expected=A[k]*np.sqrt(2*np.pi)*width*np.exp(-width**2*(s-w[k])**2/2)*np.exp(1j*s*center)
            self.assertLess(abs(complex(*r['n2_hat'])-expected),1e-12)

    def test_actual_pinned_cyclic_and_child_records(self):
        r=analyze_fd(ROOT/'data/raw/p4/packet_fd_T2_coarse_attempt2')
        self.assertEqual(r['nodes'],25);self.assertAlmostEqual(r['gamma3'],.00013995298557761417,16)
        r=analyze_fd(ROOT/'data/raw/p4/packet_fd_children_T2_coarse_attempt1')
        self.assertEqual(r['nodes'],45);self.assertEqual(len(r['coefficients']),9)

    def test_different_physical_cases_cannot_be_compared_as_matched(self):
        with self.assertRaisesRegex(ValueError,'matched'):
            compare(ROOT/'data/raw/p4/coupled_packet_T1_fine_attempt1',ROOT/'data/raw/p4/packet_fd_children_T2_coarse_attempt1',ROOT/'data/raw/p4/packet_fd_T2_coarse_attempt2')

    def test_truncation_grid_nan_and_kernel_corruption_rejected(self):
        source=ROOT/'data/raw/p4/packet_fd_T2_coarse_attempt2'
        for mutation in ('truncate','grid','nan','kernel'):
            with tempfile.TemporaryDirectory() as d:
                target=Path(d)/source.name
                for suffix in ('_claim.json','_resources.json','_metadata.txt','.log'):
                    shutil.copyfile(str(source)+suffix,str(target)+suffix)
                with Path(str(source)+'_nodes.csv').open() as f:r=csv.DictReader(f);names=r.fieldnames;rows=list(r)
                if mutation=='truncate':rows.pop()
                elif mutation=='grid':rows[0]['omega1']=str(float(rows[0]['omega1'])+.01)
                elif mutation=='nan':rows[0]['W_error1']='NaN'
                else:rows[0]['K_re']=str(float(rows[0]['K_re'])+.1)
                with Path(str(target)+'_nodes.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=names);w.writeheader();w.writerows(rows)
                with self.subTest(mutation=mutation):
                    with self.assertRaises(ValueError):analyze_fd(target)

if __name__=='__main__':unittest.main()
