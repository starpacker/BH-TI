import unittest
import tempfile,json
from pathlib import Path
import numpy as np
from p4_coupled_packet_analysis import summarize,analyze,validate_clock


class CoupledPacketAnalysisTests(unittest.TestCase):
    def test_registered_history_cannot_be_truncated_decimated_or_reclocked(self):
        profile=dict(outer='200',initial_margin='20',dt='0.1',u_stop='400')
        R=200.;off=R-2*(R+2*np.log(R/2-1));start=-R-384-20;stop=400-off
        T=np.r_[start+np.arange(int(np.ceil((stop-start)/.1)))*.1,stop];u=T+off
        validate_clock(T,u,profile,64.)
        for a,b in ((T[u>=0],u[u>=0]),(T[::2],u[::2]),(T+123,u),(T,u+.01)):
            with self.subTest(rows=len(a)):
                with self.assertRaises(ValueError):validate_clock(a,b,profile,64.)

    def test_physical_factor_and_three_distinct_children(self):
        t=np.linspace(-2,2,401)
        parents=np.column_stack([np.ones(len(t)),2*np.ones(len(t)),3j*np.ones(len(t))])
        children=np.column_stack([np.ones(len(t)),4j*np.ones(len(t)),2j*np.ones(len(t))])
        out=summarize(t,parents,children,np.zeros_like(parents),np.zeros_like(parents),[2,2,4])
        self.assertAlmostEqual(out['gamma3'],20/(8*np.pi),12)
        self.assertEqual(len(out['complex_channel_integrals']),3)
        self.assertEqual(out['scope'],'COUPLED_PHYSICAL_CANDIDATE_NOT_P4_5_PASS')

    def test_independent_derivatives_of_evolved_outputs(self):
        t=np.linspace(-3,3,1201);w=np.array([.2,.4,-.6]);g=np.sqrt(np.array([12.,12.,180.]))
        phi=np.exp(-1j*t[:,None]*w);pi=-1j*w*phi
        out=summarize(t,g*(-1j*w)*pi,g*pi,phi,pi,[2,2,4])
        self.assertLess(max(out['parent_news_derivative_relative_L2']),1e-9)
        self.assertLess(max(out['child_news_derivative_relative_L2']),1e-9)

    def test_invalid_wave_data_rejected(self):
        t=np.linspace(0,1,11);z=np.zeros((11,3),complex)
        for bad in (t[::-1],np.zeros(11),np.r_[t[:-1],np.nan]):
            with self.assertRaises(ValueError):summarize(bad,z,z,z,z,[2,2,4])
        x=z.copy();x[3,2]=complex(float('nan'),0)
        with self.assertRaises(ValueError):summarize(t,z,x,z,z,[2,2,4])

    def test_missing_scientific_map_cannot_admit_completed_attempt(self):
        with tempfile.TemporaryDirectory() as d:
            prefix=Path(d)/'attempt'
            record=dict(returncode=0,input_sha256={},archived_inputs={},command=['invented'])
            for suffix in ('_resources.json','_claim.json'):
                Path(str(prefix)+suffix).write_text(json.dumps(record))
            with self.assertRaisesRegex(ValueError,'scientific input map'):
                analyze(prefix)

if __name__=='__main__':unittest.main()
