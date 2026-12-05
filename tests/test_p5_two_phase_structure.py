import unittest
from p5_two_phase_structure import inventory
class PhaseStructureTests(unittest.TestCase):
    def test_exact_all_triple_phase_support_including_cross_terms(self):
        result=inventory()
        self.assertEqual({tuple(x) for x in result['nonconstant_harmonics']},{(1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1),(1,-2),(-1,2)})
        self.assertTrue(any(r['nominal_frequency_sum']!='0.00' and float(r['nominal_frequency_sum'])!=0 for r in result['triples']))
        self.assertTrue(all(sum(m['m'] for m in r['modes'])==0 for r in result['triples']))
        self.assertTrue(any(r['phase_power']==[0,0] for r in result['triples']))
        self.assertFalse(result['physical_coefficients_computed'])
