"""Exact radial source compilation, preparatory to an actual GR evolution."""
import unittest,importlib.util
from pathlib import Path
import mpmath as mp
P=Path(__file__).resolve().parents[1]/'src/p4_time_radial_source.py'
class RadialCompiler(unittest.TestCase):
 def test_symbolic_radius_preserves_complete_source(self):
  self.assertTrue(P.is_file(),'exact radial source compiler missing')
  spec=importlib.util.spec_from_file_location('p4_time_radial_source',P);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
  from p4_time_source import compile_at_radius,evaluate_symbol
  mp.mp.dps=90
  fields=(mp.mpc('.4','.2'),mp.mpc('-.3','.6'),mp.mpc('.7','-.1'),mp.mpc('.2','.5'))
  for angles in ((2,2,4),(2,4,2),(4,2,2)):
   operators=m.compile_radial(angles)
   for r in ('2.125','3','5'):
    original=compile_at_radius(angles,r)
    radial=m.specialize(operators,r)
    u=mp.mpc('.25','.12');v=mp.mpc('-.43','.18')
    a=evaluate_symbol(original,u,v,fields);b=evaluate_symbol(radial,u,v,fields)
    self.assertLess(abs(a-b),mp.mpf('1e-75')*max(1,abs(a)))
if __name__=='__main__':unittest.main()
