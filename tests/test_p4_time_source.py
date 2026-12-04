"""Exact operator compilation checks; these are not a GR PDE benchmark."""
import importlib.util,unittest
from pathlib import Path
import mpmath as mp
P=Path(__file__).resolve().parents[1]/'src/p4_time_source.py'
class TimeSource(unittest.TestCase):
 def test_complete_source_has_real_causal_differential_primitive_form(self):
  self.assertTrue(P.is_file(),'full-source time operator missing')
  s=importlib.util.spec_from_file_location('p4_time_source',P);m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
  mp.mp.dps=80
  for angles,r in (((2,2,4),'3'),((2,4,2),'5')):
   ops=m.compile_at_radius(angles,r)
   self.assertTrue(ops)
   self.assertTrue(all(t['parent1_order']>=-1 and t['parent2_order']>=-1 and t['output_primitive']>=0 for t in ops))
   from p3_v9_source import coefficients_eee,source_eee
   u=mp.mpc('.25','.12');v=mp.mpc('-.43','.18')
   cf=coefficients_eee(*angles,0,0,u,v,backend=(mp.mpc,mp.sqrt,mp.pi,mp.j))
   values=(mp.mpc('.4','.2'),mp.mpc('-.3','.6'),mp.mpc('.7','-.1'),mp.mpc('.2','.5'))
   actual=source_eee(cf,*values,mp.mpf(r))
   reconstructed=m.evaluate_symbol(ops,u,v,values)*m.angular_factor(angles,0,0)
   self.assertLess(abs(actual-reconstructed),mp.mpf('1e-65')*max(1,abs(actual)))
if __name__=='__main__':unittest.main()
