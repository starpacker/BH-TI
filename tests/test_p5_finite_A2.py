"""Actual coherent inputs and entire-spectrum control for finite A2 checks."""
import unittest
import subprocess
import tempfile
from pathlib import Path
import numpy as np
from flint import arb, ctx
from p4_packet_inputs import Packet


class FiniteA2Tests(unittest.TestCase):
    def test_transparent_flux_quadrature_retains_same_angular_interference(self):
        from p5_finite_A2 import make_grid
        rows = make_grid('A07', 'fine')
        spectral_energy = sum(row['spectral_weight'] for row in rows)/(32*np.pi**2)
        x, w = np.polynomial.legendre.leggauss(1024)
        t = 6*64*x
        a, b, c = [Packet(ell, om, 64).news(t) for ell, om in [(2, .25), (2, .35), (4, -.60)]]
        actual = 2*6*64*np.sum(w*(abs(a+b)**2+abs(c)**2))/(32*np.pi)
        diagonal = 2*6*64*np.sum(w*(abs(a)**2+abs(b)**2+abs(c)**2))/(32*np.pi)
        self.assertLess(abs(spectral_energy-actual), 1e-10)
        self.assertGreater(abs(spectral_energy-diagonal), 1e-8)
        self.assertTrue(all(row['omega'] > 0 and row['spectral_weight'] >= 0 for row in rows))

    def test_all_registered_profiles_have_two_actual_parity_inputs(self):
        from p5_finite_A2 import make_grid, profile_spec
        for pair in ['A07', 'AH2']:
            for profile in ['coarse', 'medium', 'fine', 'boundary', 'horizon_regulator']:
                rows = make_grid(pair, profile)
                self.assertEqual(set(row['ell'] for row in rows), {2, 4})
                self.assertEqual(profile_spec(profile)['parities'], ['even', 'odd'])
        with self.assertRaises(ValueError):
            make_grid('A01', 'fine')

    def test_entire_frequency_complement_is_positive_and_small(self):
        from p5_finite_A2 import source_frequency_complement
        ctx.prec = 256
        for pair in ['A07', 'AH2']:
            result = source_frequency_complement(pair, 'fine')
            self.assertTrue(result['unbounded_Fourier_tail_included'])
            self.assertTrue(result['same_angular_Cauchy_factor_included'])
            value = arb(result['A2_absolute_omitted_frequency_bound'])
            self.assertTrue(value > 0)
            self.assertTrue(value < arb('1e-12'))

    def test_production_guard_rejects_untracked_and_dirty_executed_bytes(self):
        from p5_finite_A2 import verify_committed_bytes
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            subprocess.run(['git', 'init', '-q', str(root)], check=True)
            (root/'solver.py').write_text('approved bytes\n')
            subprocess.run(['git', '-C', str(root), 'add', 'solver.py'], check=True)
            subprocess.run(['git', '-C', str(root), '-c', 'user.name=Fixture',
                            '-c', 'user.email=fixture@example.invalid', 'commit', '-qm', 'fixture'], check=True)
            verify_committed_bytes(root, 'HEAD', ['solver.py'])
            (root/'untracked.py').write_text('uncommitted code\n')
            with self.assertRaises(ValueError):
                verify_committed_bytes(root, 'HEAD', ['untracked.py'])
            (root/'solver.py').write_text('modified potential\n')
            with self.assertRaises(ValueError):
                verify_committed_bytes(root, 'HEAD', ['solver.py'])


if __name__ == '__main__':
    unittest.main()
