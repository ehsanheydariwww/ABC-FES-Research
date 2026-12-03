"""Run with: python -m unittest discover -s tests -v"""
import unittest
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
import numpy as np
from abc_optimizer import abc_optimize
from benchmarks import sphere, rosenbrock, rastrigin, ackley, griewank


class TestABC(unittest.TestCase):
    def test_benchmarks_minimum(self):
        for fn in (sphere, rastrigin, ackley, griewank):
            self.assertAlmostEqual(fn(np.zeros(5)), 0.0, places=10)
        self.assertAlmostEqual(rosenbrock(np.ones(5)), 0.0)

    def test_fixed_seed(self):
        a = abc_optimize(sphere, 5, (-100, 100), cycles=40, seed=555)
        b = abc_optimize(sphere, 5, (-100, 100), cycles=40, seed=555)
        self.assertEqual(a.best_value, b.best_value)
        self.assertTrue(np.array_equal(a.convergence, b.convergence))

    def test_monotonic_global_best(self):
        result = abc_optimize(rastrigin, 4, (-5.12, 5.12), cycles=80, seed=345)
        self.assertTrue(np.all(np.diff(result.convergence) <= 1e-12))
        self.assertAlmostEqual(result.best_value, result.convergence[-1])

    def test_bounds(self):
        result = abc_optimize(rosenbrock, 2, (-2.048, 2.048), cycles=30)
        self.assertTrue(np.all(result.best_position >= -2.048))
        self.assertTrue(np.all(result.best_position <= 2.048))

    def test_input_validation(self):
        with self.assertRaises(ValueError):
            abc_optimize(sphere, 2, (1.0, -1.0))


if __name__ == '__main__':
    unittest.main()
