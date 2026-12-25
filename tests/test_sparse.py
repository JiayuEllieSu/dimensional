import unittest
from fractions import Fraction

from dimensional import Dimension, buckingham_pi


L = Dimension(L=1)
T = Dimension(T=1)


class SparseBasisTests(unittest.TestCase):
    def test_diffusivity_ratio(self):
        q = {"L": L, "T": T, "nu": L**2 / T, "alpha": L**2 / T}
        self.assertEqual(buckingham_pi(q), [
            {"L": 2, "T": -1, "nu": -1},
            {"L": 2, "T": -1, "alpha": -1},
        ])
        self.assertEqual(buckingham_pi(q, sparse=True), [
            {"nu": 1, "alpha": -1},
            {"L": 2, "T": -1, "nu": -1},
        ])

    def test_smaller_exponents_win_ties(self):
        q = {"volume": L**3, "area": L**2, "length": L}
        self.assertEqual(buckingham_pi(q, sparse=True), [
            {"area": 1, "length": -2},
            {"volume": 1, "length": -3},
        ])

    def test_skip_dependent_ratios(self):
        q = {"x": L, "y": L, "z": L, "time": T, "speed": L / T}
        self.assertEqual(buckingham_pi(q, sparse=True), [
            {"x": 1, "y": -1}, {"x": 1, "z": -1},
            {"x": 1, "time": -1, "speed": -1},
        ])

    def test_fractional_and_dimensionless(self):
        q = {"root": L**Fraction(1, 3), "angle": Dimension(), "length": L}
        self.assertEqual(buckingham_pi(q, sparse=True), [
            {"angle": 1}, {"root": 3, "length": -1},
        ])

    def test_trivial_spaces(self):
        for q in ({}, {"x": L}, {"x": L, "y": L},
                  {"a": Dimension(), "b": Dimension()}):
            with self.subTest(q=q):
                self.assertEqual(buckingham_pi(q, sparse=True), buckingham_pi(q))

    def test_support_precedes_exponent_size(self):
        q = {"x": L, "a": L**10, "t": T, "v": L / T}
        self.assertEqual(buckingham_pi(q, sparse=True), [
            {"x": 10, "a": -1}, {"x": 1, "t": -1, "v": -1},
        ])
