import unittest
from fractions import Fraction
from math import sqrt

from dimensional import scale_check


SHIP = {"Re": {"V": 1, "L": 1, "nu": -1},
        "Fr": {"V": 1, "g": Fraction(-1, 2), "L": Fraction(-1, 2)}}
FIXED = {"L": 0.01, "g": 1, "nu": 1}


class ScaleTests(unittest.TestCase):
    def test_fixed(self):
        result = scale_check(SHIP, dict(FIXED, V=0.1))
        self.assertAlmostEqual(result.ratios["Re"], 0.001)
        self.assertAlmostEqual(result.ratios["Fr"], 1)
        self.assertEqual(result.individual, {"Re": False, "Fr": True})

    def test_conflicting_targets(self):
        result = scale_check(SHIP, FIXED, adjust={"V": (0.01, 200)})
        self.assertEqual(result.individual, {"Re": True, "Fr": True})
        self.assertFalse(result.matched)
        self.assertAlmostEqual(result.scales["V"], sqrt(10))
        self.assertAlmostEqual(result.ratios["Fr"], 1 / result.ratios["Re"])

    def test_speed_limit(self):
        result = scale_check(SHIP, FIXED, adjust={"V": (0.01, 1)})
        self.assertEqual(result.scales["V"], 1)
        self.assertEqual(result.individual, {"Re": False, "Fr": True})

    def test_simultaneous_match(self):
        result = scale_check(SHIP, dict(FIXED, nu=0.001), adjust={"V": (0.01, 1)})
        self.assertTrue(result.matched)
        self.assertAlmostEqual(result.scales["V"], 0.1)

    def test_unequal_and_negative_powers(self):
        groups = {"A": {"x": -2}, "B": {"x": 1, "y": -1}}
        result = scale_check(groups, {"y": 8}, adjust={"x": (1, 8)})
        self.assertAlmostEqual(result.scales["x"], 2)
        self.assertAlmostEqual(result.ratios["A"], 0.25)
        self.assertAlmostEqual(result.ratios["B"], 0.25)

    def test_fixed_constraint_and_tolerance(self):
        groups = {"A": {"x": 1}, "B": {"y": -1}}
        result = scale_check(groups, {"y": 1.05}, adjust={"x": (0.1, 10)}, tolerance=0.06)
        self.assertTrue(result.matched)
        self.assertEqual(result.scales["x"], 1)

    def test_invalid_inputs(self):
        for adjust in ({}, {"V": (1, 0)}, {"V": (2, 1)}, {"V": (1, float("inf"))},
                       {"L": (1, 2)}, {"V": (1, 2), "x": (1, 2)}):
            with self.subTest(adjust=adjust), self.assertRaises(ValueError):
                scale_check(SHIP, FIXED, adjust=adjust)
