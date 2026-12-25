import unittest
from fractions import Fraction

from dimensional import Dimension, scaling_law


class ScalingTests(unittest.TestCase):
    length = Dimension(L=1)
    time = Dimension(T=1)
    gravity = length / time**2

    def test_pendulum(self):
        inputs = {"L": self.length, "g": self.gravity}
        self.assertEqual(scaling_law(self.time, inputs),
                         {"L": Fraction(1, 2), "g": Fraction(-1, 2)})

    def test_reordered_inputs_and_unused_mass(self):
        inputs = {"g": self.gravity, "m": Dimension(M=1), "L": self.length}
        self.assertEqual(scaling_law(self.length / self.time, inputs),
                         {"g": Fraction(1, 2), "L": Fraction(1, 2)})

    def test_fractional_dimensions(self):
        result = scaling_law(self.length**Fraction(1, 2), {"volume": self.length**3})
        self.assertEqual(result, {"volume": Fraction(1, 6)})

    def test_inconsistent_even_with_free_variables(self):
        for inputs in [{}, {"L": self.length}, {"L": self.length, "D": self.length}]:
            with self.assertRaisesRegex(ValueError, "No solution"):
                scaling_law(self.time, inputs)

    def test_underdetermined(self):
        for extra in [self.length, Dimension(), self.length / self.time]:
            with self.assertRaisesRegex(ValueError, "Underdetermined"):
                scaling_law(self.time, {"L": self.length, "g": self.gravity, "x": extra})

    def test_dimensionless_target(self):
        self.assertEqual(scaling_law(Dimension(), {}), {})
        self.assertEqual(scaling_law(Dimension(), {"L": self.length}), {})

    def test_all_seven_dimensions(self):
        inputs = {key: Dimension(**{key: 1}) for key in "M L T theta I N J".split()}
        self.assertEqual(scaling_law(Dimension(J=1), inputs), {"J": 1})

    def test_invalid_arguments(self):
        with self.assertRaises(TypeError):
            scaling_law("time", {})
        with self.assertRaises(TypeError):
            scaling_law(self.time, {"L": 1})
        with self.assertRaises(ValueError):
            scaling_law(self.time, {"": self.time})
