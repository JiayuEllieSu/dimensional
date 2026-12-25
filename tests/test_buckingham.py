import unittest
from fractions import Fraction

from dimensional import Dimension, buckingham_pi, dimensional_matrix


L = Dimension(L=1)
T = Dimension(T=1)


class BuckinghamTests(unittest.TestCase):
    def test_matrix_layout(self):
        rows = dimensional_matrix({"speed": L/T, "root": L**Fraction(1, 3)})
        self.assertEqual(rows, [[0, 0], [1, Fraction(1, 3)], [-1, 0]]
                         + [[0, 0]] * 4)
        self.assertIsInstance(rows[1][1], Fraction)

    def test_ship(self):
        quantities = {"V": L/T, "L": L, "nu": L**2/T, "g": L/T**2}
        self.assertEqual(buckingham_pi(quantities), [
            {"V": 1, "L": 1, "nu": -1},
            {"V": 2, "L": -1, "g": -1},
        ])

    def test_pendulum(self):
        self.assertEqual(buckingham_pi({"period": T, "length": L, "g": L/T**2}),
                         [{"period": 2, "length": -1, "g": 1}])

    def test_rational_powers(self):
        quantities = {"a": L**Fraction(2, 3), "b": L**Fraction(4, 5)}
        self.assertEqual(buckingham_pi(quantities), [{"a": 6, "b": -5}])

    def test_free_columns_before_and_between_pivots(self):
        quantities = {"angle": Dimension(), "x": L, "y": L, "t": T, "v": L/T}
        self.assertEqual(buckingham_pi(quantities), [
            {"angle": 1}, {"x": 1, "y": -1}, {"x": 1, "t": -1, "v": -1},
        ])

    def test_no_groups(self):
        self.assertEqual(dimensional_matrix({}), [[] for _ in range(7)])
        self.assertEqual(buckingham_pi({}), [])
        self.assertEqual(buckingham_pi({"x": L, "t": T}), [])

    def test_all_seven_dimensions(self):
        quantities = {k: Dimension(**{k: 1}) for k in "M L T theta I N J".split()}
        quantities.update(force=Dimension(M=1, L=1, T=-2), charge=T*Dimension(I=1))
        groups = buckingham_pi(quantities)
        self.assertEqual(len(groups), 2)
        for group in groups:
            product = Dimension()
            for name, power in group.items():
                product *= quantities[name]**power
            self.assertTrue(product.is_dimensionless())

    def test_bad_inputs(self):
        for data in ([L], {"x": 1}):
            with self.assertRaises(TypeError):
                buckingham_pi(data)
        with self.assertRaises(ValueError):
            buckingham_pi({" ": L})
