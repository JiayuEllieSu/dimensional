import unittest
from fractions import Fraction

from dimensional import Dimension, GroupMatch, buckingham_pi, recognize_group


class RecognitionTests(unittest.TestCase):
    def setUp(self):
        self.ship = dict(V=Dimension(L=1, T=-1), L=Dimension(L=1),
                         nu=Dimension(L=2, T=-1), g=Dimension(L=1, T=-2))

    def test_ship_basis(self):
        groups = buckingham_pi(self.ship)
        self.assertEqual([recognize_group(g, self.ship) for g in groups],
                         [GroupMatch("Reynolds", "Re", 1), GroupMatch("Froude", "Fr", 2)])

    def test_sparse_inverse_prandtl(self):
        q = dict(alpha=self.ship["nu"], **self.ship)
        group = buckingham_pi(q, sparse=True)[0]
        self.assertEqual(recognize_group(group, q), GroupMatch("Prandtl", "Pr", -1))

    def test_fractional_power(self):
        group = dict(V=Fraction(1, 2), L=Fraction(-1, 4), g=Fraction(-1, 4), nu=0)
        self.assertEqual(recognize_group(group, self.ship).power, Fraction(1, 2))

    def test_dynamic_viscosity(self):
        q = dict(ρ=Dimension(M=1, L=-3), μ=Dimension(M=1, L=-1, T=-1),
                 U=self.ship["V"], D=self.ship["L"])
        self.assertEqual(recognize_group(buckingham_pi(q)[0], q).symbol, "Re")

    def test_custom_roles(self):
        q = dict(x=self.ship["nu"], y=self.ship["nu"])
        group = buckingham_pi(q)[0]
        self.assertIsNone(recognize_group(group, q))
        roles = dict(x="kinematic_viscosity", y="thermal_diffusivity")
        self.assertEqual(recognize_group(group, q, roles=roles).symbol, "Pr")

    def test_false_matches(self):
        q = dict(self.ship, alpha=self.ship["nu"], u=self.ship["V"])
        for group in [{}, dict(V=1, L=1, alpha=-1), dict(V=2, L=1, nu=-1),
                      dict(V=1, L=1, nu=-1, x=1), dict(V=1, u=1, L=1, nu=-1)]:
            self.assertIsNone(recognize_group(group, q))
        q["nu"] = Dimension()
        self.assertIsNone(recognize_group(dict(V=1, L=1, nu=-1), q))
