import unittest

from dimensional import Dimension, check_equation


class EquationTests(unittest.TestCase):
    x, t = Dimension(L=1), Dimension(T=1)
    quantities = {"x": x, "t": t, "v": x/t, "a": x/t**2, "ω": t**-1}

    def check(self, equation):
        return check_equation(equation, self.quantities)

    def test_motion(self):
        self.assertTrue(self.check("x = -v*t + 0.5*a*t**2").valid)
        self.assertTrue(self.check("0 = x - v*t").valid)
        self.assertFalse(self.check("0 + t + x = 0").valid)

    def test_diagnostics(self):
        result = self.check("x = v*t + a*t")
        self.assertFalse(result.valid)
        self.assertEqual(result.errors, (
            "v*t [L] and a*t [L T^-1] have different dimensions",))

    def test_nested_terms(self):
        self.assertFalse(self.check("x = (v + a)*t").valid)
        self.assertEqual(len(self.check("x + t = x + v").errors), 2)
        self.assertFalse(self.check("v = x").valid)

    def test_powers(self):
        for eq in ("t = sqrt(x/a)", "x = (x**3)**(1/3)",
                   "x = (x**10)**0.1", "ω = t**-1"):
            self.assertTrue(self.check(eq).valid)

    def test_functions(self):
        self.assertTrue(self.check("x = x*cos(ω*t)").valid)
        self.assertFalse(self.check("v = v*exp(t)").valid)

    def test_invalid_input(self):
        for eq in ("x", "x == t", "x = ", "x = t +", "x = y", "x = x^2",
                   "x = x**t", "x = x**(1/0)", "x = x/0", "x = True",
                   "x = x.real", "x = open('file')", "x = sin(x,t)"):
            with self.subTest(eq=eq), self.assertRaises(ValueError):
                self.check(eq)
