"""Exact regression cases and a numerical substitution check on arbitrary jets."""

import ast
import math
import operator
import random
import unittest

from dimensional import Dimension, check_equation, nondimensionalize


L, T, M = Dimension(L=1), Dimension(T=1), Dimension(M=1)
MOTION = dict(x=L, t=T, v=L/T, a=L/T**2)
FLOW = dict(x=L, t=T, u=L/T, p=M/L/T**2, rho=M/L**3, mu=M/L/T)
MOMENTUM = "rho*(D(u,t) + u*D(u,x)) = -D(p,x) + mu*D(u,x,2)"
SPRING = dict(x=L, t=T, m=M, c=M/T, k=M/T**2)
OSCILLATOR = "m*D(x,t,2) + c*D(x,t) + k*x = 0"
HEAT = dict(x=L, t=T, w=Dimension(theta=1), alpha=L**2/T)


def value(expr, data):
    """Tiny independent interpreter for numerical checks, with D values as inputs."""
    def read(node):
        if isinstance(node, ast.Constant):
            return node.value
        if isinstance(node, ast.Name):
            return data[node.id]
        if isinstance(node, ast.Call):
            if node.func.id == "D":
                return data[ast.unparse(node)]
            return {"sqrt": math.sqrt, "sin": math.sin}[node.func.id](read(node.args[0]))
        if isinstance(node, ast.UnaryOp):
            return -read(node.operand)
        ops = {ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul,
               ast.Div: operator.truediv, ast.Pow: operator.pow}
        return ops[type(node.op)](read(node.left), read(node.right))

    return read(ast.parse(expr.strip(), mode="eval").body)


class ScaleTests(unittest.TestCase):
    def test_oscillator(self):
        r = nondimensionalize(OSCILLATOR, SPRING, using=("m", "k"))
        self.assertEqual(r.scales["t"], "m**(1/2)/k**(1/2)")
        self.assertEqual(r.groups, {"Pi1": "c/(m**(1/2)*k**(1/2))"})
        self.assertEqual(r.equation, "D(x_nd, t_nd, 2) + Pi1 * D(x_nd, t_nd) + x_nd = 0")
        self.assertEqual(r.free_scales["x_ref"].exponents, L.exponents)
        self.assertEqual(r.basis, ("m", "k", "x_ref"))

    def test_diffusion(self):
        r = nondimensionalize("D(w,t) = alpha*D(w,x,2)", HEAT, scales={"x": "L"})
        self.assertEqual(r.equation, "D(w_nd, t_nd) = D(w_nd, x_nd, 2)")
        self.assertEqual(r.scales["t"], "L**2/alpha")
        self.assertFalse(r.groups)

    def test_momentum(self):
        r = nondimensionalize(MOMENTUM, FLOW, scales={"x": "L", "u": "U"})
        self.assertEqual(r.normalizations, ("rho*U**2/L",))
        self.assertEqual(r.scales["t"], "L/U")
        self.assertEqual(r.scales["p"], "U**2*rho")
        self.assertEqual(r.matches["1/Re"].power, -1)
        self.assertEqual(r.groups, {"Re": "U*L*rho/mu"})
        self.assertIn("1 / Re * D(u_nd, x_nd, 2)", r.equation)
        self.assertEqual(r.scale_freedom, (dict(L=1, U=1, rho=1, mu=-1),))

    def test_mixed_coupled_system(self):
        q = dict(x=L, y=L, t=T, u=L, v=L/T, b=L**3/T**2)
        r = nondimensionalize(["D(u,t)=v", "D(v,t)=b*D(D(u,x,2),y)"], q,
                              scales={"x": "L", "y": "L", "t": "T", "u": "H"})
        self.assertEqual(r.equations, ("D(u_nd, t_nd) = Pi1 * v_nd",
                                       "D(v_nd, t_nd) = Pi2 * D(u_nd, x_nd, 2, y_nd)"))
        self.assertEqual(r.groups, {"Pi1": "L/H", "Pi2": "b*H*T**2/L**4"})
        self.assertEqual(r.scales["v"], "L/T")
        # H and L are distinct references. Here the first equation retains L/H.
        self.assertRaises(ValueError, lambda: r.equation)

    def test_algebraic_and_anchors(self):
        r = nondimensionalize("x = v*t + 0.5*a*t**2", MOTION,
                              scales={"t": "L/U", "x": "L", "v": "U"}, variables=["a"])
        self.assertEqual(r.substitutions["a"], "(U**2/L)*a_nd")
        self.assertFalse(r.groups)
        self.assertEqual(r.normalizations, ("L",))

    def test_free_scale_and_dimensionless_variable(self):
        r = nondimensionalize("x = z*v*t", {**MOTION, "z": Dimension()},
                              variables=["x", "t", "z"], using=())
        self.assertEqual(set(r.free_scales), {"x_ref", "t_ref"})
        self.assertEqual(r.scales["z"], "1")
        self.assertEqual(r.substitutions["z"], "z_nd")

    def test_distinct_reynolds_numbers(self):
        q = dict(u=L/T, x=L, t=T, nu=L**2/T, nu2=L**2/T)
        r = nondimensionalize("D(u,t) = nu*D(u,x,2) + nu2*D(u,x,2)", q,
                              scales={"x": "L", "u": "U"},
                              roles={"nu2": "kinematic_viscosity"})
        self.assertEqual(len(r.groups), 2)
        self.assertEqual(len(set(r.groups.values())), 2)

    def test_froude_powers_and_zero_left(self):
        q = {"u": L/T, "x": L, "g": L/T**2}
        r = nondimensionalize(["0 = u**2 - g*x", "g*x = u**2"], q,
                              scales={"u": "U", "x": "L"})
        self.assertEqual(r.matches["1/Fr**2"].power, -2)
        self.assertEqual(r.matches["Fr**2"].power, 2)
        self.assertEqual(r.groups, {"Fr": "U/(g**(1/2)*L**(1/2))"})
        self.assertEqual(r.normalizations, ("U**2", "g*L"))

    def test_anchor_instead_of_default_basis(self):
        q = dict(x=L, y=L, t=T, u=L, v=L/T, b=L**3/T**2)
        r = nondimensionalize(["D(u,t)=v", "D(v,t)=b*D(u,x,2,y)"], q,
                              scales={"x": "L", "y": "L", "t": "T",
                                      "u": "H", "v": "H/T"})
        self.assertEqual(r.equations[0], "D(u_nd, t_nd) = v_nd")
        self.assertEqual(r.groups, {"Pi1": "b*T**2/L**3"})

    def test_fractional_power_and_reused_name(self):
        q = {"a": L**3, "x": L, "Pi1": L}
        r = nondimensionalize("x=a**(1/3)", q, scales={"x": "X"})
        self.assertEqual(r.groups, {"Pi2": "a**(1/3)/X"})

    def test_wrong_inputs(self):
        for eq in ("D(x,t)=a", "D(x,t,0)=v", "D(x,t,-1)=v", "D(x,t,True)=v",
                   "D(x,t,1.5)=v", "D(x,t,n)=v", "D(x,z)=v", "D(x,x)=1",
                   "D(x+t,t)=v", "D(x,t,k=1)=v", "D(x)=v", "x=x.real",
                   "x=__import__('os')", "x=x[0]", "x=sin(t)*x", "x=x/0",
                   "x=x**(1/0)", "x=1e999999999*x", "x=x # hidden", "x==x"):
            with self.subTest(eq=eq), self.assertRaises(ValueError):
                nondimensionalize(eq, MOTION)
        for anchor in ({"x": "t", "t": "T"}, {"x": "A", "t": "A"},
                       {"x": "v"}, {"x": "unknown*t"}, {"x": "1"},
                       {"z": "Z"}, {"x": "0"}, {"x": "open('file')"}):
            with self.subTest(anchor=anchor), self.assertRaises(ValueError):
                nondimensionalize("x=v*t", MOTION, scales=anchor)
        with self.assertRaises(ValueError):
            nondimensionalize("x=v*t", MOTION, variables=["t"], using=["t"])
        with self.assertRaises(ValueError):
            nondimensionalize([], MOTION)
        with self.assertRaises(ValueError):
            nondimensionalize("x=x", {**MOTION, "x_nd": L}, variables=["x"])

    def test_derivative_checker(self):
        self.assertTrue(check_equation("D(x,t,2)=a", MOTION).valid)
        self.assertFalse(check_equation("D(x,t)=a", MOTION).valid)


def substitution_errors(samples=100):
    """Compare each original side to factor times its scaled side off solution."""
    rng = random.Random(712)
    cases = [
        ([OSCILLATOR], SPRING, {"x": "A"}, ("m", "k"),
         {"D(x, t)": "A/T0", "D(x, t, 2)": "A/T0**2"}),
        (["D(w,t)=alpha*D(w,x,2)"], HEAT, {"x": "L", "w": "W"}, ("alpha",),
         {"D(w, t)": "W*alpha/L**2", "D(w, x, 2)": "W/L**2"}),
        ([MOMENTUM], FLOW, {"x": "L", "u": "U"}, ("rho",),
         {"D(u, t)": "U**2/L", "D(u, x)": "U/L", "D(p, x)": "rho*U**2/L",
          "D(u, x, 2)": "U/L**2"}),
        (["D(u,t)=v", "D(v,t)=b*D(u,x,2,y)"],
         dict(x=L, y=L, t=T, u=L, v=L/T, b=L**3/T**2),
         {"x": "L", "y": "L", "t": "T", "u": "H"}, (),
         {"D(u, t)": "H/T", "D(v, t)": "L/T**2", "D(u, x, 2, y)": "H/L**3"}),
        (["x=v*t + 0.5*a*t**2"], MOTION, {"x": "L", "t": "T"}, (), {}),
        (["x = A*sin(w*t) - sqrt(v**2*t**2)"],
         dict(x=L, A=L, v=L/T, w=T**-1, t=T), {"x": "L", "t": "T"}, (), {}),
    ]
    for eqs, q, anchors, using, jets in cases:
        r = nondimensionalize(eqs, q, scales=anchors, using=using)
        for _ in range(samples):
            data = {name: 10**rng.uniform(-1, 1)
                    for name in sorted(set(q) | set(anchors.values()))}
            if q is SPRING:
                data["T0"] = math.sqrt(data["m"]/data["k"])
            for var, expr in r.substitutions.items():
                data[var + "_nd"] = rng.uniform(-2, 2)
                data[var] = value(expr, data)
            for deriv, factor in jets.items():
                scaled = ast.parse(deriv, mode="eval").body
                for arg in scaled.args:
                    if isinstance(arg, ast.Name):
                        arg.id += "_nd"
                z = rng.uniform(-2, 2)
                data[ast.unparse(scaled)] = z
                data[deriv] = z * value(factor, data)
            for group, formula in r.groups.items():
                data[group] = value(formula, data)
            for eq, output, factor in zip(eqs, r.equations, r.normalizations):
                for raw, reduced in zip(eq.split("="), output.split("=")):
                    actual = value(reduced, data)*value(factor, data)
                    expected = value(raw, data)
                    yield abs(actual-expected)/max(1, abs(actual), abs(expected))


class EquivalenceTests(unittest.TestCase):
    def test_rescaling(self):
        errors = list(substitution_errors())
        self.assertEqual(len(errors), 1400)
        self.assertTrue(all(e < 1e-11 for e in errors), max(errors))
