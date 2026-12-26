"""Check dimensions without executing the supplied equation."""

import ast
from dataclasses import dataclass
from fractions import Fraction
from typing import Mapping

from .dimensions import Dimension


@dataclass(frozen=True)
class EquationResult:
    errors: tuple[str, ...]

    @property
    def valid(self) -> bool:
        return not self.errors


def _format(dim):
    axes = ("M", "L", "T", "theta", "I", "N", "J")
    return " ".join(name if p == 1 else f"{name}^{p}"
                    for name, p in zip(axes, dim.exponents) if p) or "1"


def _number(node, source):
    if isinstance(node, ast.Constant) and type(node.value) in (int, float):
        if isinstance(node.value, int):
            return Fraction(node.value)
        return Fraction(ast.get_source_segment(source, node))
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
        value = _number(node.operand, source)
        return -value if isinstance(node.op, ast.USub) else value
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
        try:
            return _number(node.left, source) / _number(node.right, source)
        except ZeroDivisionError:
            raise ValueError("Zero denominator in exponent") from None
    raise ValueError("Expected a numeric constant or a rational exponent")


def check_equation(equation: str, quantities: Mapping[str, Dimension]) -> EquationResult:
    """Check sums, differences and equality. Invalid syntax or names raise ValueError."""
    if equation.count("=") != 1:
        raise ValueError("Expected one equality written with '='")
    errors = []

    def compare(left, right):
        # A literal zero can balance any dimension. Keep the first nonzero
        # term as the reference for the rest of an additive expression.
        if left is None:
            return right
        if right is not None and left[0].exponents != right[0].exponents:
            errors.append(f"{left[1]} [{_format(left[0])}] and "
                          f"{right[1]} [{_format(right[0])}] have different dimensions")
        return left

    def infer(node):
        label = ast.get_source_segment(source, node)
        if isinstance(node, ast.Name):
            if node.id not in quantities:
                raise ValueError(f"Unknown quantity: {node.id}")
            dim = quantities[node.id]
            if not isinstance(dim, Dimension):
                raise TypeError(f"Expected a Dimension for {node.id!r}")
            return dim, label
        if isinstance(node, ast.Constant):
            return (Dimension(), label) if _number(node, source) else None
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            return infer(node.operand)
        if isinstance(node, ast.BinOp):
            left = infer(node.left)
            if isinstance(node.op, ast.Pow):
                power = _number(node.right, source)
                if left is None and power <= 0:
                    raise ValueError("Zero requires a positive power")
                return (left[0] ** power, label) if left else None
            right = infer(node.right)
            if isinstance(node.op, (ast.Add, ast.Sub)):
                return compare(left, right)
            if isinstance(node.op, ast.Mult):
                return (left[0] * right[0], label) if left and right else None
            if isinstance(node.op, ast.Div):
                if right is None:
                    raise ValueError("Division by zero")
                return (left[0] / right[0], label) if left else None
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                and len(node.args) == 1 and not node.keywords):
            name = node.func.id
            arg = infer(node.args[0])
            if name == "sqrt":
                return (arg[0] ** Fraction(1, 2), label) if arg else None
            if name in ("sin", "cos", "tan", "exp", "log"):
                if arg and not arg[0].is_dimensionless():
                    errors.append(f"{name} requires a dimensionless argument, "
                                  f"got {arg[1]} [{_format(arg[0])}]")
                return Dimension(), label
        raise ValueError(f"Unsupported expression: {label}")

    sides = []
    for source in equation.split("="):
        source = source.strip()
        if "#" in source:
            raise ValueError("Comments are not allowed in equations")
        try:
            tree = ast.parse(source, mode="eval")
        except SyntaxError:
            raise ValueError(f"Invalid equation side: {source!r}") from None
        sides.append(infer(tree.body))
    compare(*sides)
    return EquationResult(tuple(errors))
