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
        literal = ast.get_source_segment(source, node)
        # Bound scientific notation before Fraction constructs a power of ten.
        exponent = literal.lower().partition("e")[2]
        if exponent and abs(int(exponent)) > 1000:
            raise ValueError("Numeric exponent too large")
        return Fraction(literal)
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
        value = _number(node.operand, source)
        return -value if isinstance(node.op, ast.USub) else value
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
        try:
            return _number(node.left, source) / _number(node.right, source)
        except ZeroDivisionError:
            raise ValueError("Zero denominator in exponent") from None
    raise ValueError("Expected a numeric constant or a rational exponent")


def _derivative(node):
    """D(field, x, 2, t) means two x derivatives and one t derivative."""
    if node.keywords or len(node.args) < 2:
        raise ValueError("Use D(field, coordinate[, order], ...)")
    arg = node.args[0]
    if isinstance(arg, ast.Name):
        field, axes = arg, []
    elif (isinstance(arg, ast.Call) and isinstance(arg.func, ast.Name)
          and arg.func.id == "D"):
        field, axes = _derivative(arg)
    else:
        raise ValueError("Derivative requires a field or another derivative")
    i = 1
    while i < len(node.args):
        axis = node.args[i]
        if not isinstance(axis, ast.Name):
            raise ValueError("Expected a derivative coordinate")
        i += 1
        order = 1
        if i < len(node.args) and isinstance(node.args[i], ast.Constant):
            order = node.args[i].value
            if type(order) is not int or order < 1:
                raise ValueError("Derivative order must be a positive integer")
            i += 1
        axes.append((axis.id, order))
    return field, axes


def _parse(equation):
    if equation.count("=") != 1:
        raise ValueError("Expected one equality written with '='")
    for source in equation.split("="):
        source = source.strip()
        if "#" in source:
            raise ValueError("Comments are not allowed in equations")
        try:
            node = ast.parse(source, mode="eval").body
        except (SyntaxError, RecursionError):
            raise ValueError(f"Invalid equation side: {source!r}") from None
        pending = [(node, 1)]
        while pending:
            current, depth = pending.pop()
            if depth > 100:
                raise ValueError("Expression too deeply nested")
            pending.extend((child, depth + 1) for child in ast.iter_child_nodes(current))
        yield source, node


def check_equation(equation: str, quantities: Mapping[str, Dimension]) -> EquationResult:
    """Check sums, differences and equality. Invalid syntax or names raise ValueError."""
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
                and node.func.id == "D"):
            field, axes = _derivative(node)
            dim = infer(field)[0]
            for axis, order in axes:
                if axis not in quantities:
                    raise ValueError(f"Unknown quantity: {axis}")
                if not isinstance(quantities[axis], Dimension):
                    raise TypeError(f"Expected a Dimension for {axis!r}")
                dim = dim / quantities[axis]**order
            return dim, label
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
    for source, node in _parse(equation):
        sides.append(infer(node))
    compare(*sides)
    return EquationResult(tuple(errors))
