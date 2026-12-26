"""Constant-scale nondimensionalization with exact monomial arithmetic."""

import ast
import keyword
from dataclasses import dataclass
from fractions import Fraction
from typing import Mapping, Optional, Sequence, Union
from unicodedata import normalize

from .buckingham import _reduce, buckingham_pi, dimensional_matrix
from .dimensions import Dimension
from .equations import _derivative, _number, _parse, check_equation
from .recognition import GroupMatch, recognize_group
from .scaling import scaling_law


@dataclass(frozen=True)
class NondimensionalResult:
    """Expressions use Python arithmetic and D(field, coordinate[, order], ...)."""

    equations: tuple[str, ...]
    scales: dict[str, str]
    substitutions: dict[str, str]
    normalizations: tuple[str, ...]
    groups: dict[str, str]
    matches: dict[str, GroupMatch]
    free_scales: dict[str, Dimension]
    basis: tuple[str, ...]
    scale_freedom: tuple[dict[str, int], ...]

    @property
    def equation(self):
        if len(self.equations) != 1:
            raise ValueError("Use .equations for systems")
        return self.equations[0]


def _product(a, b, power=1):
    """Multiply a by b**power in exponent space."""
    result = a.copy()
    for name, exponent in b.items():
        result[name] = result.get(name, 0) + exponent * power
        if not result[name]:
            del result[name]
    return result


def _dim(powers, quantities):
    dim = Dimension()
    for name, power in powers.items():
        dim = dim * quantities[name]**power
    return dim


def _power(name, exponent):
    if exponent == 1:
        return name
    if exponent.denominator == 1:
        return f"{name}**{exponent}"
    return f"{name}**({exponent})"


def _formula(powers):
    top = [_power(k, p) for k, p in powers.items() if p > 0]
    bottom = [_power(k, -p) for k, p in powers.items() if p < 0]
    num = "*".join(top) or "1"
    if not bottom:
        return num
    den = "*".join(bottom)
    return f"{num}/({den})" if len(bottom) > 1 else f"{num}/{den}"


def _identifier(name):
    if (not isinstance(name, str) or not name.isidentifier()
            or keyword.iskeyword(name) or normalize("NFKC", name) != name):
        raise ValueError(f"Invalid symbol: {name!r}")


def _monomial(node, source, constants):
    if isinstance(node, ast.Name) and node.id in constants:
        return {node.id: Fraction(1)}
    if isinstance(node, ast.Constant) and _number(node, source) == 1:
        return {}
    if isinstance(node, ast.BinOp):
        a = _monomial(node.left, source, constants)
        if isinstance(node.op, ast.Pow):
            return _product({}, a, _number(node.right, source))
        if isinstance(node.op, (ast.Mult, ast.Div)):
            b = _monomial(node.right, source, constants)
            return _product(a, b, -1 if isinstance(node.op, ast.Div) else 1)
    raise ValueError(f"Expected a monomial in known constant scales: {source}")


def _choose_scales(variables, quantities, anchors, using):
    constants = {k: d for k, d in quantities.items() if k not in variables}
    candidates = {}
    nodes = {}
    # Bare fresh symbols inherit the anchored variable's dimension. Resolve
    # them all first so compound anchors can refer to them in either order.
    for name, expr in anchors.items():
        if not isinstance(expr, str) or "=" in expr:
            raise ValueError("Scale expressions must be strings without '='")
        _, node = next(_parse(expr + " = 1"))
        nodes[name] = node
        if isinstance(node, ast.Name) and node.id not in quantities:
            constants.setdefault(node.id, quantities[name])
    scales = {}
    for name, node in nodes.items():
        powers = _monomial(node, anchors[name].strip(), constants)
        if _dim(powers, constants).exponents != quantities[name].exponents:
            raise ValueError(f"Inconsistent scale for {name}: {anchors[name]}")
        scales[name] = powers
        for key in powers:
            candidates[key] = constants[key]
    for key in using:
        if key not in constants:
            raise ValueError(f"Unknown or variable reference scale: {key}")
        candidates[key] = constants[key]

    # Prefer earlier independent columns. The null space describes all
    # dimension-preserving changes to an inferred monomial of the basis.
    keys = tuple(candidates)
    basis = {keys[i]: candidates[keys[i]] for i in _reduce(dimensional_matrix(candidates))}
    free = {}
    for name in quantities:
        if name not in variables or name in scales:
            continue
        try:
            scales[name] = scaling_law(quantities[name], basis)
        except ValueError:
            # The basis is independent, so the target adds a missing dimension.
            symbol = name + "_ref"
            while symbol in quantities or symbol in constants:
                symbol += "_"
            free[symbol] = basis[symbol] = constants[symbol] = quantities[name]
            scales[name] = {symbol: Fraction(1)}
    return scales, constants, free, tuple(basis), tuple(buckingham_pi(candidates))


@dataclass
class _Term:
    # The physical expression equals the monomial times the reduced body.
    scale: dict
    body: str
    zero: bool = False


class _Transform:
    def __init__(self, scales, constants, roles):
        self.scales = scales
        self.constants = constants
        self.roles = roles
        self.groups = {}
        self.matches = {}
        self.names = {name: name + "_nd" for name in scales}
        self.reserved = constants.keys() | scales.keys()
        self.aliases = {}

    def coefficient(self, powers):
        if not _dim(powers, self.constants).is_dimensionless():
            raise ValueError("Residual dimensional coefficient")
        key = tuple(sorted(powers.items()))
        match = recognize_group(powers, self.constants, roles=self.roles)
        if match and match.symbol not in self.reserved:
            # Define the conventional group once, even for Re**-1 or Fr**2.
            base = {k: v / match.power for k, v in powers.items()}
            symbol = match.symbol
            base_key = tuple(sorted(base.items()))
            if symbol not in self.groups:
                self.groups[symbol] = _formula(base)
                self.aliases[base_key] = symbol
            if self.aliases.get(base_key) == symbol:
                expr = _formula({symbol: match.power})
                self.matches[expr] = match
                return expr
        if key in self.aliases:
            return self.aliases[key]
        i = 1
        while f"Pi{i}" in self.groups or f"Pi{i}" in self.reserved:
            i += 1
        symbol = f"Pi{i}"
        self.groups[symbol] = _formula(powers)
        self.aliases[key] = symbol
        if match:
            self.matches[symbol] = match
        return symbol

    def relative(self, term, reference):
        if term.zero:
            return "0"
        ratio = _product(term.scale, reference, -1)
        if not ratio:
            return term.body
        coeff = self.coefficient(ratio)
        return coeff if term.body == "1" else f"({coeff})*({term.body})"

    def visit(self, node, source):
        # check_equation has already validated the complete syntax tree.
        def visit(child):
            return self.visit(child, source)

        if isinstance(node, ast.Name):
            if node.id in self.scales:
                return _Term(self.scales[node.id], self.names[node.id])
            return _Term({node.id: Fraction(1)}, "1")
        if isinstance(node, ast.Constant):
            value = _number(node, source)
            return _Term({}, str(value), value == 0)
        if isinstance(node, ast.UnaryOp):
            a = visit(node.operand)
            if isinstance(node.op, ast.UAdd) or a.zero:
                return a
            return _Term(a.scale, f"-({a.body})")
        if isinstance(node, ast.Call):
            name = node.func.id
            if name == "D":
                field, axes = _derivative(node)
                factor = self.scales[field.id]
                args = [self.names[field.id]]
                for axis, order in axes:
                    factor = _product(factor, self.scales[axis], -order)
                    args.append(self.names[axis])
                    if order != 1:
                        args.append(str(order))
                return _Term(factor, f"D({', '.join(args)})")
            a = visit(node.args[0])
            if name == "sqrt":
                return _Term(_product({}, a.scale, Fraction(1, 2)),
                             f"sqrt({a.body})", a.zero)
            return _Term({}, f"{name}({self.relative(a, {})})")
        a = visit(node.left)
        if isinstance(node.op, ast.Pow):
            power = _number(node.right, source)
            body = "1" if a.body == "1" else f"({a.body})**({power})"
            return _Term(_product({}, a.scale, power), body, a.zero)
        b = visit(node.right)
        if isinstance(node.op, (ast.Add, ast.Sub)):
            sign = "+" if isinstance(node.op, ast.Add) else "-"
            ref = b.scale if a.zero else a.scale
            body = f"({self.relative(a, ref)}) {sign} ({self.relative(b, ref)})"
            return _Term(ref, body, a.zero and b.zero)
        if a.zero or b.zero:
            return _Term({}, "0", True)
        if isinstance(node.op, ast.Div):
            body = a.body if b.body == "1" else f"({a.body})/({b.body})"
            return _Term(_product(a.scale, b.scale, -1), body)
        body = f"({a.body})*({b.body})"
        if a.body == "1" or b.body == "1":
            body = b.body if a.body == "1" else a.body
        return _Term(_product(a.scale, b.scale), body)

    def equation(self, equation):
        left, right = (self.visit(node, src) for src, node in _parse(equation))
        reference = right.scale if left.zero else left.scale
        parts = [self.relative(term, reference) for term in (left, right)]
        # Drop only redundant parentheses using Python's own precedence rules.
        output = " = ".join(ast.unparse(ast.parse(s, mode="eval")) for s in parts)
        units = {v: Dimension() for v in (*self.names.values(), *self.groups)}
        check = check_equation(output, units)
        if not check.valid:
            raise ValueError("; ".join(check.errors))
        return output, _formula(reference)


def nondimensionalize(
    equations: Union[str, Sequence[str]],
    quantities: Mapping[str, Dimension],
    *,
    scales: Optional[Mapping[str, str]] = None,
    variables: Sequence[str] = (),
    using: Optional[Sequence[str]] = None,
    roles: Optional[Mapping[str, str]] = None,
) -> NondimensionalResult:
    """Scale algebraic and differential equations by positive constant products.

    Anchor variables with scales={'x': 'L', 'u': 'U'}. Derivative arguments
    and anchor keys are automatically variables. List other varying symbols
    in variables. All remaining quantities are positive constant parameters.
    By default infer from anchors then parameters in input order. Pass using
    to restrict the additional parameters or choose their priority.
    """
    dimensional_matrix(quantities)
    for name in quantities:
        _identifier(name)
    if isinstance(equations, str):
        equations = (equations,)
    equations = tuple(equations)
    if not equations:
        raise ValueError("Provide at least one equation")
    if isinstance(variables, str) or isinstance(using, str):
        raise TypeError("Pass variables and using as sequences of names")
    scales = scales or {}
    varying = set(variables) | set(scales)
    fields, axes = set(), set()
    for equation in equations:
        check = check_equation(equation, quantities)
        if not check.valid:
            raise ValueError("; ".join(check.errors))
        for _, root in _parse(equation):
            for node in ast.walk(root):
                if isinstance(node, ast.Call) and node.func.id == "D":
                    field, coords = _derivative(node)
                    fields.add(field.id)
                    axes.update(axis for axis, order in coords)
    if fields & axes:
        raise ValueError("Fields and independent coordinates must be distinct")
    varying.update(fields | axes)
    if varying - quantities.keys():
        raise ValueError(f"Unknown variables: {varying - quantities.keys()}")
    if using is None:
        using = [k for k in quantities if k not in varying]
    products, constants, free, basis, freedom = _choose_scales(
        varying, quantities, scales, using)
    for name, product in products.items():
        if _dim(product, constants).exponents != quantities[name].exponents:
            raise ValueError(f"Inconsistent inferred scale for {name}")
    transform = _Transform(products, constants, roles)
    if set(transform.names.values()) & (constants.keys() | varying):
        raise ValueError("Generated _nd names overlap existing symbols")
    outputs, factors = zip(*(transform.equation(eq) for eq in equations))
    # Independently check each normalization against both original sides.
    units = {**quantities, **constants}
    for eq, factor in zip(equations, factors):
        for side in eq.split("="):
            if not check_equation(f"{side} = {factor}", units).valid:
                raise ValueError(f"Inconsistent normalization: {factor}")
    scale_text = {k: _formula(v) for k, v in products.items()}
    substitutions = {k: f"({scale_text[k]})*{transform.names[k]}" if v
                     else transform.names[k] for k, v in products.items()}
    return NondimensionalResult(outputs, scale_text, substitutions, factors,
                                transform.groups, transform.matches, free, basis, freedom)
