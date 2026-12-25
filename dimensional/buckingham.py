"""Buckingham pi groups from the exact null space of a dimensional matrix."""

from fractions import Fraction
from math import gcd, lcm
from typing import Mapping

from .dimensions import Dimension


def dimensional_matrix(quantities: Mapping[str, Dimension]) -> list[list[Fraction]]:
    """Return seven rows (M, L, T, theta, I, N, J), one column per input."""
    if not isinstance(quantities, Mapping):
        raise TypeError("Expected a mapping of names to Dimension objects")
    rows = [[] for _ in Dimension().exponents]
    for name, dimension in quantities.items():
        if not isinstance(name, str) or not name.strip():
            raise ValueError("Quantity names must be nonempty strings")
        if not isinstance(dimension, Dimension):
            raise TypeError(f"Expected a Dimension for {name!r}")
        for row, exponent in zip(rows, dimension.exponents):
            row.append(exponent)
    return rows


def _reduce(rows):
    """Reduce rows in place and return pivot columns in pivot row order."""
    pivots = []
    for col in range(len(rows[0])):
        i = len(pivots)
        pivot = next((r for r in range(i, len(rows)) if rows[r][col]), None)
        if pivot is None:
            continue
        rows[i], rows[pivot] = rows[pivot], rows[i]
        scale = rows[i][col]
        rows[i] = [x / scale for x in rows[i]]
        for r, row in enumerate(rows):
            factor = row[col]
            if r != i and factor:
                rows[r] = [x - factor * y for x, y in zip(row, rows[i])]
        pivots.append(col)
        if len(pivots) == len(rows):
            break
    return pivots


def _primitive(vector):
    """Clear denominators and make the first nonzero exponent positive."""
    scale = lcm(*(x.denominator for x in vector))
    values = [int(x * scale) for x in vector]
    divisor = gcd(*values)
    if next(x for x in values if x) < 0:
        divisor = -divisor
    return [x // divisor for x in values]


def buckingham_pi(quantities: Mapping[str, Dimension]) -> list[dict[str, int]]:
    """Return independent dimensionless products as name-to-exponent dicts.

    Each free column yields one basis vector of the rational null space.
    Input order selects the pivots. Zero powers are omitted.
    """
    rows = dimensional_matrix(quantities)
    pivots = _reduce(rows)
    groups = []
    for free in range(len(quantities)):
        if free in pivots:
            continue
        # Set one free exponent to 1 and solve for the pivot exponents.
        vector = [Fraction(0)] * len(quantities)
        vector[free] = Fraction(1)
        for row, pivot in zip(rows, pivots):
            vector[pivot] = -row[free]
        powers = _primitive(vector)
        groups.append({name: p for name, p in zip(quantities, powers) if p})
    return groups
