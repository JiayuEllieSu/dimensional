"""Buckingham pi groups from the exact null space of a dimensional matrix."""

from fractions import Fraction
from itertools import combinations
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


def buckingham_pi(
    quantities: Mapping[str, Dimension], *, sparse: bool = False
) -> list[dict[str, int]]:
    """Return independent dimensionless products as name-to-exponent dicts.

    Each free column yields one basis vector of the rational null space.
    Input order selects the pivots. Zero powers are omitted.

    With sparse=True, minimize total nonzero powers, breaking ties by
    total absolute exponent. Enumeration can be costly for large inputs.
    """
    rows = dimensional_matrix(quantities)
    pivots = _reduce(rows)
    if sparse and len(quantities) - len(pivots) > 1:
        return _sparse_basis(tuple(quantities), rows[:len(pivots)])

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


def _circuits(rows, size, count):
    """Yield primitive dependencies with inclusion-minimal support."""
    for cols in combinations(range(count), size):
        sub = [[row[j] for j in cols] for row in rows]
        # In a minimal dependency the first size-1 columns are independent
        # and every coefficient in the expansion of the last is nonzero.
        if rows and _reduce(sub) != list(range(size - 1)):
            continue
        vector = [-row[-1] for row in sub[:size - 1]] + [Fraction(1)]
        if all(vector):
            yield dict(zip(cols, _primitive(vector)))


def _extend_basis(group, echelon):
    """Add a sparse row to an exact echelon basis if it increases rank."""
    row = {j: Fraction(x) for j, x in group.items()}
    while row:
        pivot = min(row)
        factor = row[pivot]
        if pivot not in echelon:
            echelon[pivot] = {j: x / factor for j, x in row.items()}
            return True
        for j, x in echelon[pivot].items():
            row[j] = row.get(j, 0) - factor * x
            if not row[j]:
                del row[j]
    return False


def _sparse_basis(names, rows):
    """Greedily select a minimum-weight basis from the circuits.

    Any nonminimal dependency splits into two with strictly smaller
    supports by eliminating a coordinate with a proper subdependency.
    Thus every sparsest basis consists of circuits. The vector matroid
    greedy algorithm is exact for the lexicographic weight (support, L1).
    """
    rank = len(rows)
    target = len(names) - rank
    echelon = {}
    groups = []
    for size in range(1, rank + 2):
        candidates = _circuits(rows, size, len(names))
        for group in sorted(candidates, key=lambda g: sum(map(abs, g.values()))):
            if _extend_basis(group, echelon):
                groups.append({names[j]: x for j, x in group.items()})
                if len(groups) == target:
                    return groups
    raise RuntimeError("Circuit enumeration did not span the null space")
