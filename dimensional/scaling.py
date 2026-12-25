"""Power laws determined by dimensional constraints."""

from fractions import Fraction
from typing import Mapping

from .buckingham import _reduce, dimensional_matrix
from .dimensions import Dimension


def scaling_law(
    target: Dimension, quantities: Mapping[str, Dimension]
) -> dict[str, Fraction]:
    """Return the unique powers that give the product the target dimension.

    Omit zero exponents. Raise ValueError if the target is unreachable or
    the powers are not unique. Dimensions cannot fix a numerical prefactor.
    """
    if not isinstance(target, Dimension):
        raise TypeError("Expected a Dimension for the target")
    rows = dimensional_matrix(quantities)
    for row, exponent in zip(rows, target.exponents):
        row.append(exponent)

    # Solve A p = target. A pivot in the augmented column means 0 = 1,
    # even when there are also free variables among the inputs.
    pivots = _reduce(rows)
    if len(quantities) in pivots:
        raise ValueError("No solution: the inputs cannot produce the target dimension")
    if len(pivots) < len(quantities):
        raise ValueError("Underdetermined: the scaling exponents are not unique")

    # With full column rank the left block reduces to the identity.
    return {name: row[-1] for name, row in zip(quantities, rows) if row[-1]}
