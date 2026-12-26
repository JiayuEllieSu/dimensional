"""Compare experimental curves after dimensional rescaling."""

from bisect import bisect_left
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import isfinite, prod, sqrt
from statistics import mean

from .scaling import scaling_law


@dataclass
class CollapseResult:
    x_group: dict[str, Fraction]
    y_group: dict[str, Fraction]
    curves: list[list[tuple[float, float]]]
    rmse: float


def _interpolate(curve, x):
    i = bisect_left(curve, (x,))
    b, v = curve[i]
    if b == x:
        return v
    a, u = curve[i - 1]
    return u + (v - u) * ((x - a) / (b - a))


def data_collapse(runs, dimensions, *, x, y, scales):
    """Rescale runs of measurement dictionaries using independent scales.

    Compare all pairs by linear interpolation at the pooled sample locations
    inside the common x interval. RMSE is in dimensionless y units.
    """
    scales = list(scales)
    if len(set([x, y, *scales])) != len(scales) + 2:
        raise ValueError("Axes and reference quantities must be distinct")
    refs = {name: dimensions[name] for name in scales}

    def group(axis):
        powers = scaling_law(dimensions[axis], refs)
        return {axis: Fraction(1), **{k: -p for k, p in powers.items()}}

    gx, gy = group(x), group(y)

    def point(row):
        values = {k: float(row[k]) for k in [x, y, *scales]}
        if not all(map(isfinite, values.values())) or any(values[k] <= 0 for k in scales):
            raise ValueError("Measurements must be finite and scales positive")
        return tuple(prod(values[k] ** float(p) for k, p in g.items()) for g in (gx, gy))

    curves = [sorted(point(row) for row in run) for run in runs]
    if len(curves) < 2:
        raise ValueError("Provide at least two runs")
    for curve in curves:
        if len(curve) < 2 or len({a for a, _ in curve}) != len(curve):
            raise ValueError("Each run needs at least two points and unique scaled x values")
    lo = max(c[0][0] for c in curves)
    hi = min(c[-1][0] for c in curves)
    if lo >= hi:
        raise ValueError("Runs need a common scaled x interval")
    grid = sorted({a for c in curves for a, _ in c if lo <= a <= hi})
    errors = ((u - v)**2 for a in grid
              for u, v in combinations((_interpolate(c, a) for c in curves), 2))
    return CollapseResult(gx, gy, curves, sqrt(mean(errors)))
