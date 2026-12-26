"""Compare model and prototype similarity groups in log space."""

from math import exp, fsum, isfinite, log, log1p
from typing import Mapping, NamedTuple, Optional


class ScaleResult(NamedTuple):
    """Model/prototype ratios at the best joint fit and individual optima."""

    scales: dict[str, float]
    ratios: dict[str, float]
    individual: dict[str, bool]
    matched: bool


def _log_scale(value):
    if not isfinite(value) or value <= 0:
        raise ValueError("Scale ratios must be positive and finite")
    return log(value)


def scale_check(
    groups: Mapping[str, Mapping[str, float]],
    fixed: Mapping[str, float],
    *,
    adjust: Optional[Mapping[str, tuple[float, float]]] = None,
    tolerance: float = 1e-9,
) -> ScaleResult:
    """Minimize the largest absolute log group ratio with zero or one control.

    Each named group maps variables to powers. Supply model/prototype
    ratios for all variables, with an optional bounded adjustable ratio.
    A match allows a multiplicative factor of 1 + tolerance either way.
    """
    if not groups or not isfinite(tolerance) or tolerance < 0:
        raise ValueError("Provide groups and a finite nonnegative tolerance")
    logs = {name: _log_scale(value) for name, value in fixed.items()}
    control = None
    low = high = 0.0
    if adjust:
        if len(adjust) != 1 or fixed.keys() & adjust.keys():
            raise ValueError("Choose one adjustable variable outside fixed")
        control, bounds = next(iter(adjust.items()))
        low, high = map(_log_scale, bounds)
        if low > high:
            raise ValueError("Lower bound exceeds upper bound")

    # Each log group ratio is a*x + b, where x is the log control ratio.
    lines = {}
    for label, powers in groups.items():
        if not powers or not all(map(isfinite, powers.values())) or not any(powers.values()):
            raise ValueError(f"Invalid powers for {label!r}")
        missing = powers.keys() - logs.keys() - {control}
        if missing:
            raise ValueError(f"Missing scale ratios for {missing}")
        offset = fsum(p * logs[k] for k, p in powers.items() if k != control)
        lines[label] = float(powers.get(control, 0)), offset

    # For a nonconstant line, |a*x+b| <= error gives an interval centered
    # on its root with radius error/|a|. All intervals intersect iff every
    # pair intersects, including the allowed control range.
    roots = []
    individual = {}
    error = 0.0
    limit = log1p(tolerance)
    for label, (a, b) in lines.items():
        if a:
            root, weight = -b / a, abs(a)
            best = weight * max(low - root, root - high, 0.0)
            for other, w in roots:
                error = max(error, abs(root - other) / (1 / weight + 1 / w))
            roots.append((root, weight))
        else:
            best = abs(b)
        individual[label] = best <= limit
        error = max(error, best)

    # Break ties in favor of the scale nearest unity.
    left, right = low, high
    for root, weight in roots:
        left = max(left, root - error / weight)
        right = min(right, root + error / weight)
    x = min(high, max(low, min(right, max(left, 0.0))))
    scales = dict(fixed)
    if control is not None:
        scales[control] = min(bounds[1], max(bounds[0], exp(x)))
    ratios = {key: exp(a * x + b) for key, (a, b) in lines.items()}
    return ScaleResult(scales, ratios, individual, error <= limit)
