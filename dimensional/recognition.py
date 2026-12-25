"""Recognize exact powers of standard fluid mechanics groups."""

from fractions import Fraction
from typing import Mapping, NamedTuple, Optional

from .dimensions import Dimension


class GroupMatch(NamedTuple):
    """The input product equals the named dimensionless number raised to power."""

    name: str
    symbol: str
    power: Fraction


_M = Dimension(M=1)
_L = Dimension(L=1)
_T = Dimension(T=1)
_DIMENSIONS = {
    "speed": _L / _T,
    "length": _L,
    "gravity": _L / _T**2,
    "kinematic_viscosity": _L**2 / _T,
    "thermal_diffusivity": _L**2 / _T,
    "density": _M / _L**3,
    "dynamic_viscosity": _M / (_L * _T),
}
_ROLES = {
    "V": "speed", "v": "speed", "U": "speed", "u": "speed",
    "L": "length", "D": "length", "g": "gravity",
    "nu": "kinematic_viscosity", "ν": "kinematic_viscosity",
    "alpha": "thermal_diffusivity", "α": "thermal_diffusivity",
    "rho": "density", "ρ": "density",
    "mu": "dynamic_viscosity", "μ": "dynamic_viscosity",
}
_FORMULAS = (
    ("Reynolds", "Re", dict(speed=1, length=1, kinematic_viscosity=-1)),
    ("Reynolds", "Re", dict(density=1, speed=1, length=1, dynamic_viscosity=-1)),
    ("Froude", "Fr", dict(speed=1, gravity=Fraction(-1, 2), length=Fraction(-1, 2))),
    ("Prandtl", "Pr", dict(kinematic_viscosity=1, thermal_diffusivity=-1)),
)


def recognize_group(
    group: Mapping[str, Fraction],
    quantities: Mapping[str, Dimension],
    *,
    roles: Optional[Mapping[str, str]] = None,
) -> Optional[GroupMatch]:
    """Match one Buckingham product, or return None for an unknown group.

    Map quantity names to physical roles to override conventional symbols.
    Require both the correct dimensions and an exact multiple of a formula.
    """
    powers = {}
    for name, exponent in group.items():
        if not exponent:
            continue
        role = (roles or {}).get(name, _ROLES.get(name, name))
        dimension = quantities.get(name)
        if role in powers or role not in _DIMENSIONS:
            return None
        if not isinstance(dimension, Dimension) or dimension.exponents != _DIMENSIONS[role].exponents:
            return None
        powers[role] = Fraction(exponent)

    for name, symbol, formula in _FORMULAS:
        if powers.keys() == formula.keys():
            ratios = {powers[key] / value for key, value in formula.items()}
            if len(ratios) == 1:
                return GroupMatch(name, symbol, ratios.pop())
    return None
