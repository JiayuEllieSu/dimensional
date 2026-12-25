"""Exact arithmetic on the seven SI base dimensions."""

from fractions import Fraction


class Dimension:
    def __init__(self, M=0, L=0, T=0, theta=0, I=0, N=0, J=0):
        self.exponents = (
            Fraction(M),
            Fraction(L),
            Fraction(T),
            Fraction(theta),
            Fraction(I),
            Fraction(N),
            Fraction(J)
        )

    def __mul__(self, other):
        if not isinstance(other, Dimension):
            return NotImplemented
        return Dimension(*(a + b for a, b in zip(self.exponents, other.exponents)))

    def __truediv__(self, other):
        if not isinstance(other, Dimension):
            return NotImplemented
        return Dimension(*(a - b for a, b in zip(self.exponents, other.exponents)))

    def __pow__(self, power):
        if not isinstance(power, (int, float, Fraction)):
            return NotImplemented
        power = Fraction(power)
        return Dimension(*(a * power for a in self.exponents))

    def is_dimensionless(self):
        return not any(self.exponents)
