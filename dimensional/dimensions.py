'''
There are seven SI base dimensions: Mass, Length, Time, Temperature, Energy, Electric Current, Amount of Substance, and Luminous Intensity
'''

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
