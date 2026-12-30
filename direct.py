"""Exact direct integral test against horizontal boosts."""

from fractions import Fraction as Q
from functools import cache
from math import comb, factorial


@cache
def one(m, d, p):
    # Integrate t^p times the d-th derivative of (1-t²)^(4m)
    return sum(
        (-1) ** j
        * comb(4 * m, j)
        * factorial(2 * j)
        // factorial(2 * j - d)
        * Q(2, p + 2 * j - d + 1)
        for j in range(4 * m + 1)
        if 2 * j >= d and not (p + 2 * j - d) % 2
    )


@cache
def G(m, i, j, k):
    return sum(
        (-1) ** (u + v)
        * comb(m, u)
        * comb(m - u, v)
        * one(m, 2 * u, i)
        * one(m, 2 * v, j)
        * one(m, 2 * (m - u - v), k)
        for u in range(m + 1)
        for v in range(m - u + 1)
    )


def power(m, r, x, y):
    return sum(
        comb(r, i)
        * comb(r - i, j)
        * comb(r - i - j, k)
        * (-x) ** i
        * (-y) ** j
        * (4 + x * x + y * y) ** (r - i - j - k)
        * G(m, i, j, k)
        for i in range(0, r + 1, 2)
        for j in range(0, r - i + 1, 2)
        for k in range(0, r - i - j + 1, 2)
    )


for m in range(1, 10):
    for x, y in [(Q(3, 5), Q(4, 5)), (Q(1), Q(1, 100)), (Q(3, 4), Q(4, 5))]:
        if not power(m, 2 * m - 1, x, y) == 0:
            raise ArithmeticError
        if (
            not power(m, 2 * m, x, y)
            == factorial(2 * m) * (1 - x * x - y * y) ** m * one(m, 0, 0) ** 3
        ):
            raise ArithmeticError
    print("Direct integrated moment", 2 * m, "passes")
