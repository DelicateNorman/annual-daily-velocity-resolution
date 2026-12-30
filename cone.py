"""Check a polynomial differential construction for the annual constraints."""

import json
import sys
from pathlib import Path


def require(ok):
    if not ok:
        raise ValueError("invalid certificate or insufficient order")


def decode(rows):
    require(type(rows) is list)
    poly = {}
    for row in rows:
        require(
            type(row) is list and len(row) == 4 and all(type(k) is int for k in row)
        )
        i, j, k, c = row
        require(min(i, j, k) >= 0 and c != 0 and (i, j, k) not in poly)
        poly[i, j, k] = c
    return poly


def divide(poly):
    """Divide in the last variable by Z^2-X^2-Y^2."""
    left = poly.copy()
    quotient = {}
    while left:
        i, j, k = max(left, key=lambda t: t[2])
        require(k >= 2)
        c = left.pop((i, j, k))
        quotient[i, j, k - 2] = c
        for t in ((i + 2, j, k - 2), (i, j + 2, k - 2)):
            left[t] = left.get(t, 0) + c
            if not left[t]:
                del left[t]
    return quotient


def check(data):
    require(type(data) is dict and set(data) == {"m", "even", "odd"})
    m = data["m"]
    require(type(m) is int and m >= 1)
    even, odd = decode(data["even"]), decode(data["odd"])
    require(bool(even or odd))
    for poly, n in ((even, m), (odd, m - 1)):
        if not poly:
            continue
        require(max(k for _, _, k in poly) >= 2 * n)
        for _ in range(n):
            poly = divide(poly)
    return m


if __name__ == "__main__":
    print(
        "Weighted annual constraints through total multiplier degree",
        check(json.loads(Path(sys.argv[1]).read_text())) - 1,
    )
