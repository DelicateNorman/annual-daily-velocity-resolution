"""Independent checks of the annual conditions, smoothing and scan geometry."""

import json
import math
from copy import deepcopy
from pathlib import Path

import numpy as np
import sympy as s
from cone import check


def require(ok):
    if not ok:
        raise AssertionError("audit failed")


def rejected(d):
    try:
        check(d)
    except ValueError:
        return
    raise AssertionError("accepted a bad example")


def candidates():
    p = Path(__file__).with_name("example.json")
    entry = json.loads(p.read_text())
    require(check(entry) == 2)
    n = 0
    for key in ("even", "odd"):
        for j in range(len(entry[key])):
            for delta in (-3, 3):
                a = deepcopy(entry)
                a[key][j][3] += delta
                rejected(a)
                n += 1
    for key, value in (
        ("m", 3),
        ("m", True),
        ("even", entry["odd"]),
        ("odd", [[1, 0, 0, 1]]),
    ):
        rejected({**entry, key: value})
        n += 1
    print("Rejected mutations", n)


def symbolic():
    x, y, z, t = s.symbols("x y z t")
    v = (x, y, z)
    h = z * z - x * x - y * y
    count = 0
    for m in range(1, 7):

        def rows(p):
            return [[*d, int(c)] for d, c in s.Poly(p, *v).terms()]

        trial = {
            "m": m,
            "even": rows(h**m * (1 + x - z)),
            "odd": rows(h ** (m - 1) * (2 + y)),
        }
        require(check(trial) == m)
        rejected({**trial, "m": m + 1})
        # Parameterize the cone and check all symbol derivatives exactly.
        for poly, order in ((h**m, m), (h ** (m - 1), m - 1)):
            for i in range(order):
                for j in range(order - i):
                    for k in range(order - i - j):
                        val = s.diff(poly, x, i, y, j, z, k)
                        require(
                            s.expand(val.subs({x: 1 - t * t, y: 2 * t, z: 1 + t * t}))
                            == 0
                        )
                        count += 1
            require(s.diff(poly, z, order).subs({x: 1, y: 0, z: 1}) != 0)

        # Apply the differential operator directly to a weighted speed power.
        def apply(p, order=m):
            for _ in range(order):
                p = s.expand(s.diff(p, z, 2) - s.diff(p, x, 2) - s.diff(p, y, 2))
            return p

        line = 4 + z - s.Rational(3, 5) * x - s.Rational(4, 5) * y
        require(apply((x + y + z) ** (m - 1) * line ** (m + 1)) == 0)
        require(apply(z**m * line**m) != 0)
    print("Exact cone derivatives", count, "and direct speed tests through order six")


def kernels():
    for d in (0, 1, 3, 10, 25, 60):
        # Semicircle quadrature and independent eigenvalue check.
        j = np.arange(1, d + 2)
        angle = np.pi / (d + 2)
        coeff = np.sqrt(2 / (d + 2)) * np.sin(j * angle)
        u = angle * j
        weights = 2 / (d + 2) * np.sin(u) ** 2
        amp = np.sin(np.outer(u, j)) @ coeff / np.sin(u)
        require(abs(weights @ (amp**2) - 1) < 2e-13)
        mat = np.diag(np.full(d, 0.5), 1)
        lam = np.linalg.eigvalsh(mat + mat.T)[-1]
        require(abs(weights @ (np.cos(u) * amp**2) - lam) < 2e-13)
    print("Six sphere kernel checks passed")


def geometry():
    count = 0
    for eps in (0.249999, 0.1, 0.001, 1e-7):
        for a in np.linspace(-math.asin(1 / 3), math.asin(1 / 3), 26):
            for b in (-1, 1):
                for t in (-1, 1):
                    for h in (-eps / 50, eps / 50):
                        r = b * (1 + t * eps / 50)
                        X = r * math.cos(a)
                        Y = r * math.sin(a) - math.sqrt(21) * h / 2
                        Z = 5 * h / 2
                        polys = (X**2 + 1 - Y**2 + Z**2 - eps**2) ** 2 - 4 * X**2 * (
                            1 - Y**2
                        )
                        distances = sorted(
                            math.hypot(X + s * math.sqrt(1 - Y**2), Z) for s in (-1, 1)
                        )
                        require(distances[0] < eps < distances[1])
                        if eps > 0.0001:
                            require(polys < 0)
                        count += 1
    print("Points in the two-sided region", count)


if __name__ == "__main__":
    candidates()
    symbolic()
    kernels()
    geometry()
