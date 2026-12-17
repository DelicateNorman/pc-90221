"""Adversarial checks and a separate high-precision evaluation via KL divergence."""

import csv
from decimal import Decimal as D, getcontext
from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory
import check, barrier


def reject(fn, error):
    try:
        fn()
    except error:
        return
    raise AssertionError("invalid data unexpectedly passed")


def divergence(p, r):
    return sum(a * (a / b).ln() for a, b in zip(p, r))


def bits(u):
    return [1 - u, u]


def joint(u, v):
    return [a * b for a in bits(u) for b in bits(v)]


def H(u):
    return -sum(a * a.ln() for a in bits(u))


def independent(rows):
    getcontext().prec = 48
    q = D(2) ** (-D("0.3899"))
    f = q * D(1339) ** (D(1) / 28)
    base = D(0)
    walkers = []
    for row in rows:
        w, *data = [D(z) / 10**30 for z in row]
        A = data[:4]
        B = data[4:8]
        C = data[8:]
        u = A[2] + A[3]
        v = (4 * (A[1] + A[3]) + B[1] + B[2] + 2 * B[3]) / 6
        z = sum(j * c for j, c in enumerate(C)) / 7
        R = [comb(7, j) * z**j * (1 - z) ** (7 - j) for j in range(8)]
        cost = (
            4 * divergence(A, joint(u, v))
            + divergence(B, joint(v, v))
            + D(".6") * divergence(C, R)
        )
        hits = 4 * (1 - A[0] - A[3]) + 1 - B[0] - B[3] + D(".6") * C[1] + D(".4") * u
        base += w * ((2 * H(u) + 3 * H(v)) / 5 - cost + hits * q.ln())
        x = (2 * u + 3 * v) / 5
        walkers.append([w, x, 1 - x])
    low = base
    for k in range(1, 4001):
        val = base
        for line in walkers:
            w, s, t = line
            val += 8 * w * (1 - k * s + f * k * s).ln()
            line[1] *= t
        low = min(low, val)
    print("Decimal KL minimum", low)
    assert (
        D("0.0001549895641411833675377266913037")
        < low
        < D("0.0001549895641411833675377266913039")
    )


def run():
    path = Path(__file__).with_name("profiles.csv")
    with open(path) as f:
        head, *rows = list(csv.reader(f))
    independent(rows)
    reject(lambda: check.check(112, 3898), ArithmeticError)
    old = check.TABLE
    try:
        check.TABLE = {"A": [], "B": [], "all": sum(old.values(), [])}
        reject(lambda: check.check(112), ArithmeticError)
    finally:
        check.TABLE = old
    with TemporaryDirectory() as d:
        p = Path(d) / "bad.csv"
        for i, j in [(1, 2), (5, 8), (9, 10)]:
            data = rows[0].copy()
            data[i] = str(int(data[i]) - 1)
            data[j] = str(int(data[j]) + 1)
            with open(p, "w") as out:
                csv.writer(out).writerows([head, data, *rows[1:]])
            reject(lambda: barrier.check(p), AssertionError)
    print("rejected rate .3898, uniform replacement and three broken type constraints")


if __name__ == "__main__":
    run()
