"""Rational type witness: uniform independent face slots are insufficient."""

if not __debug__:
    raise RuntimeError("Run without optimization")
import csv, math
from pathlib import Path
from flint import arb, ctx


def entropy(probs):
    return -sum(p * p.log() for p in probs)


def binent(x):
    return entropy([x, 1 - x])


def check(path=Path(__file__).with_name("profiles.csv"), prec=128):
    ctx.prec = prec
    q = arb(2) ** (-arb(3899) / 10000)
    c = 1 - q * arb(1339).root(28)
    assert 0 < c < 1
    N = 10**30
    total = arb(0)
    profiles = []
    with open(path) as fin:
        rows = csv.reader(fin)
        next(rows)
        for row in rows:
            t = list(map(int, row))
            assert len(t) == 17 and min(t) > 0
            P = t[1:5]
            R = t[5:9]
            D = t[9:]
            assert sum(P) == sum(R) == sum(D) == N
            u = P[2] + P[3]
            sixv = 4 * (P[1] + P[3]) + R[1] + R[2] + 2 * R[3]
            assert sixv % 6 == 0
            v = sixv // 6
            assert sum(j * r for j, r in enumerate(D)) == 2 * u + 5 * v
            assert (2 * u + 3 * v) * 4000 > 5 * N
            u = arb(u) / N
            v = arb(v) / N
            w = (2 * u + 5 * v) / 7
            x = (2 * u + 3 * v) / 5
            alpha = arb(t[0]) / N
            P, R, D = ([arb(z) / N for z in a] for a in (P, R, D))
            E = 4 * entropy(P) + entropy(R) - 4 * binent(u) - 6 * binent(v)
            E += (
                3
                * (
                    entropy(D)
                    + sum(D[j] * arb(math.comb(7, j)).log() for j in range(8))
                    - 7 * binent(w)
                )
                / 5
            )
            F = 2 * u / 5 + 4 * (P[1] + P[2]) + R[1] + R[2] + 3 * D[1] / 5
            L = (2 * binent(u) + 3 * binent(v)) / 5 + E + F * q.log()
            total += alpha * L
            profiles.append((alpha, x))
    worst = total
    for k in range(1, 4001):
        value = total + 8 * sum(
            alpha * (1 - c * k * x * (1 - x) ** (k - 1)).log() for alpha, x in profiles
        )
        worst = worst.min(value)
    print(
        "profiles",
        len(profiles),
        "weighted lower bound",
        worst,
        "weight sum",
        sum(t[0] for t in profiles),
    )
    assert worst > arb(1) / 10000
    assert sum(t[0] for t in profiles) < 10


if __name__ == "__main__":
    check()
