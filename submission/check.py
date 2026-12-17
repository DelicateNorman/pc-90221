"""Upper-envelope certificate for PC-90221, using Arb balls."""

from flint import arb, ctx

if not __debug__:
    raise RuntimeError("Run without optimization")

# Counts per 10^7 bits. Slots sampled from B, A or the full population.
TABLE = {
    "B": [(1, 1889154), (2, 815231), (5, 7539062), (20, 21463830), (55, 629663)],
    "A": [(7, 10085212), (21, 13917150), (22, 3725132)],
    "all": [
        (60, 12445000),
        (160, 4595424),
        (400, 1689947),
        (935, 676424),
        (2100, 292989),
        (4700, 131580),
        (10400, 57793),
        (23000, 27004),
        (51000, 11295),
        (110000, 7220),
    ],
}
M = 10**7
U = 9999890
a = 100
assert 2 * U + 16 <= 2 * (M - a)  # scale all counts by any integer >= 2
assert 4 * M + M + 3 * M // 5 + 2 * M // 5 - 660 == 6 * U
assert sum(n for row in TABLE.values() for k, n in row) <= 8 * U


def odds(u, v, q):
    # Only a heuristic for selecting three positive dyadic numbers.
    w = (2 * u + 5 * v) / 7
    V = W = T = 1.0
    for _ in range(10):
        z = V * u / (1 - u + V * u)
        s = W * v / (1 - v + W * v)
        l = T * w / (1 - w + T * w)
        P = 1 - (1 - q) * (z + s - 2 * z * s)
        B = 1 - (1 - q) * 2 * s * (1 - s)
        S = 1 - (1 - q) * 7 * l * (1 - l) ** 6
        du = (q - 1) * (1 - 2 * s) / P
        dv = (q - 1) * (2 * (1 - 2 * z) / P + (1 - 2 * s) / B) / 3
        dw = (q - 1) * (1 - 7 * l) * (1 - l) ** 5 / S
        V = (1 - z * du) / (1 + (1 - z) * du)
        W = (1 - s * dv) / (1 + (1 - s) * dv)
        T = (1 - l * dw) / (1 + (1 - l) * dw)
    return tuple(arb(round(t * 2**24)) / 2**24 for t in (V, W, T))


def H(x):
    return -x * x.log() - (1 - x) * (1 - x).log()


def slope(x):
    return ((1 - x) / x).log()


def cap(u, v, r, q, c):
    V, W, T = odds(float(u), float(v), float(q))
    assert V > 0 and W > 0 and T > 0
    w = (2 * u + 5 * v) / 7
    P = (1 - u) * (1 - v) + q * V * u * (1 - v) + q * W * v * (1 - u) + V * W * u * v
    R = (1 - v) ** 2 + 2 * q * W * v * (1 - v) + W**2 * v**2
    h = 1 + (T - 1) * w
    S = h**7 - 7 * (1 - q) * T * w * (1 - w) ** 6
    L = 2 * q.log() / 5 + arb(660) / M * (1 / q - 1)
    F = (
        (2 * H(u) + 3 * H(v)) / 5
        + 4 * P.log()
        + R.log()
        + 3 * S.log() / 5
        - 4 * u * V.log()
        - 6 * v * W.log()
        - 21 * w * T.log() / 5
        + L * u
    )
    D = 1 - q * (V + W) + V * W
    E = 1 - 2 * q * W + W**2
    Sw = 7 * (T - 1) * h**6 - 7 * (1 - q) * T * (1 - 7 * w) * (1 - w) ** 5
    G = (3 * Sw / S - 21 * T.log()) / 5
    du = 2 * slope(u) / 5 + 4 * (q * V - 1 + D * v) / P - 4 * V.log() + L + 2 * G / 7
    dv = (
        3 * slope(v) / 5
        + 4 * (q * W - 1 + D * u) / P
        + (2 * (q * W - 1) + 2 * E * v) / R
        - 6 * W.log()
        + 5 * G / 7
    )
    S2 = 42 * (T - 1) ** 2 * (h + abs(T - 1) * r) ** 5 + 42 * (1 - q) * T * (
        1 - w + r
    ) ** 4 * (2 - 7 * (w - r)).max(arb(0))
    err = 4 * abs(D) / P + abs(E) / R + 3 * S2 / (10 * S)
    for pool, z in [("A", u), ("B", v), ("all", (2 * u + 3 * v) / 5)]:
        deriv = arb(0)
        for k, n in TABLE[pool]:
            f = arb(n) / M
            val = 1 - c * k * z * (1 - z) ** (k - 1)
            F += f * val.log()
            deriv -= f * c * k * (1 - k * z) * (1 - z) ** (k - 2) / val
            if k >= 2 and not k * (z - r) >= 2:
                bound = (1 - z + r) ** (k - 3) * (2 - k * (z - r)).max(arb(0))
                err += f * c * k * (k - 1) * bound / (2 * val)
        if pool == "A":
            du += deriv
        elif pool == "B":
            dv += deriv
        else:
            du += 2 * deriv / 5
            dv += 3 * deriv / 5
    return F + r * (abs(du) + abs(dv)) + r * r * err, F


def check(prec=96, bnum=3899):
    ctx.prec = prec
    q = arb(2) ** (-arb(bnum) / 10000)
    c = 1 - q * arb(1339).root(28)
    assert 0 < c < 1
    eps = arb(1) / 10**11
    todo = [(0, 0, 0)]
    leaves = skips = depth = 0
    mass = 0
    while todo:
        i, j, d = todo.pop()
        depth = max(depth, d)
        if M * (2 * i + 3 * j + 5) < 5 * a * 2**d:
            mass += 4 ** (38 - d)
            skips += 1
            continue
        r = arb(1) / 2 ** (d + 1)
        u = (2 * i + 1) * r
        v = (2 * j + 1) * r
        top, mid = cap(u, v, r, q, c)
        if top < -eps:
            mass += 4 ** (38 - d)
            leaves += 1
            continue
        if (2 * u + 3 * v) * M >= 5 * a and mid >= -eps or d >= 38:
            raise ArithmeticError((i, j, d, u, v, top, mid))
        todo.extend((2 * i + di, 2 * j + dj, d + 1) for di in (0, 1) for dj in (0, 1))
    assert mass == 4**38
    print("precision", prec, "certified", leaves, "skipped", skips, "max depth", depth)


if __name__ == "__main__":
    check()
