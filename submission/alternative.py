"""Second check: direct row polynomials, interval first derivatives by series."""

from flint import arb, arb_series, ctx
from check import TABLE, odds


def run():
    ctx.prec = 144
    ctx.cap = 2
    q = arb(2) ** (-arb(3899) / 10000)
    p = q * arb(1339).root(28)

    def value(u, v, U, V, X, Y, Z):
        def ht(t, mid):
            return -t * mid.log() - (1 - t) * (1 - mid).log()

        def pair(a, b):
            return (a[0] * b[0] + a[1] * b[1] + q * (a[1] * b[0] + a[0] * b[1])).log()

        a = (1 - u, X * u)
        b = (1 - v, Y * v)
        w = (2 * u + 5 * v) / 7
        e, f = 1 - w, Z * w
        hept = (
            e**7
            + q * 7 * f * e**6
            + 21 * f**2 * e**5
            + 35 * f**3 * e**4
            + 35 * f**4 * e**3
            + 21 * f**5 * e**2
            + 7 * f**6 * e
            + f**7
        )
        out = (
            (2 * ht(u, U) + 3 * ht(v, V)) / 5
            + 4 * pair(a, b)
            + pair(b, b)
            + 3 * hept.log() / 5
        )
        out -= 4 * u * X.log() + 6 * v * Y.log() + 21 * w * Z.log() / 5
        out += u * (2 * q.log() / 5 + arb(66) / 10**6 * (1 - q) / q)
        for pool, z in [("all", (2 * u + 3 * v) / 5), ("B", v), ("A", u)]:
            for k, n in TABLE[pool]:
                hit = (z * k) * (1 - z) ** (k - 1)
                out += (1 + (p - 1) * hit).log() * n / 10**7
        return out

    stack = [(1, 1, 2)]
    good = omit = 0
    while stack:
        i, j, d = stack.pop()
        if (2 * i + 3 * j + 5) * 20000 < d:
            omit += 1
            continue
        r = arb(1) / d
        U = i * r
        V = j * r
        extra = (U, V, *odds(float(U), float(V), float(q)))
        f = value(U, V, *extra)
        u = arb(U, r)
        v = arb(V, r)

        def slope(s):
            return abs(value(arb_series([u, 1]), arb_series([v, s]), *extra)[1])

        plus, minus = slope(1), slope(-1)
        if (
            plus.is_finite()
            and minus.is_finite()
            and f + r * plus.max(minus) < -arb(1) / 10**11
        ):
            good += 1
        else:
            if d >= 2**40:
                raise ArithmeticError(i, j, d, f)
            stack.extend(
                (2 * i + h, 2 * j + k, 2 * d) for h in (-1, 1) for k in (-1, 1)
            )
    print("series enclosure: certified", good, "omitted", omit)


if __name__ == "__main__":
    run()
