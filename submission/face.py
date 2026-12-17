"""Independent coordinate check of Tang et al., Appendix E."""

if not __debug__:
    raise RuntimeError("Run without optimization")
import itertools


# Encode a+b*z as a+b*t at two formal evaluation points by polynomial pairs.
def mul(r, s):
    a, b = r
    c, d = s
    return a * c - b * d, a * d + b * c + b * d


def add(*terms):
    return tuple(map(sum, zip(*terms)))


def scale(a, p):
    return a * p[0], a * p[1]


def dot(r, s):
    return add(*(mul(x, y) for x, y in zip(r, s)))


one = (1, 0)
z = (0, 1)
zero = (0, 0)
bar = (1, -1)
for bits in itertools.product("ab", repeat=4):

    def w(s):
        return int(all(c == "c" or c == b for b, c in zip(bits, s)))

    def pair(s, t):
        return w(s) + w(t)

    A = w("aaaa")
    B = w("bbbb")
    C = 1
    M = [
        [
            (pair("acac", "caca"), 0),
            (-B, 2 * B - pair("abba", "baab")),
            scale(pair("bbcc", "ccbb"), bar),
        ],
        [
            (pair("aabb", "bbaa") - 2 * A, A),
            (0, -pair("bcbc", "cbcb")),
            add(scale(pair("acca", "caac"), bar), (-C, 2 * C)),
        ],
        [
            (-pair("bccb", "cbbc") + 2 * B + C, C - B),
            (A, pair("aacc", "ccaa") - 2 * A),
            scale(pair("abab", "baba"), (-1, 1)),
        ],
    ]
    T = list(zip(*M))
    n = [one, one, (-1, 0)]
    e = [(0, -1), one, bar]
    N = (-A - B, A + B - C)
    D = (A + C, -B)
    assert [dot(row, n) for row in T] == [mul(N, a) for a in n]
    assert [dot(row, e) for row in M] == [mul(D, a) for a in e]
    X, Y, L = [dot(row, [one, z, zero]) for row in T]
    a = one
    for b in bits:
        if b == "b":
            a = mul(a, z)
    assert add(X, L) == a and add(Y, L) == mul(a, z)


def paths(sub):
    m = [[2, 3, 2], [3, 2, 3], [4, 3, 2]]
    return sum(
        (m[i][j] - sub) * (m[j][k] - sub) * (m[k][l] - sub) * (m[l][i] - sub)
        for i, j, k, l in itertools.product(range(3), repeat=4)
    )


assert paths(0) - paths(2) + 81 == 3 * 1339
print("16 tensor coordinates OK, path counts", paths(0), paths(2))
