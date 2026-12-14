"""One integral-power rim edge on the unaligned prism. All input indices doubled."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import factorial
import json
from ibp import audit, check


def norm(r):
    check(r)
    d, a, f, c, b, ab, unused, x, y, z, *_, m = r
    assert ab == unused == 0 and min(x, y, z, m, d, a, f, c) > 0 and x + y + z + m == 26
    # Reflect the 2X,AX pair. The rim order is 1,A,X,B and the hub is 2.
    t = x + y - 13
    bet = (a, 13 - x, 13 - m, f)
    gam = (d, c + t, 13 - y, b)
    C = [sum(26 - 2 * gam[i] - bet[i - 1] - bet[i] for i in range(j + 1)) for j in range(4)]
    assert C[-1] == 0
    D = [(11 - v) // 2 for v in bet[:3]]
    h = 13 - f
    # For a Mellin variable z the poles lie at (r+D_3)/2.
    poles = []
    for sgn in (1, -1):
        P = []
        for i, k in enumerate(D):
            z, rem = divmod(f - bet[i] + sgn * C[i], 2)
            assert not rem and k >= 0
            P.extend(z - 2 * j for j in range(k + 1))
        assert max(Counter(P).values()) <= 2
        poles.append(tuple(sorted(P)))
    assert 13 - h > sum(max(0, max(p)) for p in poles)
    return bet, gam, h, poles


letter = dict(x=(0, 0), s=(-1, 0), c=(0, -1), t=(1, -1), l=(-1, 1))
basic = {v: k for k, v in letter.items()}


def tidy(d):
    return tuple((k, v) for k, v in d.items() if v)


def add(d, v, s):
    if s:
        for k, c in v:
            d[k] += c * s


@cache
def trig(p, q):
    """A rational primitive and simple letters for sin^p cos^q."""
    if (p, q) in basic:
        return (), ((basic[p, q], 1),)
    if (p, q) == (-1, -1):
        return (), (("l", 1), ("t", 1))
    if (p, q) == (1, 1):
        return (((2, 0), F(1, 2)),), ()
    if (p, q) == (0, 1):
        return (((1, 0), 1),), ()
    if (p, q) == (1, 0):
        return (((0, 1), -1),), ()
    if p <= -2:
        x, y = p + 1, q + 1
        coeff = F(1, p + 1)
        tail = F(p + q + 2, p + 1)
        g, h = trig(p + 2, q)
    elif q <= -2:
        x, y = p + 1, q + 1
        coeff = -F(1, q + 1)
        tail = F(p + q + 2, q + 1)
        g, h = trig(p, q + 2)
    elif p >= 2:
        x, y = p - 1, q + 1
        coeff = -F(1, p + q)
        tail = F(p - 1, p + q)
        g, h = trig(p - 2, q)
    elif q >= 2:
        x, y = p + 1, q - 1
        coeff = F(1, p + q)
        tail = F(q - 1, p + q)
        g, h = trig(p, q - 2)
    else:
        raise RuntimeError((p, q))
    return (((x, y), coeff),) + tuple((k, c * tail) for k, c in g if tail), tuple(
        (k, c * tail) for k, c in h if tail
    )


@cache
def beta(h, r, m):
    """Incomplete beta expansion in rational trigonometric functions and words."""
    if m == 2:
        out = Counter()
        for (p, q, w), c in beta(h, r, 1):
            if w:
                assert p == q == 0
                out[0, 0, "t" + w] += 2 * c
            else:
                g, b = trig(p + 1, q - 1)
                for (x, y), z in g:
                    out[x, y, ""] += 2 * c * z
                    if x == 0:
                        out[0, 0, ""] -= 2 * c * z
                for x, z in b:
                    out[0, 0, x] += 2 * c * z
        return tidy(out)
    g, b = trig(h - 1, r - 1)
    out = Counter()
    for (x, y), c in g:
        out[x, y, ""] += 2 * c
        if x == 0:
            out[0, 0, ""] -= 2 * c
    for k, c in b:
        out[0, 0, k] += 2 * c
    return tidy(out)


@cache
def cs(q, n):
    if n < 0 or n % 2:
        return F()
    if n == 0:
        return F(1)
    return cs(q, n - 2) * F(n - 2 - q, n)


@cache
def mac(w, n):
    if n < 0:
        return F()
    if not w:
        return int(n == 0)
    if not n:
        return F()
    a, b = letter[w[0]]
    return F(1, n) * coef(b - 1, w[1:], n - 1 - a)


@cache
def coef(q, w, n):
    if not w:
        return cs(q, n)
    return sum(cs(q, k) * mac(w, n - k) for k in range(0, n + 1, 2))


@cache
def outer(p, q, w):
    """Endpoint constant of sin^p cos^q times the smooth-at-zero word w, integrated."""
    assert q >= -1, (p, q, w)
    g, h = trig(p, q)
    out = Counter()
    for k, c in h:
        out[k + w] += c
    for (a, b), c in g:
        assert b >= 0
        if b == 0:
            out[w] += c
        out[""] -= coef(b, w, -a) * c
        if w:
            i, j = letter[w[0]]
            add(out, outer(a + i, b + j, w[1:]), -c)
    return tidy(out)


@cache
def shuffle(u, v):
    if not u or not v:
        return ((u + v, 1),)
    z = Counter()
    for k, c in shuffle(u[1:], v):
        z[u[0] + k] += c
    for k, c in shuffle(u, v[1:]):
        z[v[0] + k] += c
    return tidy(z)


@cache
def pair(h, r, i, u, j):
    val = Counter()
    for (a, b, w), x in beta(h, r, i):
        for (c, d, v), y in beta(h, u, j):
            k = 12 - h - r - u + b + d
            assert k >= 0
            for k2 in (k, k + 2):
                for word, m in shuffle(w, v):
                    add(val, outer(-23 + a + c, k2, word), 2 * m * x * y)
    return tidy(val)


@cache
def poles(P):
    out = []
    for r, k in Counter(P).items():
        a, b = F(1), F(0)
        for u in P:
            if u != r:
                t = F(2, r - u)
                a *= t
                b -= t
        out.append((r, k, a))
        if k == 2:
            out.append((r, 1, a * b))
        assert k <= 2
    return tuple(out)


@cache
def exchange(h, R, U):
    val = Counter()
    for r, i, x in poles(R):
        for u, j, y in poles(U):
            add(val, pair(h, r, i, u, j), x * y)
    return tidy(val)


@cache
def gamma2(n):
    if n % 2 == 0:
        return F(factorial(n // 2 - 1))
    return F(factorial(n - 1), 2 ** (n - 1) * factorial(n // 2))


def position(r):
    bet, gam, h, (P, Q) = norm(r)
    out = dict(exchange(h, P, Q))
    u, y, z, o = map(lambda k: F(out.get(k, 0)), ["", "xx", "tc", "lcc"])
    k = out.get("sxtc", 0)
    assert out.get("cc", 0) == -z
    assert (
        out.get("sctx", 0) == k and out.get("stcx", 0) == 2 * k and out.get("stxc", 0) == 2 * k
    )
    assert out.get("lxx", 0) == -o and 2 * out.get("xtx", 0) == o
    assert not set(out) - set(
        ["", "xx", "tc", "cc", "lcc", "lxx", "xtx", "sxtc", "sctx", "stcx", "stxc"]
    )
    fac = gamma2(13) / gamma2(h) ** 2
    for i in list(bet) + [r[j] for j in (7, 8, 9, 14)]:
        fac *= gamma2(13 - i) / gamma2(i)
    return tuple(fac * v for v in (u, y / 8 - z / 24, 21 * o / 16, -o / 8, k))


if __name__ == "__main__":
    leaves, _ = audit()
    for r in sorted(leaves["mixed"]):
        print(json.dumps([r, list(map(str, position(r)))], separators=(",", ":")))
