"""Gauge-neutral jets of massless one-flavour SQED. Exact ordered LLC edges.

G = i*g stripped from each interaction.  Multiply the order-n differential
by G^(n+1)/(64*pi^2)^n and the order-n product by G^n/(64*pi^2)^n.
The calculation uses the order-one scalar from triangle.py.
"""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, factorial

# x,y = gamma_+,gamma_- ; u,v = beta^+,beta^-.
fields = "bxyuvc"
odd = set("uvc")
ch = dict(zip(fields, (0, 1, -1, -1, 1, 0), strict=True))
weight = dict(zip(fields, (2, 1, 1, 1, 1, 0), strict=True))


def jet(f, p=0, q=0):
    return (fields.index(f), p, q)


def name(x):
    return fields[x[0]]


def parity(x):
    return name(x) in odd


def word(s):
    return tuple(sorted(jet(f) for f in s))


def append(poly, mon, coefficient):
    if not coefficient:
        return
    fermions = [x for x in mon if parity(x)]
    if len(set(fermions)) != len(fermions):
        return
    inversions = sum(x > y for i, x in enumerate(fermions) for y in fermions[i + 1 :])
    key = tuple(sorted(mon))
    value = poly.get(key, 0) + coefficient * (-1) ** inversions
    if value:
        poly[key] = value
    elif key in poly:
        del poly[key]


def lin(*terms):
    result = {}
    for scale, f in terms:
        for mon, val in f.items():
            append(result, mon, scale * val)
    return result


def act(d, f):
    return lin(*((val, d(mon)) for mon, val in f.items()))


def show(f):
    return (
        " ".join(
            ("+" if val > 0 else "")
            + str(val)
            + "*"
            + "".join(name(x) + x[1] * "1" + x[2] * "2" for x in mon)
            for mon, val in sorted(f.items())
        )
        or "0"
    )


def diff(mon, direction):
    for i, (j, p, q) in enumerate(mon):
        yield (
            mon[:i]
            + ((j, p + int(direction == 0), q + int(direction == 1)),)
            + mon[i + 1 :]
        )


def classical(mon):
    result = {}
    pairs = {
        "x": [(-1, "cx")],
        "y": [(1, "cy")],
        "u": [(1, "cu")],
        "v": [(-1, "cv")],
        "b": [(-1, "xu"), (1, "yv")],
        "c": [],
    }
    sign = 1
    for i, x in enumerate(mon):
        p, q = x[1:]
        for s, pair in pairs[name(x)]:
            for a, b in product(range(p + 1), range(q + 1)):
                append(
                    result,
                    mon[:i]
                    + (jet(pair[0], a, b), jet(pair[1], p - a, q - b))
                    + mon[i + 1 :],
                    sign * s * comb(p, a) * comb(q, b),
                )
        if parity(x):
            sign = -sign
    return result


def contract(vertices, edges, coefficient, spokes=()):
    # Left derivatives, rightmost edge first. All orientations of every
    # physical pairing are selected before evaluating the currents.
    if not edges:
        yield vertices, coefficient, dict(spokes)
        return
    a, b = edges[-1]
    for i, x in enumerate(vertices[a]):
        for j, y in enumerate(vertices[b]):
            if name(x) + name(y) not in ("bc", "cb", "xu", "ux", "yv", "vy"):
                continue
            sign = 1 if name(x) in "bc" else -1
            changed = list(vertices)
            for index, k, letter in ((b, j, y), (a, i, x)):
                if parity(letter):
                    crossings = sum(
                        parity(z) for block in changed[:index] for z in block
                    ) + sum(parity(z) for z in changed[index][:k])
                    sign *= (-1) ** crossings
                block = changed[index]
                changed[index] = block[:k] + block[k + 1 :]
            jets = spokes + (((a, b), y[1:]),) if any(y[1:]) else spokes
            assert x[1:] == (0, 0)
            yield from contract(tuple(changed), edges[:-1], sign * coefficient, jets)


def interactions(n):
    for choices in product((0, 1), repeat=n):
        yield (
            tuple(tuple(jet(f) for f in ("cyv" if i else "cxu")) for i in choices),
            (-1) ** (n + sum(choices)),
        )


@lru_cache(None)
def moments(spoke1, spoke2):
    # 2*integral_Delta^2 r1^a r2^b. For a jet at the head of e=13 or 23,
    # the multiplier in physical derivative units is y_e.
    terms = {(0, 0, ()): F(1)}
    for edge, powers in enumerate((spoke1, spoke2)):
        for direction, n in enumerate(powers):
            for _ in range(n):
                nxt = defaultdict(F)
                for (a, b, ds), c in terms.items():
                    for u, v, slot, s in (
                        (0, 0, edge, 1),
                        (1, 0, 0, 2 * edge - 1),
                        (0, 1, 1, 1 - 2 * edge),
                    ):
                        nxt[(a + u, b + v, ds + ((slot, direction),))] += s * c
                terms = nxt
    out = defaultdict(F)
    for (a, b, ds), c in terms.items():
        out[tuple(sorted(ds))] += (
            2 * c * F(factorial(a) * factorial(b), factorial(a + b + 2))
        )
    return tuple(out.items())


def translate(blocks, ds):
    if not ds:
        yield sum(blocks, ())
        return
    slot, axis = ds[0]
    for part in diff(blocks[slot], axis):
        yield from translate(blocks[:slot] + (part,) + blocks[slot + 1 :], ds[1:])


def triangle(mon, A=None):
    result = {}
    for terms, sign in interactions(2 if A is None else 1):
        if A is None:
            vertices = terms + (mon,)
            edges = ((0, 1), (0, 2), (1, 2))
            sign *= F(-1, 2)
        else:
            assert not any(parity(x) or any(x[1:]) for x in A)
            vertices = terms + (A, mon)
            edges = ((0, 1), (0, 2))
            sign *= -1
        for blocks, c, powers in contract(vertices, edges, sign):
            for ds, m in moments(
                powers.get((0, 2), (0, 0)), powers.get((1, 2), (0, 0))
            ):
                for a in (0, 1):
                    for key in translate(blocks, ((0, a), (1, 1 - a)) + ds):
                        append(result, key, (-1) ** a * c * m)
    return result


def fan2(mon):
    # Bare two-loop coefficient. The 3 labelled paths cancel 3!
    # down to reversal 1/2. I_fan2 = det^2/24. In (64 pi^2)^-2
    # units this is 1/12 after the reversal divisor.
    assert not any(any(x[1:]) for x in mon)
    result = {}
    for terms, sign in interactions(3):
        for blocks, c, powers in contract(
            terms + (mon,), ((0, 1), (0, 3), (1, 2), (1, 3), (2, 3)), sign
        ):
            assert not powers
            for a, b in product(range(2), repeat=2):
                for key in translate(blocks, ((0, a), (2, 1 - a), (0, b), (2, 1 - b))):
                    append(result, key, (-1) ** (a + b) * c * F(1, 12))
    return result


def star2(A, B):
    # Two singleton trees. The two factors are p /\ (q + 2a)
    # and q /\ (p + 2a). Here a acts on the remainder of A.
    result = {}
    for terms, sign in interactions(2):
        for blocks, c, powers in contract(
            terms + (A, B), ((0, 2), (0, 3), (1, 2), (1, 3)), sign
        ):
            assert not powers
            for a, b, x, y in product(range(2), repeat=4):
                ds = ((0, a), (1 + x, 1 - a), (1, b), (2 * y, 1 - b))
                for key in translate(blocks, ds):
                    append(result, key, (-1) ** (a + b) * 2 ** (x + y) * c * F(1, 12))
    return result


def sectors(max_weight):
    # Neutral, strictly positive ghost jets only. No integration by parts.
    slots = sorted(
        jet(f, p, q)
        for f in fields
        for p in range(max_weight + 1)
        for q in range(max_weight + 1)
        if 0 < weight[f] + p + q <= max_weight
    )

    def build(start, remain, charge, mon):
        if not charge:
            yield mon
        if not remain:
            return
        for i in range(start, len(slots)):
            x = slots[i]
            cost = weight[name(x)] + x[1] + x[2]
            if cost <= remain:
                yield from build(
                    i + int(parity(x)), remain - cost, charge + ch[name(x)], mon + (x,)
                )

    return build(0, max_weight, 0, ())


def verify():
    M = word("xy")
    B = word("uv")
    top = word("xyuv")
    cpair = (jet("c", 1, 0), jet("c", 0, 1))
    signal = {}
    append(signal, (jet("b"),) + cpair, 2)
    channel = next(iter(signal))
    assert all(not d(m) for d in [classical, triangle, fan2] for m in (M, B))
    assert not star2(M, B)
    correction = triangle(B, M)
    print("M star B, first order", show(correction))
    for letter in ("xu", "yv"):
        seed = word("b" + letter)
        assert classical(seed) == {top: -1}
        assert not fan2(seed)
        print("Q1 b" + letter, show(triangle(seed)))
        psi = lin((1, correction), (1, triangle(seed)))
        assert psi[channel] == -signal[channel]
        assert not act(classical, psi)
        assert not act(triangle, psi)
        print("completed product", show(psi))
    assert lin((1, triangle(top)), (1, act(classical, correction))) == {}
    assert lin((1, fan2(top)), (1, act(triangle, correction))) == {}
    # Joint adjoint check against every incoming primitive.
    count = 0
    for m in sectors(4):
        d0 = classical(m)
        d1 = triangle(m)
        assert not any(jet("c") in x for x in [*d0, *d1])
        assert not d0.get(channel) and not d1.get(top)
        assert d1.get(channel, 0) == signal[channel] * d0.get(top, 0)
        assert not act(classical, d0)
        assert not lin((1, act(classical, d1)), (1, act(triangle, d0)))
        if not any(any(x[1:]) for x in m):
            assert not fan2(m)
            assert not act(triangle, d1)
        count += 1
    print("Full neutral weight <=4", count, "columns. Detector kills every boundary.")
    print("One-loop ratio to b d_alpha c d^alpha c = -1 in stripped units")


def invariant(s, pairs):
    # Each ordered pair puts an epsilon contraction on two distinct slots.
    d = {}
    for signs in product((0, 1), repeat=len(pairs)):
        ds = sum(
            (((i, b), (j, 1 - b)) for (i, j), b in zip(pairs, signs, strict=True)), ()
        )
        for z in translate(tuple((jet(f),) for f in s), ds):
            append(d, z, (-1) ** sum(signs))
    return d


def verify_square():
    A = word("xxyy")
    B = word("uv")
    X = word("bxyyv")
    Y = lin(
        (-2, invariant("bxyc", [(2, 3)])),
        (4, invariant("xxyu", [(0, 2)])),
        (2, invariant("xyyv", [(0, 1)])),
        (-1, invariant("xyyv", [(0, 3)])),
        (-2, invariant("xyyv", [(1, 3)])),
    )
    Z = lin((F(-14, 3), invariant("xyc", [(0, 1), (0, 2)])))
    assert classical(X) == {A + B: -1}
    assert not star2(A, B) and not fan2(X)
    assert lin((1, triangle(B, A)), (1, triangle(X)), (-1, act(classical, Y))) == {}
    assert not act(triangle, Z)
    assert all(sum(name(letter) in "buv" for letter in mon) <= 1 for mon in Y)
    assert all(all(name(letter) not in "buv" for letter in mon) for mon in Z)
    assert act(triangle, Y) and not lin((1, act(triangle, Y)), (1, act(classical, Z)))
    print(
        "M^2 star B: tree, first order, second order and all antifield cutoffs passed"
    )
    print("Q1 Y = -Q0 Z", show(act(triangle, Y)))
    # Additional two-loop tests with nonzero momentum on the first insertion.
    for r in range(1, 7):
        assert not star2(word("xy" * r), B)
    print("Double contact, M through M^6: zero for a single abelian ghost.")


if __name__ == "__main__":
    verify()
    verify_square()
