"""Independent ordered triangle as four local jet operators on an exterior algebra.

Only the coefficients of the indicated LLC coupling monomials enter the test.
No graph code or field algebra from the repository is imported.
"""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb, factorial

if not __debug__:
    raise ValueError("Assertions must be enabled")


def jets(field, bound):
    for d in range(bound + 1):
        for j in range(d + 1):
            yield field + "1" * (d - j) + "2" * j


ODD = tuple(tag for f in ("c", "bp", "bm") for tag in jets(f, 6))
BITS = {tag: 1 << j for j, tag in enumerate(ODD)}


def split(tag):
    field = tag.rstrip("12")
    return field, tag[len(field) :]


def odd_letters(mask):
    while mask:
        bit = mask & -mask
        yield ODD[bit.bit_length() - 1]
        mask -= bit


class Poly(dict):
    """Sorted even letters and a bitmask in the canonical exterior basis."""

    def add(self, key, c):
        value = self.get(key, 0) + c
        if value:
            self[key] = value
        else:
            self.pop(key, None)

    def __add__(self, right):
        if right == 0:
            return self
        result = Poly(self)
        for key, c in right.items():
            result.add(key, c)
        return result

    __radd__ = __add__

    def __neg__(self):
        return -1 * self

    def __sub__(self, right):
        return self + (-right)

    def __mul__(self, right):
        if isinstance(right, (int, Fraction)):
            return Poly({key: right * c for key, c in self.items() if right * c})
        result = Poly()
        for (l, mask), a in self.items():
            for (r, other), b in right.items():
                if mask & other:
                    continue
                s = sum(
                    (mask >> BITS[tag].bit_length()).bit_count()
                    for tag in odd_letters(other)
                )
                result.add((tuple(sorted(l + r)), mask | other), a * b * (-1) ** s)
        return result

    __rmul__ = __mul__

    def letters(self):
        return sorted({f for even, mask in self for f in (*even, *odd_letters(mask))})

    def left(self, tag):
        result = Poly()
        bit = BITS.get(tag, 0)
        for (even, mask), value in self.items():
            if bit & mask:
                sign = (-1) ** ((bit - 1) & mask).bit_count()
                result.add((even, mask - bit), sign * value)
            elif not bit and tag in even:
                j = even.index(tag)
                result.add((even[:j] + even[j + 1 :], mask), even.count(tag) * value)
        return result

    def shift(self, ds):
        result = self
        for d in ds:
            result = sum(
                (atom(tag + d) * result.left(tag) for tag in result.letters()), Poly()
            )
        return result

    def coefficient(self, ref):
        ((key, norm),) = ref.items()
        return Fraction(self.get(key, 0), norm)

    def __str__(self):
        return (
            " ".join(
                ("+" if c > 0 else "")
                + str(c)
                + "*"
                + ".".join(even + tuple(odd_letters(mask)))
                for (even, mask), c in sorted(self.items())
            )
            or "0"
        )


@cache
def atom(tag):
    field, ds = split(tag)
    tag = field + "".join(sorted(ds))
    if field in ("b", "gp", "gm"):
        return Poly({((tag,), 0): 1})
    return Poly({((), BITS[tag]): 1})


gp, gm, bp, bm, c, b = map(atom, ("gp", "gm", "bp", "bm", "c", "b"))
pairs = ((1, "gp", "bp"), (-1, "gm", "bm"))
tree = {"b": gm * bm - gp * bp, "c": Poly()}
for charge, scalar, fermion in pairs:
    tree[scalar] = -charge * c * atom(scalar)
    tree[fermion] = charge * c * atom(fermion)


@cache
def classical_image(tag):
    field, ds = split(tag)
    return tree[field].shift(ds)


def q0(f):
    return sum((classical_image(tag) * f.left(tag) for tag in f.letters()), Poly())


def area(f, g):
    return f.shift("1") * g.shift("2") - f.shift("2") * g.shift("1")


def distribution(ds):
    """Spoke derivative positions sent to the sum of endpoint waves or their own wave."""
    for i in range(ds.count("1") + 1):
        for j in range(ds.count("2") + 1):
            common = "1" * i + "2" * j
            local = "1" * (ds.count("1") - i) + "2" * (ds.count("2") - j)
            yield common, local, comb(ds.count("1"), i) * comb(ds.count("2"), j)


@cache
def barycentric(first, second, left, right):
    out = Poly()
    for (p, a, x), (q, d, y) in product(distribution(left), distribution(right)):
        factor = Fraction(
            2 * x * y * factorial(len(p)) * factorial(len(q)) * factorial(len(a + d)),
            factorial(len(left + right) + 2),
        )
        pair = area(atom(first + a), atom(second + d))
        out += factor * pair.shift(p + q)
    return out


def q1(f):
    """Coefficient of (ig)^2/(64 pi^2) in Q_1."""
    output = Poly()
    tags = f.letters()
    for _, scalar, fermion in pairs:
        for i, j in product(tags, repeat=2):
            a, left = split(i)
            d, right = split(j)
            if a not in ("b", fermion) or d not in ("b", scalar):
                continue
            rest = f.left(j).left(i)
            if not rest:
                continue
            first, sign = (scalar, 1) if a == "b" else ("c", -1)
            second = fermion if d == "b" else "c"
            output += sign * barycentric(first, second, left, right) * rest
    return output


def product1(A, B):
    """Coefficient of ig/(64 pi^2) in the one-loop matter product."""
    return sum(
        (
            -charge * area(c, A.left(scalar)) * B.left(fermion)
            for charge, scalar, fermion in pairs
        ),
        Poly(),
    )


def orientation(left_b, right_b, reverse):
    """Odd contraction sequence for a single triangle, with a test beta at the root when needed."""
    i, j = ("2", "1") if reverse else ("1", "2")
    letters = ["c1", "B1", "c2", "B2"] + ([] if left_b else ["F"])
    spokes = {
        i: ("c" + i, 1) if left_b else ("F", -1),
        j: ("c" + j, 1) if right_b else ("B" + j, -1),
    }
    value = 1
    for tag, sign in (spokes["2"], spokes["1"], ("B" + i, -1)):
        value *= sign * (-1) ** letters.index(tag)
        letters.remove(tag)
    if reverse:
        value *= -1 if len(letters) == 1 else 1
    return value


def neutral(bound):
    table = {((), 0): (0, 0)}
    for species, cost, charge in (
        ("c", 0, 0),
        ("gp", 1, 1),
        ("gm", 1, -1),
        ("bp", 1, -1),
        ("bm", 1, 1),
        ("b", 2, 0),
    ):
        for tag in jets(species, bound - cost):
            weight = cost + len(split(tag)[1])
            if not weight:
                continue
            for key, (w, q) in list(table.items()):
                mon = Poly({key: 1})
                for k in range(1, (bound - w) // weight + 1):
                    mon *= atom(tag)
                    if not mon:
                        break
                    new = next(iter(mon))
                    assert new not in table
                    table[new] = (w + k * weight, q + k * charge)
    for key, (w, q) in table.items():
        if q == 0:
            yield w, Poly({key: 1})


def replay():
    for left, right in product((False, True), repeat=2):
        pair = [orientation(left, right, d) for d in (False, True)]
        assert pair == ([-1, -1] if left else [1, 1])
        print(
            "triangle",
            ("b" if left else "beta"),
            ("b" if right else "gamma"),
            "both Wick signs",
            pair,
        )
    A = gp * gm
    B = bp * bm
    top = A * B
    source = b * area(c, c)
    assert not any(f(t) for t in (A, B) for f in (q0, q1))
    first = product1(A, B)
    assert first == -area(c, gp) * bp - area(c, gm) * bm
    assert not (q0(first) + q1(top))
    assert not q1(first)
    print("product at one loop", first)
    for _, scalar, fermion in pairs:
        seed = b * atom(scalar) * atom(fermion)
        assert q0(seed) == -top
        loop = q1(seed)
        assert loop == -source - area(c, atom(scalar) * atom(fermion))
        representative = first + loop
        assert not q0(representative) and not q1(representative)
        assert representative.coefficient(source) == -1
        print("Q1", seed, "=", loop)
    counts = Counter()
    hits = 0
    for w, mon in neutral(4):
        counts[w] += 1
        classical = q0(mon)
        loop = q1(mon)
        assert not classical.left("c") and not loop.left("c")
        assert not classical.coefficient(source) and not loop.coefficient(top)
        assert loop.coefficient(source) == classical.coefficient(top)
        assert not q0(classical) and not (q1(classical) + q0(loop)) and not q1(loop)
        if classical.coefficient(top):
            assert mon in (b * gp * bp, b * gm * bm)
            hits += 1
    assert hits == 2
    print(
        "neutral columns by weight",
        sorted(counts.items()),
        "total",
        counts.total(),
        "joint nonzero detector columns",
        hits,
    )
    X0 = b * A * gm * bm
    X1parts = [
        -2 * b * gp * area(gm, c),
        4 * gp * area(gp, gm) * bp,
        2 * gm * area(gp, gm) * bm,
        -gm * gm * area(gp, bm),
        -2 * A * area(gm, bm),
    ]
    X1 = sum(X1parts)
    second = (
        atom("gp11") * atom("gm2") * atom("c2")
        - atom("gp12") * (atom("gm2") * atom("c1") + atom("gm1") * atom("c2"))
        + atom("gp22") * atom("gm1") * atom("c1")
    )
    assert -q0(X0) == A * A * B
    assert q0(X1) - q1(X0) == product1(A * A, B)
    # Split the six independent components according to which scalar is undifferentiated.
    target = q0(second)
    p = Poly({key: v for key, v in target.items() if "gp" in key[0]})
    q = Poly(
        {
            (
                tuple(
                    sorted(
                        "gp" + tag[2:] if tag.startswith("gm") else "gm" + tag[2:]
                        for tag in even
                    )
                ),
                mask,
            ): v
            for (even, mask), v in p.items()
        }
    )
    r = area(gm, gp) * atom("c1") * atom("c2")
    assert len(p) == len(q) == 4 and len(r) == 2
    assert target == p + 3 * r
    assert not set(p) & set(q) and not set(p) & set(r) and not set(q) & set(r)
    components = ((Fraction(-4, 3), 0, 2), (4, 0, 8), (0, -2, 4), (0, 2, 0), (2, 0, 0))
    print("columns grouped by undifferentiated gp, gm and neither")
    for i, (term, (u, v, w)) in enumerate(
        zip(X1parts, components, strict=True), start=1
    ):
        assert q1(term) == u * p + v * q + w * r
        print("Q1 X1 term", i, "=", u, v, w)
    coefficient = Fraction(sum(row[2] for row in components), 3)
    assert q1(X1) == coefficient * target
    assert coefficient == Fraction(14, 3)
    assert not q1(second)
    print("tree image of unscaled X2", target)
    print("forced X2 coefficient", -coefficient)
    print("primitive holds at tree, one and two loops")


if __name__ == "__main__":
    replay()
