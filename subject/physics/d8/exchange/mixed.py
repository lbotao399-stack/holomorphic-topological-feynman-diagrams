"""Explicit primary mixed contact terms, and polynomial primitives in matrix jets."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations, product
from math import factorial

from current import AXES, TOP, current, multiply, sign, trace_product

# Digits are first derivatives. A through P encode symmetric second derivatives.
PAIRS = {
    ij: chr(65 + 4 * (int(ij[0]) - 1) + int(ij[1]) - 1)
    for ij in map("".join, product(AXES, repeat=2))
    if ij[0] <= ij[1]
}
EXPAND = {v: k for k, v in PAIRS.items()}
BASES = ["".join(w) for i in range(5) for w in combinations(AXES, i)]


def add(out, words, coeff):
    name, parity = trace_product(words)
    out[name] += coeff * parity
    if not out[name]:
        del out[name]


@cache
def alt(labels):
    return tuple(
        ("".join(p), Q(sign(p), factorial(len(p)))) for p in permutations(labels)
    )


def boundary(expr, k):
    """CE differential. The prefix of external coefficients has parity k."""
    out = defaultdict(Q)
    for words, v in expr.items():
        left = k
        for j, w in enumerate(words):
            for t, letter in enumerate(w):
                if letter in EXPAND:
                    z = EXPAND[letter]
                    for pair in (z, z[::-1]):
                        h = w[:t] + pair + w[t + 1 :]
                        add(
                            out,
                            words[:j] + (h,) + words[j + 1 :],
                            (-1) ** (1 + left + t) * v,
                        )
            left += len(w)
    return dict(out)


def primitive(expr, k):
    """Lift by sorting inside each trace, retaining second jets with all signs."""
    out = defaultdict(Q)
    residual = defaultdict(Q)
    for words, coeff in expr.items():
        x = list(words)
        left = k
        for j, w in enumerate(x):
            while True:
                t = next((i for i in range(len(w) - 1) if w[i] >= w[i + 1]), None)
                if t is None:
                    break
                a, b = w[t : t + 2]
                y = w[:t] + PAIRS[b + a] + w[t + 2 :]
                add(
                    out,
                    tuple(x[:j] + [y] + x[j + 1 :]),
                    coeff * (-1) ** (1 + left + t) / (2 if a == b else 1),
                )
                if a == b:
                    coeff = Q(0)
                    break
                w = w[:t] + b + a + w[t + 2 :]
                x[j] = w
                coeff = -coeff
            if not coeff:
                break
            left += len(w)
        if coeff:
            add(residual, tuple(x), coeff)
    assert not residual, residual
    assert boundary(out, k) == expr
    return dict(out)


def extract(I, expr, coeff, out):
    """Insert the external monomial with odd coefficients on the left."""
    for (words, eta), v in expr.items():
        order = tuple(I) + eta
        if tuple(sorted(order)) == TOP:
            add(
                out,
                words,
                coeff * sign(order) * v * (-1) ** (len(I) * sum(map(len, words))),
            )


@cache
def phi(r):
    return current(r)


def two(I, J):
    """After division by d_i d_j. Difference of open magnitude and closed term."""
    k = len(I) + len(J)
    c = Q((-1) ** (len(I) * len(J)))
    out = defaultdict(Q)
    for (u, s), (v, t) in product(alt(I), alt(J)):
        add(out, (u + v,), c * s * t)
    if k <= 4:
        extract(I + J, phi(k), -c, out)
    return dict(out)


# For a single closed input the coefficient stripped is q d_4 d_k / 2.
# The four linear terms are 2n_L, a unit jump per colour, sigma_1, sigma_2.
def gradient(which):
    if which == "left":
        return [(4, None, 1)]
    if which == "rank":
        return [(4, 0, 1)]
    if which == "sigma1":
        return [(3, 1, -4), (0, 4, -1)]
    assert which == "sigma2"
    return [(2, 2, 6), (1, 3, 4)]


def change(r, which):
    # The coefficient of the two endpoint shifts after antisymmetrizing.
    if which == "sigma1":
        return int(r == 1) - int(r == 4)
    if which == "sigma2":
        return int(r == 2) - int(r == 3)
    return 0


@cache
def pair(r, s):
    return multiply(phi(r), phi(s))


def one(I, which):
    open_part, closed = defaultdict(Q), defaultdict(Q)
    for (u, v), p, (r, s, w) in product(alt(I), permutations(AXES), gradient(which)):
        # Symmetric polarization of the matrix gradient followed by the volume.
        # Put the trace of the spectator word last.
        a = (u + "".join(p[:r]),)
        b = ("".join(p[r:]),) if s is not None else ()
        add(open_part, a + b, v * w * Q(sign(p), 24))
    k = len(I)
    for r in range(5):
        s = 4 + k - r
        if 0 <= s <= 4:
            weight = Q(change(r, which) + change(s, which), 2)
            extract(I, pair(r, s), weight, closed)
    if not k and which in ("rank", "left"):
        # n_R + n_L = 2 n_L + tr(1)
        for (words, eta), v in phi(4).items():
            assert not eta
            add(closed, words + (("",) if which == "rank" else ()), v)
    diff = defaultdict(Q, open_part)
    for words, v in closed.items():
        add(diff, words, -v)
    return dict(diff), dict(open_part), dict(closed)


def matrix_probe():
    # Four elementary matrix units on opposite momentum pairs in directions 1,2.
    fields = ((1, 2, "1", 1), (2, 1, "1", -1), (1, 2, "2", 1), (2, 1, "2", -1))
    value = Q(0)
    for (w,), coeff in two("12", "12").items():
        for perm in permutations(range(4)):
            placed = [fields[i] for i in perm]
            if "".join(x[2] for x in placed) != w:
                continue
            if any(
                a[1] != b[0]
                for a, b in zip(placed, placed[1:] + placed[:1], strict=True)
            ):
                continue
            v = coeff * sign(perm)
            for a in placed:
                v *= a[3]
            value += v
    assert value == 1
    print("rank-two opposite matrix-unit waves", value)


def checks():
    total = Counter()
    for I, J in product(BASES, repeat=2):
        result = two(I, J)
        p = primitive(result, len(I) + len(J))
        total["two inputs"] += 1
        total["two nonzero"] += bool(result)
        total["two residual words"] += len(result)
        total["two primitive words"] += len(p)
    print("ordered two-input tests", dict(total))
    print("bivector 12 twice", two("12", "12"))
    print("one primitive", primitive(two("12", "12"), 4))
    matrix_probe()
    for k in range(5):
        cols = []
        for which in ("left", "rank", "sigma1", "sigma2"):
            row = Counter()
            for I in BASES:
                if len(I) == k:
                    diff, opening, closed = one(I, which)
                    sol = primitive(diff, k)
                    row.update(
                        [0] * len(opening)
                        + [1] * len(closed)
                        + [2] * len(diff)
                        + [3] * len(sol)
                    )
            cols.append(tuple(row[i] for i in range(4)))
        print("one input of degree", k, "open, closed, difference, primitive", cols)
    for I in BASES:
        xi = two("", I)
        assert not xi


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    checks()
