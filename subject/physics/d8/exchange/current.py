"""Closed insertions in four explicit holomorphic directions, before abelianization."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations, product
from math import factorial, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "roots"))
from verify_words import expand, sign, trace_product  # noqa: E402

AXES = "1234"
TOP = tuple(AXES)


def add(poly, traces, eta, coeff):
    """Put all polyvector generators on the right, then sort the two factors."""
    if len(set(eta)) != len(eta):
        return
    words, s = trace_product(traces)
    key = words, tuple(sorted(eta))
    poly[key] += sign(eta) * s * coeff
    if not poly[key]:
        del poly[key]


def multiply(a, b):
    result = defaultdict(Q)
    for ((x, u), c), ((y, v), d) in product(a.items(), b.items()):
        add(result, x + y, u + v, (-1) ** (len(u) * sum(map(len, y))) * c * d)
    return dict(result)


def current(r, vertex=False):
    """vertex=True gives J_k with k=r. Otherwise build the source of degree 4-r."""
    out = defaultdict(Q)
    for p in permutations(AXES, r):
        tail = tuple(i for i in AXES if i not in p)
        word = ("c" if vertex else "") + "".join(p)
        coeff = Q((-1) ** r * sign(p + tail), factorial(r + int(vertex)))
        add(out, (word,), tail, coeff)
    return dict(out)


def divergence(poly):
    result = defaultdict(Q)
    for (words, eta), coeff in poly.items():
        (word,) = words
        for i, axis in enumerate(eta):
            s = (-1) ** (len(word) + i)
            for j, jet in enumerate(word):
                if jet == "c":
                    letter = axis
                else:
                    a, b = sorted((int(jet), int(axis)))
                    letter = chr(65 + 4 * (a - 1) + b - 1)
                new = word[:j] + letter + word[j + 1 :]
                add(result, (new,), eta[:i] + eta[i + 1 :], s * coeff)
    return dict(result)


def top(poly):
    assert all(eta == TOP for _, eta in poly)
    return {words: c for (words, _), c in poly.items()}


def trace_factor(parts):
    masks = iter("00001111")
    return expand(tuple("".join(next(masks) for _ in range(r)) for r in parts))


def triple():
    for j in range(5):
        v = current(j, vertex=True)
        target = current(j + 1) if j < 4 else {}
        assert divergence(v) == target
        if target:
            assert not divergence(target)
        print("PV", j, "vertex words", len(v), "divergence words", len(target))
    for parts, expected in {
        (0, 4, 4): Q(1, 1152),
        (1, 3, 4): -Q(1, 144),
        (2, 2, 4): Q(1, 192),
        (2, 3, 3): -Q(1, 48),
    }.items():
        x = trace_factor(parts)
        aut = prod(factorial(parts.count(i)) for i in set(parts))
        for i, j, k in permutations(parts):
            got = top(multiply(current(i), multiply(current(j), current(k))))
            assert got == {key: c * expected * aut for key, c in x.items()}
        print("trace", parts, "ordered words", len(x), "coefficient", expected)


def pairs():
    """Polarize the quintic with an undifferentiated letter, then transgress."""
    for k in range(4):
        r = 4 - k
        poly = top(multiply(current(k, True), current(r)))
        ref = defaultdict(Q)
        for word in permutations(AXES):
            a, b = "c" + "".join(word[:k]), "".join(word[k:])
            key, s = trace_product((a, b))
            ref[key] += Q(sign(word) * s * (-1) ** k, factorial(k + 1) * factorial(r))
        assert poly == dict(ref)
        print(
            "exchange open sizes",
            k + 1,
            r,
            "direct coefficient",
            Q((-1) ** k, factorial(k + 1) * factorial(r)),
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks require assertions")
    triple()
    pairs()
