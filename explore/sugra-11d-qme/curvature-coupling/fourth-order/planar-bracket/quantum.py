"""Quantum M2 commutator from maximal-length path integrals.

Keys (n, word) represent sigma_2**n eta**(len(word) + 2*g - 1)
at h**(2*g). Ordered words use the unreordered powers len(word)-1.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations
from math import comb, factorial, perm
from pathlib import Path
from runpy import run_path

base = Path(__file__).resolve().parent
heat = run_path(str(base / "highest.py"))
add = heat["add"]


def clean(out):
    return {k: v for k, v in out.items() if v}


def rot(X, Y, op):
    p, q = X
    r, s = Y
    i = p + q
    j = r + s
    out = Counter()
    if i > j:
        add(out, op(Y, X), -1)
    elif r:
        for (n, w), c in op(X, (r - 1, s + 1)).items():
            for h, (u, v) in enumerate(w):
                if v:
                    out[n, tuple(sorted(w[:h] + w[h + 1 :] + ((u + 1, v - 1),)))] += (
                        c * Q(v, s + 1)
                    )
        if q:
            add(out, op((p + 1, q - 1), (r - 1, s + 1)), Q(-q, s + 1))
    elif q:
        for (n, w), c in op((p + 1, q - 1), Y).items():
            for h, (u, v) in enumerate(w):
                if u:
                    out[n, tuple(sorted(w[:h] + w[h + 1 :] + ((u - 1, v + 1),)))] += (
                        c * Q(u, p + 1)
                    )
    else:
        raise ValueError
    return clean(out)


@cache
def pi(X, Y):
    """Only the chamber beta integrals and quadratic rotations."""
    if sum(X) > sum(Y) or X[1] or Y[0]:
        return rot(X, Y, pi)
    d, h = sum(X), sum(Y)
    out = {}
    for r in range(1, (d + 1) // 2 + 1):
        out.update(heat["predict"](r, d, h))
    return clean(out)


def ad(op, X, terms):
    out = Counter()
    for (n, w), c in terms.items():
        for k, y in enumerate(w):
            add(out, op(X, y), c, w[:k] + w[k + 1 :], n)
    return clean(out)


@cache
def nested(A, B, C):
    return ad(pi, A, pi(B, C))


@cache
def pairs(A, B, C, D):
    out = Counter()
    for (n, w), c in pi(A, B).items():
        add(out, pi(C, D), c, w, n)
    return clean(out)


def merge(out, X, terms, sign):
    """Correction when a whole chamber output occupies one symmetric slot."""
    for (n, w), c in terms.items():
        if len(w) < 2:
            continue
        for k, t in enumerate(w):
            spectators = w[:k] + w[k + 1 :]
            for (m, word), coef in pi(X, t).items():
                if len(word) < 2:
                    continue
                scale = sign * c * coef * Q(1, 12)
                for i, j in combinations(range(len(word)), 2):
                    A, B = word[i], word[j]
                    ext = word[:i] + word[i + 1 : j] + word[j + 1 :]
                    for slot, C in enumerate(spectators):
                        others = ext + spectators[:slot] + spectators[slot + 1 :]
                        add(out, nested(A, B, C), scale, others, n + m)
                        add(out, nested(B, A, C), scale, others, n + m)
                        for h, D in enumerate(spectators):
                            if slot == h:
                                continue
                            extra = ext + tuple(
                                y
                                for pos, y in enumerate(spectators)
                                if pos not in [slot, h]
                            )
                            add(out, pairs(C, A, D, B), scale, extra, n + m)


@cache
def omega(X, Y):
    """The first quantum correction, via [t30,t_(n-2,1)]/3."""
    if min(sum(X), sum(Y)) <= 3:
        return {}
    if sum(X) > sum(Y) or X[1] or Y[0]:
        return rot(X, Y, omega)
    C, U = (3, 0), (X[0] - 2, 1)
    out = Counter()
    add(out, ad(pi, C, omega(U, Y)), Q(1, 3))
    merge(out, C, pi(U, Y), Q(1, 3))
    add(out, ad(omega, U, pi(C, Y)), Q(-1, 3))
    merge(out, U, pi(C, Y), Q(-1, 3))
    out = clean(out)
    for n, w in out:
        d = 2 * n + 2 * len(w) + 5
        assert tuple(map(sum, zip(*w))) == (X[0] - d, Y[1] - d)
    return out


def store(out, term, s=1, left=(), right=(), shift=0):
    for (n, w), c in term.items():
        out[n + shift, left + w + right] += s * c


def raise_word(out, term, raising, scale):
    for (n, w), c in term.items():
        for i, (p, q) in enumerate(w):
            if raising and q:
                out[n, w[:i] + ((p + 1, q - 1),) + w[i + 1 :]] += c * scale * q
            if not raising and p:
                out[n, w[:i] + ((p - 1, q + 1),) + w[i + 1 :]] += c * scale * p


def raw_ad(out, X, term, scale):
    for (n, w), c in term.items():
        for i, t in enumerate(w):
            store(out, raw(X, t), scale * c, w[:i], w[i + 1 :], n)


@cache
def raw(X, Y):
    """Unrestricted ordered recursion via [t_(n-1,0),t21]/(n-1)."""
    p, q = X
    r, s = Y
    d = p + q
    h = r + s
    out = Counter()
    if min(d, h) <= 2:
        v = p * s - q * r
        if v:
            out[0, ((p + r - 1, q + s - 1),)] = v
    elif d > h:
        store(out, raw(Y, X), -1)
    elif q:
        right = (p + 1, q - 1)
        raise_word(out, raw(right, Y), False, Q(1, p + 1))
        if r:
            store(out, raw(right, (r - 1, s + 1)), Q(-r, p + 1))
    elif r:
        raise_word(out, raw(X, (r - 1, s + 1)), True, Q(1, s + 1))
    elif d == 3:
        out[0, ((2, h - 1),)] = 3 * h
        out[1, ((0, h - 3),)] = Q(h * (h - 1) * (h - 2), 4)
        for k in range(h - 2):
            out[0, ((0, k), (0, h - 3 - k))] = Q(3 * (k + 1) * (h - 2 - k), 2)
    else:
        U, C = (d - 1, 0), (2, 1)
        raw_ad(out, U, raw(C, Y), Q(1, d - 1))
        raw_ad(out, C, raw(U, Y), Q(-1, d - 1))
    return clean(out)


@cache
def bch(X, Y):
    out = Counter()
    for (n, w), c in raw(X, Y).items():
        out[n, tuple(sorted(w))] += c
    return clean(out)


@cache
def comm3(A, B, C):
    return ad(bch, A, bch(B, C))


@cache
def comm22(A, B, C, D):
    out = Counter()
    for (n, w), c in bch(A, B).items():
        add(out, bch(C, D), c, w, n)
    return clean(out)


def unrestricted(X, Y):
    """Independent ordered-to-symmetric BCH formula through two commutations."""
    out = Counter()
    for (n, w), c in raw(X, Y).items():
        for i, j, k in combinations(range(len(w)), 3):
            rest = tuple(z for h, z in enumerate(w) if h not in (i, j, k))
            add(out, comm3(w[i], w[j], w[k]), Q(c, 6), rest, n)
            add(out, comm3(w[k], w[j], w[i]), Q(c, 6), rest, n)
        for i, j, k, slot in combinations(range(len(w)), 4):
            rest = tuple(z for h, z in enumerate(w) if h not in (i, j, k, slot))
            for b, d, e in ((j, k, slot), (k, j, slot), (slot, j, k)):
                add(out, comm22(w[i], w[b], w[d], w[e]), Q(c, 4), rest, n)
    return clean(out)


@cache
def swaps(size):
    out = Counter()
    for permutation in permutations(range(size)):
        stack = list(range(size))
        for i, target in enumerate(permutation):
            h = stack.index(target)
            while h > i:
                out[tuple(stack), h] += 1
                stack[h], stack[h - 1] = stack[h - 1], stack[h]
                h -= 1
    return list(out.items())


@cache
def linear(w, depth):
    """Pure sigma_3 projection onto t00 by explicit adjacent swaps."""
    size = len(w)
    if size == 1:
        return int(depth == 0 and w == ((0, 0),))
    if size > depth + 1 or (0, 0) in w:
        return 0
    total = Q()
    for (order, h), weight in swaps(size):
        a, b = order[h - 1 : h + 1]
        if w[a] == w[b]:
            continue
        for (n, u), c in raw(w[a], w[b]).items():
            if n or len(u) + size - 2 > depth:
                continue
            word = (
                tuple(w[j] for j in order[: h - 1])
                + u
                + tuple(w[j] for j in order[h + 1 :])
            )
            total += weight * c * linear(word, depth - 1)
    return total / factorial(size)


@cache
def weyl(w):
    """Weyl symbol of a symmetric word with the homogeneous h powers stripped."""
    if not w:
        return {(0, 0): Q(1)}
    out = Counter()
    for idx, (a, b) in enumerate(w):
        for (c, d), coef in weyl(w[:idx] + w[idx + 1 :]).items():
            for r in range(min(a + b, c + d) + 1):
                z = sum(
                    (-1) ** j
                    * comb(r, j)
                    * perm(a, r - j)
                    * perm(b, j)
                    * perm(c, j)
                    * perm(d, r - j)
                    for j in range(r + 1)
                )
                if z:
                    out[a + c - r, b + d - r] += coef * Q(
                        z, len(w) * 2**r * factorial(r)
                    )
    return clean(out)


def shadow(terms, g, order):
    """Single-M2 symbol at the origin after eta = h^2 - sigma_2."""
    out = Counter()
    for (n, w), c in terms.items():
        x, y = map(sum, zip(*w))
        assert x == y
        if x % 2 or x + 2 * g > order:
            continue
        j = (order - x - 2 * g) // 2
        slot = len(w) + 2 * g - 1
        if j <= slot:
            coeff = (-1) ** (slot - j) * comb(slot, j) * c * weyl(w).get((0, 0), 0)
            out[x] += coeff
    return out


def linear_heat():
    """Undo (1) of endpoint.md on the independently computed bulk values."""
    bulk = (
        (base / "reduced.log")
        .read_text()
        .split("order, cubic soft heat, action coefficient of d^(k-3) V\n")[1]
    )
    values = {
        int(k): Q(v) for k, _, v in (row.split() for row in bulk.strip().splitlines())
    }
    probes = (
        (base / "endpoint.log")
        .read_text()
        .split("n, PBW, two probes, three probes, effective shift, b_(3+n)\n")[1]
    )
    out = {}
    for row in probes.splitlines():
        if not row or not row[0].isdigit():
            break
        key, _, sq, tree, _, _ = row.split()
        n = int(key)
        d = 7 + 2 * n
        out[d] = factorial(d) ** 2 * (-values[3 + n] / (1536 * 24**n) - Q(sq) + Q(tree))
    return out


def show(terms):
    return " ".join(str(terms[i]) for i in sorted(terms))


def check():
    heat_values = linear_heat()
    controls = {}
    total = 0
    ninth = pi((9, 0), (0, 9))
    phase = shadow(ninth, 0, 2)
    assert phase == {0: Q(2835, 4), 2: Q(-80541, 100)}
    prediction = heat_values[9] + sum(phase.values())
    print(
        "degree 9 Weyl prediction from heat",
        heat_values[9],
        show(phase),
        "quadratic",
        prediction,
    )
    for d in range(7, 14):
        for left, right in [
            ((d, 0), (0, d)),
            ((d - 1, 1), (1, d - 1)),
            ((d - 2, 2), (2, d - 2)),
        ]:
            terms = omega(left, right)
            controls[left, right] = terms
            total += len(terms)
        if d % 2 == 0:
            continue
        first = controls[(d, 0), (0, d)]
        leading = pi((d, 0), (0, d))
        ranks = (d - 5) // 2
        centers = [first[ranks - r, ((0, 0),) * r] for r in range(1, ranks + 1)]
        assert centers[0] == heat_values[d]
        if d == 9:
            assert centers[1] == prediction
        print(
            "degree",
            d,
            "h^2 central coefficients by increasing length",
            *centers,
            flush=True,
        )
        assert (
            sum(shadow(leading, 0, 2).values()) + sum(shadow(first, 1, 2).values()) == 0
        )
        classical = shadow(leading, 0, 4)
        quantum = shadow(first, 1, 4)
        needed = -sum(classical.values()) - sum(quantum.values())
        if d < 13:
            assert needed == 0
        else:
            print("degree 13 h^4 from h^0", show(classical), "from h^2", show(quantum))
            print("degree 13 h^4 Weyl prediction", needed, flush=True)
    for fn in (pi, nested, pairs, omega, heat["moment"], heat["y_terms"]):
        fn.cache_clear()
    for (left, right), target in controls.items():
        assert unrestricted(left, right) == target
    print("independent BCH cases", len(controls), "checked coefficients", total)
    partial = Counter()
    words = raw((13, 0), (0, 13))
    for (n, w), c in words.items():
        if n == 0:
            partial[len(w)] += c * linear(w, 4)
    assert sum(partial.values()) == needed == Q(74269156, 5775)
    print(
        "degree 13 ordered words",
        len(words),
        "four swaps by initial length 3,4,5",
        *(partial[j] for j in (3, 4, 5)),
    )
    print("degree 13 sigma_3^4 t00", sum(partial.values()))


if __name__ == "__main__":
    check()
