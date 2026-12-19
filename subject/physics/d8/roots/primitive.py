"""Symbolic CE primitive before imposing matrix identities or momentum conservation.

The two epsilon tensors have four indices each. Scan a trace product from
left to right. 0 and 1 are odd first jets consuming the next index of the
indicated tensor. 2 is an odd second jet consuming one of each. An empty
trace contributes N. Only cyclicity, graded signs and dummy renaming enter
normal_form, so a vanishing remainder is valid at every matrix rank.
"""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import factorial, prod
from pathlib import Path
import sys

ROOT = next(p for p in Path(__file__).resolve().parents if (p / ".htp-root").exists())
sys.path.insert(0, str(ROOT / "explore/taxonomy/cs-class"))
from colour import ribbon_theta_gl, standard_sigma  # noqa: E402


def parity(seq):
    return (-1) ** sum(x > y for i, x in enumerate(seq) for y in seq[i + 1 :])


def twist(left, right):
    """Koszul sign of moving odd fields, times both epsilon renamings."""
    return (-1) ** (
        len(left) * len(right)
        + (len(left) - left.count("1")) * (len(right) - right.count("1"))
        + (len(left) - left.count("0")) * (len(right) - right.count("0"))
    )


@cache
def rotate(word):
    if not word:
        return "", 1
    rotations = [
        (word[i:] + word[:i], twist(word[:i], word[i:])) for i in range(len(word))
    ]
    first = min(w for w, s in rotations)
    signs = {s for w, s in rotations if w == first}
    return first, signs.pop() if len(signs) == 1 else 0


@cache
def ordered(words):
    terms = [rotate(w) for w in words]
    factors = [w for w, _ in terms]
    sign = prod(s for _, s in terms)
    for i, u in enumerate(factors):
        for v in factors[i + 1 :]:
            if u > v:
                sign *= twist(u, v)
            elif u == v and twist(u, v) < 0:
                sign = 0
    return tuple(sorted(factors)), sign


@cache
def normal_form(words):
    direct, sign = ordered(words)
    reverse, other = ordered(
        tuple(w.translate(str.maketrans("01", "10")) for w in words)
    )
    if direct == reverse and sign != other:
        return direct, 0
    return min((direct, sign), (reverse, other))


def add(data, words, coeff):
    key, sign = normal_form(words)
    if sign:
        data[key] += sign * coeff
        if not data[key]:
            del data[key]


def combine(*weighted):
    result = defaultdict(Q)
    for factor, table in weighted:
        for words, coeff in table.items():
            add(result, words, factor * coeff)
    return dict(result)


def bare_graph(shape):
    """Independently expand the split pairing and the original matrix ribbons."""
    r, s, t = [k - 1 for k in shape]
    m = [4 - r, 4 - s, 4 - t]
    kernel = Q(2 * factorial(5), factorial(10)) * (-1) ** (shape[0] * shape[1] + 1)
    for k in m:
        kernel *= Q(factorial(2 * k), factorial(k) * factorial(4 - k))
    aut = 2 * prod(factorial(shape.count(x)) for x in set(shape))
    scale = kernel * standard_sigma(shape) / aut
    result = defaultdict(Q)
    ribbons = ribbon_theta_gl(shape)
    for take in combinations(range(r + s + 1, 9), 4 - r):
        rest = tuple(i for i in range(r + s + 1, 9) if i not in take)
        left = tuple(range(1, r + 1)) + take
        right = tuple(range(r + 1, r + s + 1)) + rest
        split = parity(take + rest)
        for words, poly in ribbons.items():
            labels = sum(words, ())
            sign = parity(labels) * parity([left.index(i) for i in labels if i in left])
            sign *= parity([right.index(i) for i in labels if i in right])
            pattern = tuple(
                "".join("0" if i in left else "1" for i in w) for w in words
            )
            for power, coeff in poly.items():
                add(result, ("",) * power + pattern, coeff * split * sign)
    return combine((scale, result))


def tree(coefficients):
    """Q_T/(5^2/2). The five entries are the coefficients in (1/5) grad T."""
    result = defaultdict(Q)
    for i, j in product(range(5), repeat=2):
        words = ("0" * i, "1" * j, "0" * (4 - i) + "1" * (4 - j))
        sign = (-1) ** ((4 - i) * j)
        add(result, words, sign * coefficients[i] * coefficients[j])
    return dict(result)


def reduce_words(table):
    """Replace X_1 X_0 by -X_0 X_1 modulo d of an odd second jet."""
    primitive, remainder = defaultdict(Q), defaultdict(Q)
    for words, coeff in table.items():
        current = list(words)
        offset = 0
        for i in range(len(words)):
            while "10" in current[i]:
                w = current[i]
                j = w.index("10")
                lifted = current[:i] + [w[:j] + "2" + w[j + 2 :]] + current[i + 1 :]
                add(primitive, tuple(lifted), (-1) ** (offset + j + 1) * coeff)
                current[i] = w[:j] + "01" + w[j + 2 :]
                coeff = -coeff
            offset += len(words[i])
        add(remainder, tuple(current), coeff)
    return dict(primitive), dict(remainder)


def differential(table):
    """Literal CE derivative on a trace polynomial with one second jet."""
    out = defaultdict(Q)
    for words, coeff in table.items():
        assert "".join(words).count("2") == 1
        offset = 0
        for i, w in enumerate(words):
            if "2" in w:
                pos = w.index("2")
                for pair in ("01", "10"):
                    terms = words[:i] + (w.replace("2", pair),) + words[i + 1 :]
                    add(out, terms, (-1) ** (1 + offset + pos) * coeff)
            offset += len(w)
    return dict(out)


def pluecker(words, pos):
    """Resolve one index of the second epsilon in the first epsilon frame."""
    flat = "".join(words)
    first = [i for i, t in enumerate(flat) if t == "0"]
    second = [i for i, t in enumerate(flat) if t == "1"]
    result = defaultdict(Q)
    add(result, words, 1)
    for i in first:
        j = second[pos]
        sign = parity([j if k == i else k for k in first])
        sign *= parity([i if k == j else k for k in second])
        swap = list(flat)
        swap[i], swap[j] = swap[j], swap[i]
        it = iter(swap)
        term = tuple("".join(next(it) for _ in w) for w in words)
        add(result, term, -sign)
    return result


def complete(table):
    import sympy as sp

    primitive, remainder = reduce_words(table)
    extra = []
    families = {tuple(sorted(map(len, w))) for w in table}
    for lengths in sorted(families):
        basis = set()
        for group in combinations(range(8), 4):
            letters = iter("0" if i in group else "1" for i in range(8))
            words = tuple("".join(next(letters) for _ in range(n)) for n in lengths)
            key, sign = normal_form(words)
            if sign:
                basis.add(key)
        rels = {}
        for key in sorted(basis):
            for pos in range(4):
                rel = pluecker(key, pos)
                lift, res = reduce_words(rel)
                if res:
                    rels[key, pos] = (rel, lift, res)
        rows = sorted(basis)
        rhs = sp.Matrix([remainder.get(row, 0) for row in rows])
        if rhs.is_zero_matrix:
            continue
        indices = sorted(rels, key=lambda k: (len(rels[k][1]), len(rels[k][0]), k))
        cols = sp.Matrix([[rels[k][2].get(row, 0) for k in indices] for row in rows])
        sol, params = cols.gauss_jordan_solve(rhs)
        sol = sol.xreplace(dict.fromkeys(params, sp.Integer(0)))
        for k, v in zip(indices, sol):
            if v:
                v = Q(int(v.p), int(v.q))
                rel, lift, res = rels[k]
                extra.append((k, v))
                primitive = combine((1, primitive), (-v, lift))
                remainder = combine((1, remainder), (-v, res))
    assert not remainder
    check = combine(
        (1, table),
        (-1, differential(primitive)),
        *((-v, pluecker(*k)) for k, v in extra),
    )
    assert not check
    return primitive, extra


def solution():
    """Compute signed, rational primitives in the normalization of the report."""
    graphs = {
        "".join(map(str, shape)): bare_graph(shape)
        for shape in [(1, 5, 5), (2, 4, 5), (3, 3, 5), (3, 4, 4)]
    }
    bare = combine(*[(1, graph) for graph in graphs.values()])
    square = tree([1, -4, 6, 4, -1])
    mixed = combine((1, bare), (Q(1, 1152), square))
    # Remove the two empty traces (N^2) arising from N tr X^5.
    single = {("00001111",): Q(1)}
    out = {}
    for name, table in (("mixed", mixed), ("single", single)):
        primitive, identities = complete(table)
        out[name] = {
            "primitive": {"|".join(w): str(c) for w, c in sorted(primitive.items())},
            "epsilon_relations": [["|".join(w), j, str(v)] for (w, j), v in identities],
        }
        print(name, "terms", len(primitive), "epsilon relations", len(identities))
    for shape, table in graphs.items():
        print("theta", shape, "terms", len(table))
    print("bare", len(bare), "tree", len(square), "sum", len(mixed))
    return out


if __name__ == "__main__":
    import argparse
    import json

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write", action="store_true", help="regenerate primitive.json"
    )
    args = parser.parse_args()
    path = Path(__file__).with_suffix(".json")
    data = json.dumps(solution(), indent=2, sort_keys=True) + "\n"
    if args.write:
        path.write_text(data)
    if data != path.read_text():
        raise SystemExit("primitive certificate mismatch")
    print("primitive certificate verified")
