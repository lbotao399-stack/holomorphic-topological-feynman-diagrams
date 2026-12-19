"""All degree-six scalar trace relations on two branes at level two."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement as sym, product


def rank(columns):
    pivots = {}
    for col in columns:
        row = dict(col)
        while row:
            i = min(row)
            if i not in pivots:
                pivots[i] = {j: F(v, row[i]) for j, v in row.items()}
                break
            a = row[i]
            for j, c in pivots[i].items():
                b = row.get(j, 0) - a * c
                if b:
                    row[j] = b
                else:
                    row.pop(j, None)
    return len(pivots)


def join(*parts):
    return tuple(sorted(i for v in parts for i in v))


def expand(traces):
    # Ordered colours on purpose: equality is checked even before orbit grouping.
    out = Counter()
    for assignment in product(range(2), repeat=len(traces)):
        out[
            tuple(
                sorted(
                    (c, i) for c, v in zip(assignment, traces, strict=True) for i in v
                )
            )
        ] += 1
    return out


def eliminate(triple):
    # The expression for twice a sextic in double and triple traces.
    f, g, h = triple
    x = Counter(((f, join(g, h)), (g, join(f, h)), (h, join(f, g))))
    x[triple] = -1
    return x


def test():
    q = list(sym(range(4), 2))
    quartic = list(sym(range(4), 4))
    sextic = list(sym(range(4), 6))
    double = list(product(q, quartic))
    triple = list(sym(q, 3))
    first = {f: canonical(f) for f in sextic}
    assert set(first.values()) <= set(triple)
    assert len(first) == 84 and len(double) == 350 and len(triple) == 220
    all_words = [*double, *triple]
    image = {t: expand(t) for t in all_words}
    relations = []
    charges = Counter()
    basis = [*double, *first.values()]
    for t in triple:
        f = join(*t)
        a = eliminate(t)
        calc = Counter()
        for word, c in a.items():
            for monomial, n in image[word].items():
                calc[monomial] += n * c
        assert calc == Counter({m: 2 * c for m, c in expand([f]).items()})
        if t != first[f]:
            a.subtract(eliminate(first[f]))
            relations.append({k: v for k, v in a.items() if v})
    assert rank(relations) == len(relations) == 136
    assert rank(image[t] for t in double) == 350
    assert rank(image[t] for t in triple) == 210
    assert rank(image[t] for t in basis) == 434
    assert rank(image.values()) == 434
    for t in basis:
        charges[sum(int(i >= 2) for i in join(*t)) - 3] += 1
    assert [charges[m] for m in range(-3, 4)] == [22, 56, 89, 100, 89, 56, 22]
    print("double 350/350, triple 210/220, intersection 126")
    print("relations", len(relations), "independent, basis", len(basis))
    print("charges -3..3", *[charges[m] for m in range(-3, 4)])


def canonical(f):
    return f[:2], f[2:4], f[4:]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    test()
