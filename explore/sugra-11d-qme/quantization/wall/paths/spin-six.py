"""The six-current projection. See spin-six.md."""

import importlib.util
import tempfile
from collections import Counter
from itertools import pairwise, permutations, product
from math import comb
from pathlib import Path

path = Path(__file__).resolve().with_name("spin-eight.py")
spec = importlib.util.spec_from_file_location("eight", path)
eight = importlib.util.module_from_spec(spec)
spec.loader.exec_module(eight)
spin = eight.spin
pairrank = eight.pairrank


def symbols(total, high):
    for h in range(total - 1):
        q = total - h - 2
        for x in range(6 if high else 1):
            for b in range(11):
                for c in range(2):
                    m = x + b + c
                    for r in range(q // 4 + 1):
                        rest = q - x - 3 * b - 5 * c - 4 * r
                        if rest < 0 or rest % 2:
                            continue
                        s = rest // 2
                        order = 9 - m - 2 * (s + r)
                        if order < 0 or (high and m - order < 7):
                            continue
                        if not high and (order or r):
                            continue
                        strips = s + r + h + bool(order)
                        width = bool(x) + b + c + s + r + h
                        if strips < 5 and width < 8 + h:
                            continue
                        yield h, m, order, x, b, c, s, r


def four_weights():
    seeds = set(spin.column((3, 3, 2, 2, 1), 4))
    seeds.update(spin.column((3, 3, 3, 2, 2), 2))
    for v in ((3, 2, 2, 2), (3, 3, 1, 1, 1)):
        for g in spin.column(v, 4):
            seeds.update(spin.column(g, 2))
    for base in seeds:
        for u in range(22):
            for mu in pairrank.hor(base, u):
                if len(mu) > 5:
                    continue
                lam = tuple(8 - i for i in reversed(mu + (0,) * (5 - len(mu))))
                assert lam[0] >= 4
                if lam[-1] > 0 or -sum(min(i, 0) for i in lam) > 4 or sum(lam) < 4:
                    continue
                yield lam


def five_weights():
    for v in ((4, 3, 3, 3, 1), (4, 4, 2, 2, 2)):
        for mu in spin.column(v, 1):
            yield tuple(8 - i for i in reversed(mu))


def vectors(folder):
    # Repeat the previous rank test on the new list of four-vector weights.
    eight.candidates = four_weights
    eight.four(folder)
    ss = pairrank.shifts(5)
    dimensions = {lam: pairrank.size(lam, ss, 5) for lam in sorted(set(five_weights()))}
    vals = "".join(" ".join(map(str, k + (d,))) + "\n" for k, d in dimensions.items())
    (out,) = spin.run(folder, path.with_name("spin-six-vector.cpp"), [([], vals)])
    print("C5 prime 1009 weight dimension columns rank")
    for t in out:
        v = tuple(map(int, t.split()))
        assert v[-1] == v[-3] == dimensions.pop(v[:5])
        print(t)
    assert not dimensions


def sign(word):
    count = sum(a > b for i, a in enumerate(word) for b in word[i + 1 :])
    return (-1) ** count


def graded_adjoint(word):
    """Right-nested supercommutator acting on the final marked odd letter."""
    if len(word) == 1:
        yield word, 1
        return
    for t, s in graded_adjoint(word[1:]):
        yield word[:1] + t, s
        yield t + word[:1], (-1) ** len(word) * s


def signs():
    # 420 times the Eulerian Lie projection on seven odd letters.
    projection = []
    for perm in permutations(range(7)):
        d = sum(i > j for i, j in pairwise(perm))
        projection.append((perm, sign(perm) * (-1) ** d * 60 // comb(6, d)))
    lie = Counter()
    for x, y in product(permutations(range(3)), permutations(range(3, 6))):
        for u, v, t in [(x, y, 1), (y, x, -1)]:
            word = u + (6,) + v
            for perm, r in projection:
                lie[tuple(word[i] for i in perm)] += sign(x) * sign(y) * t * r
    coeff = {w[:-1]: s for w, s in lie.items() if w[-1] == 6 and s}
    assert coeff
    for w, s in coeff.items():
        assert coeff[w[::-1]] == -s
        for t, q in graded_adjoint(w + (6,)):
            lie[t] -= s * q
    assert not any(lie.values())
    print(
        "Triple pair Lie component, nonzero words and reversal pairs",
        len(coeff),
        len(coeff) // 2,
    )


if __name__ == "__main__":
    for total, high in ((21, True), (20, False)):
        print("L=9 total", total, "high f" if high else "no singletons or four-forms")
        print("h m l x b c s r")
        for row in sorted(symbols(total, high)):
            print(*row)
    signs()
    with tempfile.TemporaryDirectory() as tmp:
        vectors(Path(tmp))
