from itertools import permutations, product
from collections import Counter
from math import prod
import json


def entry(k, test, word):
    p, q, u, v, a, b, c, d, *links = test
    x, y, *letters = word
    pairs = list(zip(links[::2], links[1::2]))
    code = list(zip(letters[::3], letters[1::3], letters[2::3]))
    assert len(code) == 9 + k

    # Marked pairs are symmetrized. Signs inside each are explicit.
    def insert(p, q, u, v, t, pair_order):
        states = [[] for _ in range(6)] + [[-1]] * 6
        high = [j for pair in pair_order for j in pair] + [v]
        if k == 2:
            for slot in (x, y):
                if slot >= 6:
                    if high[slot - 6] != q:
                        return 0
                else:
                    states[slot].append(q)
        rows = Counter(pairs + [(p, t)])
        # Retain both orders of a skew pair even for a repeated volume.
        # Use every volume in its original word order. Evaluate its determinant
        # only at a complete assignment, by counting inversions.
        slots = []
        for i, j, h in code:
            options = []
            for d, e in rows:
                for sign, aa, bb in ((1, d, e), (-1, e, d)):
                    term = ((i, d), (j, aa), (h, bb))
                    if any(idx >= 6 and val != high[idx - 6] for idx, val in term):
                        continue
                    options.append(
                        (
                            (d, e),
                            sign,
                            [(states[idx], val) for idx, val in term if idx < 6],
                        )
                    )
            if not options:
                return 0
            slots.append(options)

        def expand(index):
            if index == len(code):
                return (-1) ** sum(
                    sum(v > w for j, v in enumerate(A) for w in A[j + 1 :])
                    for A in states[:6]
                )
            total = 0
            for pair, sign, values in slots[index]:
                if rows[pair] and all(v not in A for A, v in values):
                    for A, v in values:
                        A.append(v)
                    rows[pair] -= 1
                    total += sign * expand(index + 1)
                    rows[pair] += 1
                    for A, v in values:
                        A.pop()
            return total

        return rows[p, t] * expand(0)

    def evaluate(p, q, u, v):
        n = 0
        for t in range(5):
            if t == u or t == p:
                continue
            for seq in permutations([(u, t), (a, b), (c, d)][:k]):
                for flips in product([1, -1], repeat=k):
                    n += prod(flips) * insert(
                        p, q, u, v, t, [pair[::sig] for pair, sig in zip(seq, flips)]
                    )
        return n

    return (evaluate(p, q, u, v) - (evaluate(q, p, v, u) if k == 2 else 0)) % 1009


def minor(path, n):
    with open(path) as f:
        k, total = map(int, next(f).split())
        pts, words = (
            [[int(x) for x in next(f).split()] for _ in range(total)] for j in range(2)
        )
    A = [[entry(k, pt, w) for w in words[:n]] for pt in pts[:n]]
    from flint import nmod_mat

    return dict(
        k=k,
        word_rows=list(map(list, zip(*A))),
        determinant=int(nmod_mat(A, 1009).det()),
    )


from flint import fmpz
from math import comb
from itertools import combinations
from functools import cache


def partitions(n, k, least=1):
    if not k:
        if n == 0:
            yield ()
        return
    for i in range(least, n // k + 1):
        for tail in partitions(n - i, k - 1, i):
            yield (i,) + tail


def balanced():
    q = []
    ceiling = 0
    for d in range(13, 19):
        for b in range((20 - d) // 2 + 1):
            m = d - 5 + b
            for s in range(6):
                for word in partitions(5 + 2 * s - b, m):
                    height = comb(5, s) * comb(9 + b, b)
                    f = sum(x % 2 for x in word)
                    assert (1 + f - b) % 2 == 0
                    assert 4 + (1 + f - b) // 2 + m - f + (s != 0) + b < 17
                    for x in word:
                        height *= 5 * comb(4 + x // 2 + 1 + x % 2, 4)
                    ceiling += height
                    q.append((d, b, m, s, tuple(Counter(word).items())))
    p = ceiling - ceiling % 17 + 1
    while p <= ceiling or not fmpz(p).is_prime():
        p += 17
    gen = 2
    while (w := pow(gen, (p - 1) // 17, p)) == 1:
        gen += 1
    assert pow(w, 17, p) == 1
    roots = [pow(w, k, p) for k in range(17)]
    inv = [0] + [pow(k, -1, p) for k in range(1, 18)]
    total = Counter()
    for z0 in combinations(range(17), 5):
        if sum(z0) % 17:
            continue
        W = 1
        for i, j in combinations(z0, 2):
            W = W * (1 - roots[i - j]) * (1 - roots[j - i]) % p

        @cache
        def h(spec, n, t=1):
            if not n:
                return 1
            alt = spec == -2 or spec > 0 and spec % 2 == 0
            return (
                sum(
                    (-1 if alt and i % 2 == 0 else 1)
                    * h(spec, n - i, t)
                    * power(spec, i * t % 17)
                    for i in range(1, n + 1)
                )
                * inv[n]
                % p
            )

        @cache
        def power(spec, t):
            if spec == 0 or spec == -2:
                return sum(roots[(i * t if spec == 0 else -i * t) % 17] for i in z0) % p
            if spec == -1:
                return sum(roots[-(i + j) * t % 17] for i, j in combinations(z0, 2)) % p
            j = spec // 2 + 1
            if spec % 2:
                return (h(0, j + 1, t) * power(0, t) - h(0, j + 2, t)) % p
            return (h(0, j, t) * power(-2, t) - h(0, j - 1, t)) % p

        for d, b, m, s, r in q:
            c = W * h(-2, s) * h(-1, b) % p
            for t, n in r:
                c = c * h(t, n) % p
            total[d, m] += (-1) ** (5 - s) * c
        h.cache_clear()
        power.cache_clear()
    out = {}
    for d in range(13, 19):
        r = [total[d, d - 5 + b] * pow(17, -4, p) % p for b in range((20 - d) // 2 + 1)]
        assert all(x < 10**6 for x in r)
        out[d] = r
    return dict(prime=p, cap=ceiling, rows=out)


if __name__ == "__main__":
    from pathlib import Path

    r = (
        Path(__file__).resolve().parents[2]
        / "explore/sugra-11d-qme/curvature-coupling/third-order/uniqueness"
    )
    samples = [minor(r / f"positive{k}.txt", 6) for k in (3, 2)]
    receipt = balanced()
    receipt["samples"] = samples
    print(json.dumps(receipt, indent=1))
