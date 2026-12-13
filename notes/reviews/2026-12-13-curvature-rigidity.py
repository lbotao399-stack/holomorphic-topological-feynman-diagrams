"""Independent signed-orbit calculation for five-field local invariants."""

from collections import Counter
from functools import cache
from itertools import product, permutations, combinations
from math import prod, comb, gcd
import json
from pathlib import Path
from random import Random

from flint import fmpz_mat

S = tuple(range(5))
N = 5
E = tuple(tuple(int(i == j) for i in S) for j in S)
SIX = E + ((-1,) * 5,)


def sign(a):
    return (-1) ** sum(i > j for i, j in combinations(a, 2))


def pivot_columns(rows):
    m = fmpz_mat(rows)
    rref, den, rank = m.rref()
    return [next(j for j in range(m.ncols()) if rref[i, j]) for i in range(rank)]


def relabel(word, perm):
    out = [N] * 5
    for j, t in enumerate(word):
        if t != N:
            out[perm[j]] = perm[t]
    return tuple(out)


def orbits(v, k):
    # Orient each orbit, omitting negative stabilizers.
    group = [
        (a + b, sign(a) ** (k + 1) * sign(b) ** k)
        for a in permutations(S[:v])
        for b in permutations(S[v:])
    ]
    seen = set()
    choices = tuple(tuple(a for a in S + (N,) if a != j) for j in S)
    for word in product(*choices):
        if word[v:].count(N) - word[:v].count(N) != k or word in seen:
            continue
        orbit = {}
        for p, s in group:
            w = relabel(word, p)
            if w in orbit and orbit[w] != s:
                orbit[w] = 0
            if w not in orbit:
                orbit[w] = s
        seen.update(orbit)
        if all(orbit.values()):
            yield orbit


@cache
def relation(word):
    # At every slot j the four tangential entries with i != j sum to zero.
    choices = []
    for j, t in enumerate(word):
        others = [i for i in S if i != j]
        choices.append([(i, -1) for i in others[:-1]] if t == others[-1] else [(t, 1)])
    return [(tuple(i for i, a in row), prod(a for i, a in row)) for row in product(*choices)]


@cache
def tensors(v, k):
    candidates = list(orbits(v, k))
    columns = []
    for orbit in candidates:
        data = Counter()
        for word, m in orbit.items():
            for w, s in relation(word):
                data[w] += s * m
        columns.append({w: s for w, s in data.items() if s})
    labels = sorted({w for c in columns for w in c})
    choose = pivot_columns([[row.get(w, 0) for row in columns] for w in labels]) if labels else []
    info = dict(
        vectors=v,
        potentials=5 - v,
        k=k,
        derivatives=5 * k + 2 * v - 5,
        raw_components=sum(
            comb(v, a) * comb(5 - v, a + k) * 3 ** (v - a) * 4 ** (5 - v - a - k)
            for a in range(min(v, 5 - v - k) + 1)
        ),
        orbits=len(candidates),
        dimension=len(choose),
        basis=[min(candidates[j]) for j in choose],
    )
    return info, [columns[j] for j in choose]


def pair(p, u):
    return sum(x * y for x, y in zip(p, u))


def add(u, v, a=1, b=1):
    return tuple(a * x + b * y for x, y in zip(u, v))


@cache
def complement(mom, reverse=False, shear=None):
    # The new normal is the first possible unused coordinate covector.
    assert tuple(map(sum, zip(*mom))) == (0,) * 5
    for z in reversed(E) if reverse else E:
        if shear is not None:
            z = add(z, mom[shear])
        frame = fmpz_mat(mom[:4] + (z,))
        d = int(frame.det())
        if d:
            cols = tuple(tuple(map(int, row)) for row in frame.inv().transpose().tolist())
            assert abs(d) == 1
            return z, d, cols
    raise AssertionError("bad momentum frame")


def symbol(v, k, waves, reverse=False, shear=None):
    momenta = tuple(p for p, x in waves)
    z, d, cols = complement(momenta, reverse, shear)
    entries = []
    for j, (p, x) in enumerate(waves):
        if j < v:
            assert pair(p, x) == 0
            coords = [pair(q, x) for q in momenta] + [pair(z, x)]
        else:
            coeff = [pair(q, x) for q in cols[:4]] + [0]
            tot = sum(coeff) - coeff[j]
            coords = [4 * y - tot if i != j else 0 for i, y in enumerate(coeff)] + [pair(cols[4], x)]
        assert sum(coords[:5]) == 0
        entries.append(coords)
    return [
        d**k * sum(a * prod(row[i] for row, i in zip(entries, word)) for word, a in tensor.items())
        for tensor in tensors(v, k)[1]
    ]


def raise_pair(first, second):
    p, c = first
    q, h = second
    return add(p, q), tuple(int(fmpz_mat([unit, p, c, q, h]).det()) for unit in E)


def add_row(row, x, sc):
    for i, v in enumerate(x):
        row[i] += sc * v


def ward(n, k, waves, reverse=False):
    # Move the active ghost out of the list, leaving the bracket in place.
    row = [0] * len(tensors(n - 1, k)[1])
    for i, (p, u) in enumerate(waves[:n]):
        for j, (q, h) in enumerate(waves):
            if j >= n:
                merged = add(h, p, pair(q, u), pair(h, u))
            elif j < i:
                merged = add(h, u, pair(q, u), -pair(p, h))
            else:
                continue
            new = waves.copy()
            new[j] = add(p, q), merged
            del new[i]
            add_row(row, symbol(n - 1, k, new, reverse), (-1) ** (i + 1))
    second = [] if n == 5 else [0] * len(tensors(n + 1, k - 1)[1])
    for i, j in combinations(range(n, 6), 2):
        new = waves.copy()
        del new[j], new[i]
        new.insert(0, raise_pair(waves[i], waves[j]))
        add_row(second, symbol(n + 1, k - 1, new, reverse), 1)
    return second, row


def system(base, reverse=False):
    dims = [len(tensors(v, base + 2 - v // 2)[1]) for v in (4, 2, 0)]
    rows = []
    checkpoints = []
    for n in (5, 3, 1):
        k = base + (5 - n) // 2
        rng = Random(20261213 + 10 * base + n)
        sel = []
        rank = len(rows)
        for index in range(40):
            waves = [
                (p, tuple(0 if j < n and i == j else rng.randint(-2, 2) for i in S))
                for j, p in enumerate(SIX)
            ]
            a, b = ward(n, k, waves, reverse)
            row = [0] * (dims[0] if n == 1 else 0) + a + b
            row += [0] * (sum(dims) - len(row))
            if fmpz_mat(rows + [row]).rank() > len(rows):
                rows.append(row)
                sel.append(index)
        checkpoints.append(dict(n=n, k=k, rank_increase=len(rows) - rank, selected=sel))
    cols = pivot_columns(rows)
    minor = int(fmpz_mat([[row[j] for j in cols] for row in rows]).det())
    assert minor
    result = dict(
        base=base,
        dimensions=dims,
        checkpoints=checkpoints,
        rank=len(rows),
        minor_columns=cols,
        minor=minor,
    )
    if base == 1:
        kernel, num = fmpz_mat(rows).nullspace()
        assert num == 1
        vec = [int(row[0]) for row in kernel.tolist()]
        div = gcd(*vec)
        div *= 1 if vec[-1] > 0 else -1
        result["nullvector"] = [a // div for a in vec]
    result["complement"] = "last" if reverse else "first"
    return result


def shears(v, k):
    rng = Random(20260202)
    momenta = E[:4] + ((-1, -1, -1, -1, 0),)
    dims = tensors(v, k)[0]["dimension"]
    if dims == 0:
        return 0
    data = []
    for n in range(32):
        waves = [
            (p, tuple(0 if j < v and i == j else rng.randint(-2, 2) for i in S))
            for j, p in enumerate(momenta)
        ]
        a = symbol(v, k, waves)
        b = symbol(v, k, waves, shear=n % 4)
        data.append([x - y for x, y in zip(a, b)])
    return dims - fmpz_mat(data).rank()


def known(v, waves):
    m = [p for p, u in waves]
    y = [u for p, u in waves]
    det = lambda rows: int(fmpz_mat(rows).det())
    normal = [det(m[:4] + [x]) for x in y]
    if v == 4:
        return 5 * normal[4] * det([[pair(q, u) for q in m[:4]] for u in y[:4]])
    if v == 2:
        out = 0
        for j in S[2:]:
            b = prod(normal[i] for i in S[2:] if i != j)
            out += 5 * b * det([[pair(q, u) for q in (m[j], y[j])] for u in y[:2]])
        return out
    out = 0
    for i, j in combinations(S, 2):
        for a, b in combinations([t for t in S if t not in (i, j)], 2):
            t = 10 - i - j - a - b
            out += normal[i] * normal[j] * det([m[a], y[a], m[b], y[b], y[t]])
    return out


def anchor(vec):
    offset = 0
    scale = set()
    checks = []
    for v in (4, 2, 0):
        k = 3 - v // 2
        dim = len(tensors(v, k)[1])
        momenta = E[:4] + ((-1, -1, -1, -1, 0),)
        nonzero = 0
        slots = [tuple(x for i, x in enumerate(E) if i != j or j >= v) for j in S]
        for n, values in enumerate(product(*slots)):
            waves = list(zip(momenta, values))
            a = pair(vec[offset : offset + dim], symbol(v, k, waves))
            b = known(v, waves)
            if b:
                div = gcd(a, b) * (1 if b > 0 else -1)
                scale.add((a // div, b // div))
                nonzero += 1
            else:
                assert a == 0
        assert nonzero
        checks.append(dict(vectors=v, tests=n + 1, nonzero=nonzero))
        offset += dim
    assert len(scale) == 1 and offset == len(vec)
    return dict(nonzero=checks, ratio=scale.pop())


def beta_test():
    left, right = (E[0], E[1]), (E[1], E[0])
    fused = raise_pair((E[2], E[3]), ((-1, -1, -1, 0, 0), E[4]))
    result = []
    for wave in [(left, right, fused), (left, right, (E[2], E[1]))]:

        def alt(word):
            return sum(
                sign(p) * prod(pair(wave[p[word[j]]][0], wave[p[j]][1]) for j in range(3))
                for p in permutations(range(3))
            )

        result.append((alt((1, 2, 0)), alt((1, 0, 0))))
    return dict(fused=fused, values=result)


def calculate():
    blocks = []
    for v in (4, 2, 0):
        for k in range((5 - 2 * v + 4) // 5, 6 - v):
            blocks.append(dict(**tensors(v, k)[0], after_shear=shears(v, k)))
    assert [b["dimension"] for b in blocks] == [13, 6, 22, 8, 0, 3, 3, 1, 0, 0]
    assert [b["after_shear"] for b in blocks] == [1, 6, 1, 5, 0, 0, 0, 1, 0, 0]
    wards = [system(base, reverse) for reverse in (False, True) for base in (0, 1)]
    assert [d["rank"] for d in wards] == [38, 14, 38, 14]
    assert wards[1]["nullvector"] == wards[3]["nullvector"]
    control = anchor(wards[1]["nullvector"])
    assert control["ratio"] == (16, 5)
    beta = beta_test()
    assert beta["values"] == [(6, -6), (0, -1)]
    return dict(blocks=blocks, systems=wards, comparison=control, scalar=beta)


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = calculate()
    receipt = Path(__file__).with_suffix(".json")
    text = json.dumps(result, indent=1, sort_keys=True) + "\n"
    if args.write:
        receipt.write_text(text)
    else:
        assert receipt.read_text() == text
    print(json.dumps(result["comparison"]))
