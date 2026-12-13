"""Weight ten checks. Standalone relative planar chains, cyclic characters,
and polarized positive jets on the two additional origin modules."""

from collections import Counter, defaultdict
from itertools import combinations, permutations, product
import json
from pathlib import Path
import random
import runpy


def sign(order):
    return (-1) ** sum(x > y for i, x in enumerate(order) for y in order[i + 1 :])


def partitions(n, start=1):
    if n == 0:
        yield ()
    for p in range(start, n + 1):
        for tail in partitions(n - p, p):
            yield (p,) + tail


class Reduce:
    """Exact rank lower bounds on sparse columns."""

    p = 1000033

    def __init__(self):
        self.store = {}

    def add(self, vec):
        a = {i: v % self.p for i, v in vec.items() if v % self.p}
        while a:
            i = min(a)
            if i not in self.store:
                z = pow(a[i], -1, self.p)
                self.store[i] = {j: v * z % self.p for j, v in a.items()}
                return True
            c = a[i]
            for j, v in self.store[i].items():
                if t := (a.get(j, 0) - c * v) % self.p:
                    a[j] = t
                else:
                    a.pop(j, None)
        return False

    def __len__(self):
        return len(self.store)


def planar():
    # Each binary monomial is (total exponent, exponent of the second variable).
    # Invariants are the kernel on weight zero of p d/dq.
    dims = Counter()
    both = defaultdict(Reduce)
    for trans in range(3):
        for p in partitions(4 + trans):
            sizes = Counter((1,) * trans + tuple(j + 2 for j in p))
            for row in product(
                *(combinations(((d, i) for i in range(d + 1)), a) for d, a in sorted(sizes.items()))
            ):
                w = sum(row, ())
                k = len(w)
                weight = sum(d - 2 * i for d, i in w)
                if weight in (0, 2):
                    dims[k, weight] += 1
                if weight:
                    continue
                vec = Counter()

                def put(tag, a, d, i, z):
                    new = (d, i)
                    if z and d not in (0, 2) and new not in a:
                        vec[tag, tuple(sorted((new,) + a))] += z * (-1) ** sum(s < new for s in a)

                for u, (d, i) in enumerate(w):
                    put(0, w[:u] + w[u + 1 :], d, i - 1, (-1) ** u * i)
                    for v in range(u + 1, k):
                        e, j = w[v]
                        put(
                            1,
                            w[:u] + w[u + 1 : v] + w[v + 1 :],
                            d + e - 2,
                            i + j - 1,
                            (-1) ** (u + v) * (d * j - e * i),
                        )
                both[k].add(vec)
    table = []
    ranks = Counter()
    for k in sorted(both):
        ranks[k] = len(both[k]) - dims[k, 2]
        table.append([k, dims[k, 0], dims[k, 2], dims[k, 0] - dims[k, 2], ranks[k]])
    for k, w0, w2, n, r in table:
        assert n == r + ranks[k + 1] and r >= 0
    return table


def characters():
    # Only the degree-11 character arithmetic is reused. Enumerate the unrestricted
    # Laurent row and all partitions in its three predicted Koszul groups.
    ops = runpy.run_path(str(Path(__file__).with_name("2026-12-13-origin-support.py")))
    unit, zero, plus, times, shift, powers = (
        ops[k] for k in "unit zero plus times shift powers".split()
    )
    profiles = []
    for n in range(6):
        for b in range(2 * n + 1):
            for p in partitions(2 * n - b):
                t = tuple(i + 1 for i in p)
                x = sum(j % 2 for j in t)
                h, r = divmod(sum(j // 2 + 2 * (1 - j % 2) for j in t) - 2 * b - n, 5)
                assert not r and b + (n > 0) + x + h + 4 < 11
                profiles.append((n, b, t))
    assert len(profiles) == 253
    grid = Counter()
    for i in combinations(range(11), 5):
        if sum(i) % 11:
            continue
        den = unit
        for j, k in permutations(i, 2):
            den = plus(den, shift(den, j - k), -1)
        v = tuple(int((-j) % 11 in i) for j in range(11))
        ext = powers(v, 5, True)
        skew = powers(ext[2], 10)
        h = powers(v, 11)
        jet, _ = ops["spectra"](i)
        for idx, (n, b, t) in enumerate(profiles):
            a = den
            for order, m in Counter(t).items():
                a = times(a, jet[order][m])
            full = times(ext[n], skew[b])
            small = zero
            if n == 5 or (b > 0 and n >= 3):
                r = b - (n == 3)
                s = b - (n != 5)
                small = times(h[r], h[s])
                if s:
                    small = plus(small, times(h[r + 1], h[s - 1]), -1)
            for u, z in enumerate((full, small)):
                grid[u, idx] = plus(grid.get((u, idx), zero), times(z, a))
    rows = []
    top = Counter()
    for idx, (n, b, t) in enumerate(profiles):
        dims = []
        for u in range(2):
            a = grid[u, idx]
            assert len(set(a[1:])) == 1
            d, r = divmod(a[0] - a[1], 11**4)
            assert d >= 0 and not r
            dims.append(d)
        total, red = dims
        q = n + len(t) - 10 - b
        top[q] += total
        if total:
            rows.append((n, b, t, q, total, red))
        assert total >= red
    assert len(rows) == 150 and sum(top.values()) == 2532
    # Exact dimensions leave a unique possible rank at each fixed jet type.
    remaining = Counter()
    count = 0
    for n, b, t, q, total, red in reversed(rows):
        assert total >= remaining[t] + red
        remaining[t] = total - remaining[t] - red
        count += remaining[t]
    assert not any(remaining.values())
    check = json.loads(
        (
            Path(__file__).resolve().parents[2]
            / "explore/sugra-11d-qme/curvature-coupling/even-weights/support/result.json"
        ).read_text()
    )
    old = [
        (q, b, d, *(t.count(i) for i in range(2, 8))) for n, b, t, q, f, d in rows if n == 5 and d
    ]
    assert sorted(old) == sorted(map(tuple, check["profiles"]))
    small = [(n, b - 1, t, q, d) for n, b, t, q, f, d in rows if n < 5 and d]
    return small, dict(
        ambient_support=len(rows),
        ambient_dimensions=sorted((q, v) for q, v in top.items() if v),
        koszul_rank_sum=count,
        reduced_support=len(old) + len(small),
        surviving_dimensions={n: sum(d for r, b, t, q, f, d in rows if r == n) for n in (3, 4, 5)},
    )


# A jet is a sum of terms z^A times a constant vector or constant 2-form.
# A term is keyed by the vector index or skew pair and a sorted tuple of variables.
from functools import lru_cache
from math import factorial

rng = random.Random(2261213)
axis = range(5)


def term(j, slots, p, c):
    if len(set(slots)) == len(slots):
        j[tuple(sorted(slots)), tuple(sorted(p))] += sign(slots) * c


def sample(t, h, b, eps):
    top = [rng.randrange(5) for a in t if a % 2]
    letters = list(axis) * h + [0, 1] * b + [0] * eps + top
    rng.shuffle(letters)
    out = []
    for a in t:
        jet = Counter()
        w = [letters.pop() for _ in range(a // 2 + 2 - a % 2)]
        if a % 2:
            i = top.pop()
            j = rng.choice([v for v in axis if v != i])
            c = w.count(i)
            term(jet, (i,), w, 1 + w.count(j))
            if c:
                w.remove(i)
                term(jet, (j,), w + [j], -c)
        else:
            if len(set(w)) < 2:
                return sample(t, h, b, eps)
            e = w.pop()
            for k, i in enumerate(w):
                term(jet, (i, e), w[:k] + w[k + 1 :], 1)
        out.append(jet)
    assert not letters and not top
    return out


def bracket(a, b):
    # Signed substitutions on ordered inputs. The vector is first in a mixed pair.
    out = Counter()
    for (u, p), m in a.items():
        for (v, q), n in b.items():
            if len(u) == 2:
                assert len(v) == 2
                if len(set(u + v)) == 4:
                    (i,) = set(axis) - set(u + v)
                    term(out, (i,), p + q, m * n * sign(u + v + (i,)))
                continue
            i = u[0]
            for k, j in enumerate(q):
                if i == j:
                    term(out, v, p + q[:k] + q[k + 1 :], m * n)
            for k, j in enumerate(p):
                w = p[:k] + p[k + 1 :] + q
                if len(v) == 1:
                    if j == v[0]:
                        term(out, u, w, -m * n)
                else:
                    for l, e in enumerate(v):
                        if i == e:
                            term(out, v[:l] + (j,) + v[l + 1 :], w, m * n)
    return out


def expand(jet):
    entries = []
    for (u, p), m in jet.items():
        if m:
            z = m
            for n in Counter(p).values():
                z *= factorial(n)
            for v in sorted(set(permutations(p))):
                entries.append((u + v, z))
                if len(u) == 2:
                    entries.append((u[::-1] + v, -z))
    return tuple(entries)


def trial(n, b, t, q, d):
    t = tuple(sorted(t, key=lambda i: (i % 2 == 0, -i)))
    h = (q + 12 - n - sum(i % 2 for i in t)) // 2
    eps = int(n == 4)
    return t, h, b, eps


def diagram(t, h, b, eps):
    # Each determinant is an ordered collection of five slots. Two more collections
    # pair against the coefficient. Last come the matched vector slots.
    while True:
        raw = sample(t, h, b, eps)
        layout = [[-1] * (a // 2 + 2) for a in t]
        lower = [[] for _ in axis]
        upper = [[] for _ in axis]
        for k, (a, J) in enumerate(zip(t, raw)):
            entry = rng.choice(expand(J))[0]
            if a % 2:
                upper[entry[0]].append(k)
                layout[k][0] = h + 2 + k
            for j in range(a % 2, len(entry)):
                lower[entry[j]].append((k, j))
        first = rng.randrange(b + 1)
        for i, slots in enumerate(lower):
            tags = list(range(h)) + [h + 2 + u for u in upper[i]]
            if i in (0, 1):
                tags.extend([h + i] * first + [h + 1 - i] * (b - first))
            if not i:
                tags.extend([h] * eps)
            assert len(tags) == len(slots)
            rng.shuffle(tags)
            for (k, j), v in zip(slots, tags):
                layout[k][j] = v
        for a, labels in zip(t, layout):
            deriv = labels[2 - a % 2 :]
            if any(deriv.count(v) > 1 for v in range(h)):
                break
            if a % 2:
                if labels[0] in deriv:
                    break
            elif labels[0] == labels[1] and labels[0] >= h:
                break
        else:
            return tuple(tuple(g) for g in layout)


@lru_cache(None)
def young(rows, cols, deriv):
    # Exact sum of row contractions at C=e_1 wedge e_2, marker=e_1.
    def value(a, b):
        k = a.count(0)
        l = a.count(1)
        if k + l != len(a) or l != b.count(0) or k != b.count(1) + len(a) - len(b):
            return 0
        return (-1) ** l * factorial(k) * factorial(l)

    if not deriv:
        return value(rows, cols)
    z = 0
    for i, j in (deriv, deriv[::-1]):
        if i in rows and j in cols:
            a = list(rows)
            a.remove(i)
            b = list(cols)
            b.remove(j)
            z += sign((i, j)) * rows.count(i) * cols.count(j) * value(a, b)
    return z


def evaluate(G, t, h, inputs, deriv):
    # Slots are processed in fixed graph order. Use the remaining input set and
    # partial determinant masks as a memoization key.
    @lru_cache(None)
    def partial(used, mask, first, second, bound):
        k = used.bit_count()
        if k == len(t):
            return young(first, second, deriv)
        z = 0
        for i, (a, pol) in enumerate(inputs):
            if t[k] != a or (used >> i) & 1:
                continue
            sig = (-1) ** ((i - (used % (1 << i)).bit_count()) * (a % 2))
            for ind, c in pol:
                weight = sig * c
                m = list(mask)
                x, y = first, second
                values = list(bound)
                for u, r in zip(G[k], ind):
                    if u < h:
                        if m[u] & (1 << r):
                            break
                        weight *= (-1) ** ((m[u] >> r).bit_count())
                        m[u] |= 1 << r
                    elif u > h + 1:
                        slot = u - h - 2
                        if values[slot] not in (-1, r):
                            break
                        values[slot] = r
                    elif r > 1 and r not in deriv:
                        break
                    elif u == h:
                        x = x + (r,)
                    else:
                        y = y + (r,)
                else:
                    z += weight * partial(
                        used | (1 << i), tuple(m), tuple(sorted(x)), tuple(sorted(y)), tuple(values)
                    )
        return z

    result = partial(0, (0,) * h, (), (), (-1,) * sum(a % 2 for a in t))
    partial.cache_clear()
    return result


def pairing_basis(profile):
    t, h, b, eps = trial(*profile)
    size = profile[-1]
    diagrams = []
    points = []
    samples = []
    columns = []
    # Greedy two-sided pivots. No numerical inverses.
    for attempt in range(6000):
        if len(diagrams) == size:
            return diagrams, points
        G = diagram(t, h, b, eps)
        J = sample(t, h, b, eps)
        jets = list(zip(t, map(expand, J)))
        old = [evaluate(G, t, h, L, ()) for L in samples]
        col = [evaluate(g, t, h, jets, ()) for g in diagrams + [G]]
        R = Reduce()
        for j, C in enumerate(columns):
            assert R.add(dict(enumerate(C + [old[j]])))
        if R.add(dict(enumerate(col))):
            for i, c in enumerate(old):
                columns[i].append(c)
            diagrams.append(G)
            points.append(J)
            columns.append(col)
            samples.append(jets)
    raise ValueError(profile, len(diagrams))


def substitute(profile, J):
    t, h, b, eps = trial(*profile)
    expanded = list(zip(t, map(expand, J)))
    for i, a in enumerate(t):
        for j in range(i + 1, len(t)):
            new = expand(bracket(J[i], J[j]))
            if not new or a + t[j] - 1 > 5:
                continue
            sig = (-1) ** (i + j) if t[j] % 2 else (-1) ** (i + 1) if a % 2 else 1
            rest = expanded[:i] + expanded[i + 1 : j] + expanded[j + 1 :]
            yield b, (), sig, [(a + t[j] - 1, new)] + rest
        if a < 3:
            continue
        for pair in combinations(axis, 2):
            new = expand(bracket(J[i], {(pair, ()): 1}))
            if new:
                yield b + 1, pair, (-1) ** (i + 1) if a % 2 else 1, [(a - 1, new)] + expanded[
                    :i
                ] + expanded[i + 1 :]


def operators(profiles):
    basis = {}
    for p in profiles:
        basis[p] = pairing_basis(p)
    result = {}
    for n in (3, 4):
        keys = defaultdict(dict)
        dims = Counter()
        for p in profiles:
            if p[0] != n:
                continue
            t, h, b, eps = trial(*p)
            q = p[3]
            dims[q] += p[-1]
            keys[q][b, tuple(sorted(t))] = (p, t, h)
        ranks = Counter()
        fixed = Counter()
        blocks = Counter()
        ambient = Counter()
        for q in sorted(dims):
            R = Reduce()
            S = Reduce()
            for p, t, h in keys[q].values():
                for J in basis[p][1]:
                    col = Counter()
                    same = Counter()
                    for b, deriv, sig, W in substitute(p, J):
                        r = keys[q - 1].get((b, tuple(sorted(i for i, x in W))))
                        if not r:
                            continue
                        f, w, j = r
                        # Vector inputs must precede forms for the slot alternation.
                        W.sort(key=lambda e: 1 - e[0] % 2)
                        for i, G in enumerate(basis[f][0]):
                            value = sig * evaluate(G, w, j, W, deriv)
                            col[f, i] += value
                            if not deriv:
                                same[f, i] += value
                    ambient[q, p[1]] += 1
                    R.add(col)
                    blocks[q, p[1]] += S.add(same)
            ranks[q] = len(R)
            fixed[q] = len(S)
        residue = {k: d - blocks[k] - blocks[k[0] + 1, k[1]] for k, d in ambient.items()}
        assert {k: v for k, v in residue.items() if v} == (
            {(-4, 2): 1, (-3, 1): 1} if n == 4 else {}
        )
        result[n] = [[q, dims[q], fixed[q], ranks[q]] for q in sorted(dims)]
        assert all(dims[q] == ranks[q] + ranks[q + 1] for q in dims), result
    return result


if __name__ == "__main__":
    assert all(Reduce.p % i for i in range(2, 1001))
    table = planar()
    profiles, report = characters()
    incoming = operators(profiles)
    doc = (
        Path(__file__).resolve().parents[2]
        / "explore/sugra-11d-qme/curvature-coupling/weight-ten/ten.json"
    )
    for row in json.loads(doc.read_text())["rows"]:
        n = row["translations"]
        expected = [
            (q, b, d, *(t.count(i) for i in range(2, 8))) for r, b, t, q, d in profiles if r == n
        ]
        assert sorted(expected) == sorted(map(tuple, row["profiles"]))
        assert [[q, d, r] for q, d, _, r in incoming[n]] == [a for a in row["counts"] if a[1]]
    print(
        json.dumps(dict(prime=Reduce.p, planar=table, origin=report, incoming=incoming), indent=2)
    )
