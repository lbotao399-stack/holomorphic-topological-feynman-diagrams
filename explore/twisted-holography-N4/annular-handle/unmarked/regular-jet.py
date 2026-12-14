"""Finite checks for the charge bound in regular-jet.md, Python standard library."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import json
from math import comb, factorial, prod


def tidy(z):
    return {k: v for k, v in z.items() if v}


def addto(target, source, scale=1):
    for term, value in source.items():
        target[term] = target.get(term, 0) + value * scale


def roots(colors, cutoff):
    """All torus-balanced slice monomials and the full relative classical differential."""
    indices = range(colors)
    eigen = [i * i + i for i in indices]
    vandermonde = prod(y - x for x in eigen for y in eigen if y > x)
    labels = [
        (x, y, s, i, j)
        for x, y, s in product(range(cutoff + 1), range(cutoff + 1), range(8))
        if 1 <= x + y + (s & 6).bit_count() <= cutoff
        for i, j in product(indices, repeat=2)
    ]
    labels.sort(key=lambda z: z[0] + z[1] + (z[2] & 6).bit_count())
    id_for = {label: k for k, label in enumerate(labels)}
    odd = [(1 + s.bit_count()) % 2 for x, y, s, i, j in labels]
    weight = [x + y + (s & 6).bit_count() for x, y, s, i, j in labels]
    differences = [eigen[i] - eigen[j] for x, y, s, i, j in labels]
    flow = [
        (colors + cutoff + 1) ** i - (colors + cutoff + 1) ** j
        for x, y, s, i, j in labels
    ]

    def canonical(monomial):
        odds = [i for i in monomial if odd[i]]
        if len(set(odds)) < len(odds):
            return (), 0
        return tuple(sorted(monomial)), (-1) ** sum(
            a > b for i, a in enumerate(odds) for b in odds[i + 1 :]
        )

    # Build d from the product C*C with theta variables moved to the left.
    letter_d = []
    for x, y, s, i, j in labels:
        out = Counter()
        for a, b, t, k in product(range(x + 1), range(y + 1), range(8), indices):
            if t & ~s:
                continue
            u = s ^ t
            inversions = sum(
                ((t >> r) & 1) * (u & ((1 << r) - 1)).bit_count() for r in range(3)
            )
            scalar = (
                (-1)
                ** (s.bit_count() + inversions + (1 + t.bit_count()) * u.bit_count())
                * comb(x, a)
                * comb(y, b)
            )
            pair = []
            for c, e, mask, row, col in [(a, b, t, i, k), (x - a, y - b, u, k, j)]:
                if c == e == 0 and mask in (0, 1):
                    scalar *= eigen[row] if mask == 1 and row == col else 0
                else:
                    pair.append(id_for[c, e, mask, row, col])
            if scalar:
                mon, sign = canonical(pair)
                out[mon] += sign * scalar
        letter_d.append(tidy(out))
    back = {}
    for key, index in id_for.items():
        x, y, s, i, j = key
        if s & 1 and i != j:
            source = id_for[x, y, s ^ 1, i, j]
            c = (-1) ** s.bit_count() * differences[index]
            assert letter_d[index][(source,)] == c
            back[source] = (index, F(1, c))

    @lru_cache(maxsize=4096)
    def delta(m):
        out = Counter()
        sign = 1
        for pos, index in enumerate(m):
            for w, c in letter_d[index].items():
                dest, parity = canonical(m[:pos] + w + m[pos + 1 :])
                out[dest] += sign * c * parity
            sign *= (-1) ** odd[index]
        return tidy(out)

    def contraction(m):
        count = sum(bool(differences[i]) for i in m)
        assert count
        out = Counter()
        sign = 1
        for pos, index in enumerate(m):
            if index in back:
                w, c = back[index]
                dest, parity = canonical(m[:pos] + (w,) + m[pos + 1 :])
                out[dest] += sign * c * parity / count
            sign *= (-1) ** odd[index]
        return tidy(out)

    @lru_cache(maxsize=4096)
    def homotopy(m):
        out = contraction(m)
        work = Counter()
        for mon, c in out.items():
            for dest, value in delta(mon).items():
                if len(dest) > len(mon):
                    work[dest] -= c * value
        for mon, c in tidy(work).items():
            addto(out, homotopy(mon), c)
        return tidy(out)

    def balanced(left, lo=0, balance=0, m=()):
        if not left:
            if not balance:
                yield m
            return
        for k in range(lo, len(labels)):
            if weight[k] > left:
                break
            yield from balanced(
                left - weight[k], k + odd[k], balance + flow[k], m + (k,)
            )

    counts = []
    for degree in range(1, cutoff + 1):
        stats = Counter()
        for m in balanced(degree):
            stats["balanced"] += 1
            d2 = Counter()
            for dest, c in delta(m).items():
                addto(d2, delta(dest), c)
            assert not tidy(d2)
            if not any(differences[i] for i in m):
                assert all(any(differences[j] for j in dest) for dest in delta(m))
                continue
            stats["off_diagonal"] += 1
            check = Counter()
            for dest, c in homotopy(m).items():
                stats["homotopy_terms"] += 1
                depth = 1 + len(dest) - len(m)
                stats["max_depth"] = max(stats["max_depth"], depth)
                # r-by-r homotopy contributes one Euler divisor <= W per step.
                assert (c * (vandermonde * factorial(degree)) ** depth).denominator == 1
                addto(check, delta(dest), c)
            for dest, c in delta(m).items():
                addto(check, homotopy(dest), c)
            assert tidy(check) == {m: 1}
        counts.append(dict(weight=degree, **stats))
    delta.cache_clear()
    homotopy.cache_clear()
    return counts


def shift_checks(cutoff):
    """Traceless two-color raw jets and simultaneous shifts. Variables t,v,x,u,b.

    t is the eigenvalue, v counts positive letters, x is tangent displacement,
    u denotes a raw infinitesimal shift and b an independent generator shift.
    Tr(A^2)/2 and Tr(AB)/2 solve as sqrt and inverse sqrt.
    """

    def mul(f, g):
        z = Counter()
        for (a, r, x, u, b), c in f.items():
            for (aa, rr, xx, uu, bb), d in g.items():
                if x + xx + u + uu + b + bb <= cutoff:
                    z[a + aa, r + rr, x + xx, u + uu, b + bb] += c * d
        return tidy(z)

    def mono(a=0, r=0, x=0, u=0, b=0):
        return {(a, r, x, u, b): 1}

    def sum_scaled(*terms):
        z = Counter()
        for scale, f in terms:
            addto(z, f, scale)
        return tidy(z)

    # sl2 traceless matrices (a,b,c) represent [[a,b],[c,-a]].
    def pairing(M, N):
        return sum_scaled(
            (1, mul(M[0], N[0])), (F(1, 2), mul(M[1], N[2])), (F(1, 2), mul(M[2], N[1]))
        )

    def fields(seed, is_A, is_variation):
        z = []
        for i in range(3):
            terms = {}
            for j in range(cutoff + 1):
                if is_A and not j and not is_variation:
                    if i == 0:
                        terms[1, 0, 0, 0, 0] = 1
                    continue
                value = (seed + 3 * i + 2 * j + i * j + 1) % 11 - 5
                if value:
                    terms[0, int(not is_variation), j, int(is_variation), 0] = value
            z.append(terms)
        return z

    stats = Counter()
    for seed in (1, 3, 5):
        A, B = fields(seed, True, False), fields(seed + 2, False, False)
        dA, dB = fields(seed + 4, True, True), fields(seed + 5, False, True)
        independent = {(0, 0, j, 0, 1): j + 2 for j in range(cutoff)}
        S = sum_scaled((1, pairing(A, A)), (2, pairing(A, dA)), (1, independent))
        G = sum_scaled(
            (1, pairing(A, B)),
            (1, pairing(dA, B)),
            (1, pairing(A, dB)),
            (-2, independent),
        )
        H = mul(mono(-2), sum_scaled((1, S), (-1, mono(2))))
        root, recip = Counter(), Counter()
        c, d, power = 1, 1, mono()
        for j in range(cutoff + 1):
            addto(root, mul(mono(1), power), c)
            addto(recip, mul(mono(-1), power), d)
            c *= F(1 - 2 * j, 2 * (j + 1))
            d *= F(-1 - 2 * j, 2 * (j + 1))
            power = mul(power, H)
        root = tidy(root)
        zB = mul(tidy(recip), G)
        assert mul(root, root) == S and mul(zB, root) == G
        for poly in (root, zB):
            for a, r, x, u, b in poly:
                if x == u == b == 0 and poly is root:
                    continue
                stats["terms"] += 1
                stats["mixed_terms"] += bool(u and b)
                assert -a - r <= u + 2 * b - 1
                stats["equalities"] += -a - r == u + 2 * b - 1
        # Negative pole exponents are essential in the discriminant estimate.
        disc = mono()
        for L in range(1, cutoff + 1):
            disc = mul(disc, S)
            at_zero = {k: c for k, c in disc.items() if k[2] == 0}
            for a, r, x, u, b in at_zero:
                assert -a - r <= -2 * L + u + 2 * b
                stats["discriminant_terms"] += 1
    return dict(cutoff=cutoff, **stats)


def forests(depth):
    """Generate cubic product forests as multisets of rooted trees."""
    # A tree is encoded by its two outward subtrees, or terminals 'A' and 'B'.
    trees = [["A", "B"]]
    for order in range(1, depth + 1):
        words = {
            "(" + "".join(sorted([u, v])) + ")"
            for m in range(order)
            for u, v in product(trees[m], trees[order - m - 1])
            if not (u == v and u in ("A", "B"))
        }
        trees.append(sorted(words))

    def multisets(order, minimum=(1, 0)):
        if not order:
            yield ()
        for j in range(minimum[0], order + 1):
            for offset, word in enumerate(trees[j]):
                if (j, offset) >= minimum:
                    for w in multisets(order - j, (j, offset)):
                        yield (word,) + w

    def root_partitions(hits):
        # Derivatives on older polynomial outputs are singles distinguished by 0.
        if not hits:
            yield ()
            return
        for pattern in root_partitions(hits - 1):
            yield pattern + (0,)
            yield pattern + (1,)
            for i, x in enumerate(pattern):
                if x:
                    yield pattern[:i] + (x + 1,) + pattern[i + 1 :]

    out = []
    for j in range(1, depth + 1):
        census = Counter()
        for forest in multisets(j):
            count_b = sum(t.count("B") for t in forest)
            count_a = sum(t.count("A") for t in forest)
            assert 1 <= count_b <= j and 1 <= count_a <= j
            assert count_a + count_b == j + len(forest)
            census[count_b] += 1
        profiles = 0
        for hits in census:
            for pattern in root_partitions(hits):
                cost = 2 + sum(1 if r <= 1 else 2 for r in pattern) - 2
                assert cost <= j
                profiles += 1
        out.append(
            dict(
                order=j,
                total=sum(census.values()),
                root_hits=dict(census),
                hit_patterns=profiles,
            )
        )
    assert [row["total"] for row in out] == [1, 3, 8, 23, 65, 194, 576][:depth]
    return out


def matmul(A, B):
    return [[sum(u * v for u, v in zip(row, col)) for col in zip(*B)] for row in A]


def multiply(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            out[i + j] += u * v
    return out


def rank_checks(n, cutoff):
    """Check the Jordan residue cancellation and the all-rank lower bound."""
    c = -sum(2 * n * j for j in range(1, n - 1)) // n
    other = [c + 2 * n * j for j in range(1, n - 1)]
    eig = [c, c] + other
    assert sum(eig) == 0

    def eye(d):
        return [[int(i == j) * d for j in range(n)] for i in range(n)]

    A = [
        [eig[i] * int(i == j) + int((i, j) == (0, 1)) for j in range(n)]
        for i in range(n)
    ]

    def difference(l):
        return [
            [a - l * int(i == j) for j, a in enumerate(row)] for i, row in enumerate(A)
        ]

    spectral = []
    for i in range(n):
        M = eye(
            (-1) ** i
            * prod(
                eig[j] - eig[k]
                for j in range(n)
                for k in range(j + 1, n)
                if i not in (j, k)
            )
        )
        for j in range(n):
            if j != i:
                M = matmul(M, difference(eig[j]))
        spectral.append(M)
    assert spectral[0][0][1] != 0 and all(M == eye(0) for M in spectral[2:])
    assert spectral[0] == [[-v for v in row] for row in spectral[1]]
    # P E_ij P = tr(P E_ij) P for every matrix unit, hence for every word.
    P = spectral[0]
    for i, j, k, l in product(range(n), repeat=4):
        assert P[k][i] * P[j][l] == P[j][i] * P[k][l]
    for step in [1, 2, 3]:
        lam = [c - step, c + step] + other
        B = [F(1, prod(a - b for b in lam if b != a)) for a in lam]
        for p in range(n):
            assert sum(a**p * v for a, v in zip(lam, B)) == int(p == n - 1)

    # Expand the rational function in s=sqrt(t), then use (2s)^-1 d/ds.
    def square_reciprocal(coeff):
        den = multiply(coeff, coeff)
        series = [F(1, den[0])]
        for j in range(1, 2 * cutoff + 1):
            series.append(
                -sum(den[i] * series[j - i] for i in range(1, min(len(den), j + 1)))
                / den[0]
            )
        return series

    trace = Counter()
    for sign in (1, -1):
        den = [2 * sign]
        for a in other:
            den = multiply(den, [c - a, sign])
        for i, v in enumerate(square_reciprocal(den)):
            trace[i - 2] += v
    for a in other:
        d = prod(a - b for b in other if a != b)
        for i, v in enumerate(square_reciprocal([d * (a - c) ** 2, 0, -d])):
            if i <= 2 * cutoff - 2:
                trace[i] += v
    trace = tidy(trace)
    assert all(p % 2 == 0 for p in trace)
    residue = F(1, 2 * prod((c - a) ** 2 for a in other))
    for W in range(2, cutoff + 1):
        assert min(trace) == -2 * (W - 1)
        assert trace[min(trace)] == (-1) ** (W - 2) * factorial(W - 2) * residue
        trace = tidy({i - 2: v * F(i, 2) for i, v in trace.items()})
    return dict(
        colors=n, unit_entries=n**4, weights_checked=cutoff - 1, residue=str(residue)
    )


def exponents(maximum):
    stats = Counter()
    for w in range(1, maximum + 1):
        count = 0
        for mask in range(8):
            a = w - (mask & 6).bit_count()
            if a >= 0:
                count += a + 1
        assert count == 8 * w
        for r in range(2, w + 1):
            for start in range(min(r, w // 2) + 1):
                L = w - int(r > start)
                for k in range(start + 1):
                    cost = -2 * L - r + start - k
                    assert cost + 2 * w <= 1
                    assert cost + 1 + 2 * w <= 2
                    stats["levels"] += 1
                    stats["last_residue_case"] += cost + 1 + 2 * w == 2
        stats["weights"] += 1
    return dict(stats)


if __name__ == "__main__":
    print(
        json.dumps(
            {
                "classical_relative": {n: roots(n, w) for n, w in [(2, 4), (3, 3)]},
                "raw_and_independent_shifts": shift_checks(8),
                "right_association": forests(7),
                "collision_and_poles": [rank_checks(n, 24) for n in range(2, 13)],
                "descent": exponents(64),
            },
            indent=2,
            sort_keys=True,
        )
    )
