"""Normal Hamiltonian modes at a distinct resonance."""

from collections import Counter, defaultdict
from itertools import combinations
from math import comb, gcd


def support(n, r):
    modes = [
        (i, d - i)
        for d in range(3, 2 * r + 3)
        for i in range(d + 1)
        if (2 * i - d) % n == 0
    ]
    weights = [i + j - 2 for i, j in modes]
    charge = [(i - j) // n for i, j in modes]
    occ = [0] * len(modes)

    def descend(u, left, q, last):
        if not left:
            if q == 0:
                yield tuple(occ[: last + 1])
            return
        for v in range(u, len(modes)):
            if weights[v] > left:
                break
            # Other charges satisfy |q|*(n-2) <= weight.
            total = q + charge[v]
            if abs(total) * (n - 2) > left - weights[v]:
                continue
            occ[v] += 1
            yield from descend(v, left - weights[v], total, v)
            occ[v] -= 1

    occupied = list(descend(0, 2 * r, 0, -1))
    return modes, weights, charge, occupied


def dimensions(n, r, max_h):
    _modes, _weights, q, occupied = support(n, r)
    dims = [Counter() for _ in range(max_h + 1)]
    toric = Counter()
    for occ in occupied:
        indices = [i for i, k in enumerate(occ) if k]
        length = sum(occ)
        for h in range(1, len(dims)):
            k = comb(len(indices) - 1, h - 1)
            dims[h][length] += k
            if all(not q[i] for i in indices):
                toric[h] += k
    ranks = [0]
    for h in range(1, max_h + 1):
        ranks.append(sum(dims[h].values()) - toric[h] - ranks[-1])
    return dims, toric, ranks


def split_table(modes):
    index = {pair: u for u, pair in enumerate(modes)}
    blocks = [[] for _ in modes]
    for i, j in combinations(range(len(modes)), 2):
        a, b = modes[i]
        c, d = modes[j]
        coeff = a * d - b * c
        k = index.get((a + c - 1, b + d - 1))
        if coeff and k is not None:
            assert i < j < k
            blocks[k].append((i, j, coeff))
    return blocks


def sgn(mask, u):
    return (-1) ** (mask & ((1 << u) - 1)).bit_count()


def terms(occ, indices, h, weights, blocks):
    for subset in combinations(indices[1:], h - 1):
        base = sum(1 << i for i in subset)
        out = Counter()
        for u in indices:
            if base >> u & 1:
                continue
            factor = weights[u] * occ[u] * sgn(base, u)
            mask = base | (1 << u)
            for k in indices:
                occupied = mask >> k & 1
                for i, j, c in blocks[k]:
                    m = list(occ)
                    m[i] += 1
                    m[j] += 1
                    m[k] -= 1
                    while m[-1] == 0:
                        m.pop()
                    m = tuple(m)
                    lower = 1 << min(i, indices[0])
                    if occupied and not (mask >> i & 1 or mask >> j & 1):
                        new = mask ^ (1 << k) ^ (1 << i) ^ (1 << j)
                        if new & lower:
                            out[m, new] -= (
                                c * factor * sgn(mask, k) * sgn(mask, j) * sgn(mask, i)
                            )
                    if occ[k] > occupied:
                        mult = c * factor * (occ[k] - occupied)
                        if not mask >> i & 1 and (mask | (1 << i)) & lower:
                            out[m, mask | (1 << i)] -= mult * sgn(mask, i)
                        if not mask >> j & 1 and (mask | (1 << j)) & lower:
                            out[m, mask | (1 << j)] += mult * sgn(mask, j)
        yield out


def rank(sources, h, weights, blocks, prime):
    rows = {}
    for occ, indices in sources:
        for col in terms(occ, indices, h, weights, blocks):
            while col:
                pivot = max(col)
                value = col.pop(pivot) % prime
                if not value:
                    continue
                if pivot not in rows:
                    inv = pow(value, -1, prime)
                    rows[pivot] = {
                        key: v * inv % prime for key, v in col.items() if v % prime
                    }
                    break
                for key, v in rows[pivot].items():
                    col[key] -= value * v
    return len(rows)


def check(n, r, h, prime=1009, verbose=False):
    dims, _toric, generic = dimensions(n, r, h + 1)
    modes, weights, _q, occupied = support(n, r)
    blocks = split_table(modes)
    sources = defaultdict(list)
    for occ in occupied:
        indices = [i for i, k in enumerate(occ) if k]
        if len(indices) >= h:
            sources[sum(occ)].append((occ, indices))
    total = 0
    for m, cols in sorted(sources.items()):
        target = dims[h + 1][m + 1]
        if not target:
            continue
        k = rank(cols, h, weights, blocks, prime)
        total += k
        if verbose:
            print(m, dims[h][m], target, k, flush=True)
    print(
        "N R h",
        n,
        r,
        h,
        "generic",
        generic[h],
        "special",
        total,
        "possible torsion",
        generic[h] - total,
        flush=True,
    )
    assert total <= generic[h]
    return total, generic[h]


def candidates(n):
    frames = {sum(word) for j in range(5) for word in combinations((3, 5, 7, 9), j)}
    allowed = {a for a in frames if a < 12 or 22 - a in (-2, 5, 7, 14)}
    assert allowed == {0, 3, 5, 7, 8, 9, 10, 15, 17, 24}
    for r, planar in ((4, (9,)), (7, (7,)), (11, (0, 4, 7)), (12, (2,))):
        if n > r + 2:
            continue
        dims, t, _ = dimensions(n, r, 2 * r)
        for h in range(1, 2 * r):
            if sum(dims[h + 1].values()) == t[h + 1]:
                continue
            frames_here = [
                6 + 2 * r - h - j for j in planar if 6 + 2 * r - h - j in allowed
            ]
            if frames_here:
                yield r, h, frames_here


def lift():
    # For a resonance (N-l,-N,l), monomials p^i q^j lift with exponent
    # k=((N-l)i+l j)/N in y^2.  A Hamiltonian derivative removes one.
    for n in range(3, 15):
        count = 0
        for ell in range(1, n):
            if gcd(n, ell) != 1:
                continue
            modes = []
            for degree in range(3, 27):
                for i in range(degree + 1):
                    j = degree - i
                    k, rem = divmod((n - ell) * i + ell * j, n)
                    assert bool(rem) == bool((i - j) % n)
                    if rem:
                        continue
                    assert k >= 1
                    modes.append((i, j, k))
            for (i, j, k), (u, v, w) in combinations(modes, 2):
                if i * v - j * u == 0:
                    continue
                assert (n - ell) * (i + u - 1) + ell * (j + v - 1) == n * (k + w - 1)
                assert (k - 1) + (w - 1) == (k + w - 1) - 1
                count += 1
        print("N", n, "nonzero lifted brackets", count)


def main():
    if not __debug__:
        raise RuntimeError("Assertions are required")
    lift()
    for n in range(4, 15):
        cases = list(candidates(n))
        print("N", n, "(R, h, frame degrees)", cases)
        if n >= 9:
            assert not cases
        for r, h, _ in cases:
            special, generic = check(n, r, h)
            assert special == generic
    print("N 3 candidates", list(candidates(3)))
    print("N 3 lowest candidate, no constant-rank claim")
    check(3, 4, 2, verbose=True)


if __name__ == "__main__":
    main()
