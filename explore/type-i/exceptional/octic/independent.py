"""Independent projection using a wave-by-wave Grassmann expansion."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, groupby, permutations, product
from math import factorial, prod


def sign(p):
    return (-1) ** sum(a > b for a, b in combinations(p, 2))


# Evaluate projection by averaging over ordered columns, normalized by row factorials.
def matrix_key(h, t):
    return 6 ** (2 * h + t) if max(h, t) < 2 else 0


def projector():
    out = Counter()
    for s in product(tuple(permutations(range(3))), repeat=5):
        matrix = Counter((h, t) for p in s for h, t in enumerate(p))
        value = prod(sign(p) for p in s) * prod(factorial(n) for n in matrix.values())
        out[sum(matrix_key(h, t) for h, t in matrix.elements())] += value
    return out


PROJ = projector()
W = tuple(((j, d),) for j in range(5) for d in (1, 1, -2))
W2 = (
    tuple(
        tuple((i, u) for i, u in enumerate(w) if u)
        for w in ((0, 0), (1, -1), (1, 1), (-1, 0), (1, -3), (-2, 3))
    )
    + W[6:]
)


def assign(waves, classes):
    @cache
    def go(k, counts, filled):
        if k == 15:
            return {0: 1}
        if k % 3 == 0 and k >= 6:
            done = (1 << (k // 3)) - 1
            want = done * 1057
            if filled != want:
                return {}
        out = Counter()
        for ind, (row, bits) in enumerate(classes):
            count = counts[ind]
            if not count:
                continue
            s = count * (-1) ** sum(
                n * (1 + len(bits & b))
                for n, (_, b) in zip(counts[:ind], classes[:ind])
            )
            available = counts[:ind] + (count - 1,) + counts[ind + 1 :]
            for axes in product(waves[k], repeat=len(bits)):
                m = filled
                val = s
                for determinant, (axis, component) in zip(sorted(bits), axes):
                    spot = 1 << (5 * determinant + axis)
                    if m & spot:
                        break
                    greater = (m >> (determinant * 5)) & (31 ^ (2 ** (axis + 1) - 1))
                    val *= component * (-1) ** greater.bit_count()
                    m |= spot
                else:
                    add = matrix_key(row, k % 3)
                    for key, b in go(k + 1, available, m).items():
                        out[add + key] += val * b
        return dict(out)

    return go


@cache
def evaluate(classes):
    unique = tuple(c for c, n in classes)
    counts = tuple(n for c, n in classes)
    if any(n > 1 and len(c[1]) % 2 == 0 for c, n in classes):
        return 0, 0

    def one(w):
        go = assign(w, unique)
        result = sum(PROJ[key] * v for key, v in go(0, counts, 0).items())
        go.cache_clear()
        return Q(result, 120**3)

    return one(W), one(W2)


def score(C, R):
    if any(len(set(g)) < 5 for g in R):
        return 0, 0
    # group identical classes. Keep the permutation and determinant orientations.
    labels = [
        (h, frozenset(i for i, g in enumerate(R) if j in g)) for j, h in enumerate(C)
    ]
    order = sorted(range(15), key=lambda j: (C[j], tuple(labels[j][1])))
    classes = tuple(
        (key, len(list(group))) for key, group in groupby(labels[j] for j in order)
    )
    factor = sign(order) * prod(sign([order.index(j) for j in row]) for row in R)
    return tuple(factor * v for v in evaluate(classes))


def disk_templates():
    c = (0,) * 5 + (1,) * 5 + (2,) * 5
    first = tuple(range(5))
    xx = tuple(range(5, 10))
    yy = tuple(range(10, 15))
    return tuple(
        score(c, (first, (j,) + xx[1:], (k,) + yy[1:]))
        for j, k in [(5, 10), (0, 10), (5, 0), (0, 1), (0, 0)]
    )


def marked_endpoint():
    # Pick the unpaired arm k. The remaining arms carry x and y.
    # All 5 derivative choices give the same sign after moving the hit
    # to the first derivative. The colour convention orders arms A,B.
    weights = [[0, 0] for _ in range(3)]
    for i, j, k in permutations(range(3)):
        order = sign((i, j, k))
        # A,C is the independent arm basis. B=-A-C, so its first
        # ordered minor (A,B) is negative; compare in the A,B convention.
        undiff = (15 + k, 10, 11, 12, 13, 14, 8, 15 + i, 9, 15 + j)
        diff = (10, 15 + k, 11, 12, 13, 14, 8, 15 + i, 9, 15 + j)
        weights[k][0] += order * sign(undiff)
        weights[k][1] += 5 * order * sign(diff)
    assert weights == [[2, -10]] * 3
    print("spectator and derivative", weights)
    # Sum the three incident covectors by the marked-site conservation law.
    a, b = weights[0]
    return [(10, 3 * a - b), (8, -b), (9, -b)]


def graph(shape):
    sets = []
    for r in shape:
        first = sum(len(t) for t in sets)
        sets.append(tuple(range(first, first + r - 1)))
    edges = [e for p in sets for e in zip((8,) + p, p + (9,))]
    incidence = [[int(u == i) - int(v == i) for u, v in edges] for i in [8, *range(8)]]
    a, b, c = shape
    matrix = incidence + [[1] * a + [-1] * b + [0] * c, [0] * a + [1] * b + [-1] * c]

    @cache
    def det(cols):
        if not cols:
            return 1
        row = matrix[len(cols) - 1]
        return sum(
            (-1) ** (len(cols) - 1 - j) * row[k] * det(cols[:j] + cols[j + 1 :])
            for j, k in enumerate(cols)
            if row[k]
        )

    d = det(tuple(range(11)))
    assert abs(d) == a * b + b * c + c * a
    local = []
    ordered = [8, *range(8), 9]
    for u in ordered:
        if u < 8:
            local.append(u)
        local.extend(
            20 + 2 * e + k
            for e, edge in enumerate(edges)
            for k, v in enumerate(edge)
            if v == u
        )
    heat = Q(
        (1 if d > 0 else -1) * prod(factorial(5 - k) for k in shape),
        factorial(6) * prod(factorial(k - 1) for k in shape),
    )
    return sets, heat, sign(local)


def theta(shape, orientation, endpoint):
    paths, heat, wick = graph(shape)
    arms = tuple(h for h, path in enumerate(paths) for i in path)
    weights = [
        Q(r - j, r) if orientation else Q(-j, r) for r in shape for j in range(1, r)
    ]
    total = [Q(0), Q(0)]
    # Arm B = -A-C in the adjoint variables and +(A+C) in Q.
    allowed = tuple(
        s
        for s in product((1, 2), repeat=8)
        if s.count(1) == 4
        and all(c in ((1,), (1, 2), (2,))[h] for h, c in zip(arms, s))
    )
    for cp, kp in product(allowed, repeat=2):
        colours = cp + (1, 2) + (0,) * 5
        U = tuple(i for i, c in enumerate(kp) if c == 1)
        V = tuple(i for i, c in enumerate(kp) if c == 2)
        eps = sign(kp) * (-1) ** len(paths[1])
        for u, v in product(V, U):
            for h, factor in endpoint:
                s = score(colours, ((h, 11, 12, 13, 14), (u,) + U, (v,) + V))
                for i in (0, 1):
                    total[i] += eps * weights[u] * weights[v] * factor * s[i]
    scale = Q(heat * wick, 86400 * prod(factorial(n) for n in Counter(shape).values()))
    return heat, wick, tuple(a * scale for a in total)


def check():
    # Dirichlet E[t_i t_j] = (1+[i=j])/42. Evaluate all corners and pairs.
    endpoint = marked_endpoint()
    template = disk_templates()
    print(template)
    disk = []
    for i in (0, 1):
        val = Q(0)
        for j, k in product(range(6), repeat=2):
            left = set(range(j))
            right = set(range(k, 5))
            common = len(left & right)
            row = template[0][i] - 5 * (
                len(left) * template[1][i] + len(right) * template[2][i]
            )
            row += 25 * (
                (len(left) * len(right) - common) * template[3][i]
                + common * template[4][i]
            )
            val += row * Q(1 + int(j == k), 42)
        disk.append(val)
    print("wheel", disk)
    total = [Q(0), Q(0)]
    for shape in combinations(range(1, 8), 3):
        n, m, t = (a - i for i, a in enumerate(shape))
        if n + m + t != 11:
            continue
        sch = (n, m, t)
        x = theta(sch, True, endpoint)
        y = theta(sch, False, endpoint)
        assert x == y
        print("theta", sch, x, flush=True)
        for i in (0, 1):
            total[i] += x[-1][i]
    assert total == [Q(35, 3), Q(7, 24)]
    assert disk == [-38900736000, 72576000]
    assert total[0] + 536 * total[1] == 168 and disk[0] + 536 * disk[1] == 0
    print("combined", total, total[0] + 536 * total[1], disk[0] + 536 * disk[1])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
