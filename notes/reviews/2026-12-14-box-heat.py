"""Open and closed heat normalizations in the flat polarized rank-four coefficient."""

from fractions import Fraction as Q
from itertools import permutations, combinations, product
import json
from flint import fmpz_mpoly_ctx


def sign(p):
    return (-1) ** sum(a > b for a, b in combinations(p, 2))


def cross(a, b):
    return (-1) ** sum(
        (b & ((1 << i) - 1)).bit_count() for i in range(a.bit_length()) if (a >> i) & 1
    )


def wedge(u, v):
    w = {}
    for a, x in u.items():
        for b, y in v.items():
            if a & b:
                continue
            k = a + b
            w[k] = w.get(k, 0) + x * y * cross(a, b)
    return {k: v for k, v in w.items() if v}


def edge(e, omit=None, origin=3):
    v = {0: 1} if omit is None else {0: (-1) ** omit}
    for i in range(3):
        if i == omit:
            continue
        v = wedge(
            v,
            {
                1 << (3 * j + i): t
                for j, t in [(e, 1), ((e + 1) % 4, -1)]
                if j != origin
            },
        )
    return v


def multiply(a, b):
    return [[sum(x * y for x, y in zip(r, c)) for c in zip(*b)] for r in a]


def transpose(a):
    return [list(c) for c in zip(*a)]


def slots():
    E = range(8)
    g = [[int(i + j == 7) * cross(i, j) for j in E] for i in E]
    K = [[-v for v in row] for row in g]

    def tensor(M, odd=0):
        return {
            i
            + j
            * 8: (-1)
            ** (
                (i.bit_count() + 1) * j.bit_count()
                + odd * (i.bit_count() + j.bit_count())
            )
            * M[i][j]
            for i in E
            for j in E
            if M[i][j]
        }

    assert tensor(K, 1) == edge(0, origin=2)
    for r in range(3):
        h = [
            [
                (
                    (-1) ** ((j & ((1 << r) - 1)).bit_count())
                    if j == (i | (1 << r)) and j != i
                    else 0
                )
                for j in E
            ]
            for i in E
        ]
        P = [
            [(-1) ** i.bit_count() * v for v in row]
            for i, row in enumerate(multiply(h, g))
        ]
        assert tensor(P) == edge(0, r, 2)
        assert transpose(P) == [
            [(-1) ** i.bit_count() * x for x in row] for i, row in enumerate(P)
        ]  # opposite derivatives
        for s in range(3):
            d = [
                [
                    (
                        (-1) ** ((i & ((1 << s) - 1)).bit_count())
                        if i == (j | (1 << s)) and j != i
                        else 0
                    )
                    for j in E
                ]
                for i in E
            ]
            dP = multiply(d, P)
            Pd = multiply(P, transpose(d))
            # d on the head differentiates the opposite difference.
            for i, j in product(E, repeat=2):
                v = (-1) ** i.bit_count() * dP[i][j] + (-1) ** (
                    i.bit_count() + j.bit_count()
                ) * Pd[i][j]
                assert v == (r == s) * K[i][j]
    return 3 * 3 * 8 * 8


def unshifted_masks(r):
    for i in range(8):
        j = 7 - i
        if r is None:
            yield (i, j, -cross(i, j))
        elif not (i >> r) & 1:
            yield (
                i,
                j - (1 << r),
                (-1) ** (i.bit_count() + r) * cross(i, j - (1 << r)),
            )


def physical():
    # No total-odd shortcuts. Local top form at each vertex, followed
    # by removal of shifted coefficient slots in tail-head order.
    count = 0
    n = 0
    for pos in product(range(4), repeat=3):
        ext = tuple(sum(1 << i for i, j in enumerate(pos) if j == k) for k in range(4))
        common = sign(pos)
        for box in [False, True]:
            local = (
                [[i, 5 + 2 * ((i - 1) % 4), 4 + 2 * i] for i in range(4)]
                if box
                else [[4, 0, 1], [5, 2, 3]]
            )
            word = sum(local, [])
            for j in range(4 if box else 1):
                for dirs in product(range(3), repeat=3 if box else 0):
                    m = list(dirs)
                    m.insert(j, None)
                    v = 0
                    for disjoint in product(*(tuple(unshifted_masks(r)) for r in m)):
                        flags = list(ext)
                        val = 1
                        for i, l, w in disjoint:
                            flags.extend([i, l])
                            val *= w
                        for vertex in local:
                            a, b, c = [flags[k] for k in vertex]
                            if a & b or b & c or a & c or (a | b | c) != 7:
                                break
                            val *= cross(a, b) * cross(a | b, c)
                            val *= (-1) ** (
                                (a.bit_count() + 1) * (b.bit_count() + c.bit_count())
                                + (b.bit_count() + 1) * c.bit_count()
                            )
                        else:
                            val *= (-1) ** sum(
                                (flags[i].bit_count() + 1) * (flags[k].bit_count() + 1)
                                for i, k in combinations(word, 2)
                                if (i < 4, i) > (k < 4, k)
                            )
                            v += val
                            n += 1
                    scalar = (
                        (-1) ** (j + 1) * sign(dirs) * int(len(set(dirs)) == 3)
                        if box
                        else 1
                    )
                    assert v == scalar * common * (-1) ** sum(
                        (a.bit_count() + 1) * b.bit_count()
                        for a, b in combinations(ext, 2)
                    ), (pos, j, dirs, v)
                    count += 1
    return count, n


def det(a, b, c):
    return sum(sign(p) * a[p[0]] * b[p[1]] * c[p[2]] for p in permutations(range(3)))


def exterior():
    for j, p in product(range(4), product(range(3), repeat=3)):
        w = {0: 1}
        h = iter(p)
        for e in range(4):
            w = wedge(w, edge(e, None if e == j else next(h)))
        d = 0 if len(set(p)) < 3 else sign(p)
        assert w.get(511, 0) == (-1) ** j * d
    return 4 * 27


def polarized():
    R = fmpz_mpoly_ctx.get(
        tuple("x" + str(i) for i in range(4)) + tuple("p" + str(i) for i in range(12))
    )
    x = R.gens()[:4]
    p0 = R.gens()[4:]
    p = [p0[3 * i : 3 * i + 3] for i in range(4)]
    area = det(*p[:3])
    jets = sum((-1) ** (3 - i) * det(*(p[:i] + p[i + 1 :])) for i in range(4))
    adj = {}
    paired = {}
    total = sum(x)
    box = tree = Q()
    for perm in permutations(range(4)):
        w = [p[i] for i in perm]
        # All external flags precede the edge pairs in tail,head order.
        square = sign(
            [a for j in range(4) for a in [perm[j], 5 + 2 * ((j - 1) % 4), 4 + 2 * j]]
        )
        exchange = sign([4, *perm[:2], 5, *perm[2:]])
        q = perm.index(0)
        order = perm[q:] + perm[:q]
        label = min(order[1:], order[:0:-1])
        s = [tuple(map(sum, zip(*w[: j + 1]))) for j in range(3)] + [(0, 0, 0)]
        h = [sum(a * b for a, b in zip(x, z)) for z in zip(*s)]
        y = [tuple(a * total - b for a, b in zip(z, h)) for z in s]
        for j in range(4):
            m = (-1) ** j * det(*(y[:j] + y[j + 1 :]))
            assert square * m == sign(perm) * det(*w[:3]) * x[j] * total**2
            # The least-time region with fixed mark has volume 1/24 in the simplex.
            box += Q(1, 24 * 8)
        adj[label] = adj.get(label, 0) + sign(perm) * det(*w[:3])
        a, b, c, d = w
        u = [v - z for v, z in zip(b, a)]
        v = [z - y for z, y in zip(d, c)]
        k = [y + z for y, z in zip(a, b)]
        split = tuple(sorted([tuple(sorted(perm[:2])), tuple(sorted(perm[2:]))]))
        paired[split] = paired.get(split, 0) + exchange * det(u, v, k)
        tree -= Q(4, 8)
    assert len(adj) == len(paired) == 3
    assert all(x == 2 * jets for x in adj.values())
    assert all(x == -8 * jets for x in paired.values())
    f = p[3]
    assert jets == det(*(tuple(x - y for x, y in zip(v, f)) for v in p[:3]))
    return box, tree


def lie():
    pairs = list(combinations(range(8), 2))
    S = fmpz_mpoly_ctx.get(tuple(f"x{i}{j}" for i, j in pairs))
    X = [[0] * 8 for i in range(8)]
    for (i, j), t in zip(pairs, S.gens()):
        X[i][j] = t
        X[j][i] = -t
    adj = []
    for u, v in pairs:
        Y = [[0] * 8 for i in range(8)]
        Y[u][v] = 1
        Y[v][u] = -1
        L = multiply(X, Y)
        R = multiply(Y, X)
        adj.append([L[i][j] - R[i][j] for i, j in pairs])
    T = multiply(adj, adj)
    k = sum(X[i][j] * X[j][i] for i, j in product(range(8), repeat=2))
    a = sum(T[i][j] * T[j][i] for i, j in product(range(28), repeat=2))
    assert a == 3 * k * k
    return len(a)


def main():
    n = slots()
    m = exterior()
    box, tree = polarized()
    p, q = physical()
    # Normalize by N=1/(8*pi^3) and the common det times metric squared.
    K = lie()
    gauges = 3 * box
    closed = tree * Q(1, 2) ** 2 * Q(1, 2)
    assert gauges == -closed == Q(3, 2)
    return dict(
        shifted_contractions=p,
        contributing_assignments=q,
        independent_derivative_symbols=12,
        dihedral_trace_types=3,
        metric_pair_types=3,
        graded_entries=n,
        exterior_entries=m,
        marks=4 * 24,
        partitions_before_division=24,
        quartic_terms=K,
        open_before_trace=str(box),
        closed_before_couplings=str(tree),
        open=str(gauges),
        closed=str(closed),
        sum=str(gauges + closed),
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
