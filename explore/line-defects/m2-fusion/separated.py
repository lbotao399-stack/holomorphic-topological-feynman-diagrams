"""Separated one-input heat form. Wick components, shifted currents and Stokes signs."""

from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import comb, prod

from flint import fmpq as Q
from flint import fmpq_mat as Mat


def sign(seq):
    return (-1) ** sum(i > j for i, j in combinations(seq, 2))


def diag(t):
    D = Mat(len(t), len(t))
    for i, x in enumerate(t):
        D[i, i] = x
    return D


def col(a):
    return Mat([[x] for x in a])


def join(x, y):
    return Mat([a + b for a, b in zip(x.tolist(), y.tolist(), strict=True)])


@cache
def coordinates(n, cycle):
    edges = [(i, i + 1) for i in range(n - 1)]
    if cycle:
        edges.append((n - 1, 0))
    leaves = list(range(1 if cycle else 0, n))
    if cycle == 2:
        edges.append((1, 4))
        leaves.remove(1)
        leaves.remove(4)
    if not cycle:
        leaves.append(n - 1)
    edges.extend((i, n) for i in leaves)
    E = len(edges)
    L = len(leaves)
    h = E - n
    assert E + L - 1 == 3 * h
    D = Mat(E, n)
    flags = [[] for _ in range(n + 1)]
    for k, (i, j) in enumerate(edges):
        D[k, i] = 1
        if j < n:
            D[k, j] = -1
        flags[i].append(2 * k)
        flags[j].append(2 * k + 1)
    flags[0].append(2 * E)
    assert all(len(g) == 3 for g in flags[:-1])
    # The first n-1 edges and the last leaf are a grounded spanning tree.
    R = Mat(E, h)
    for i in range(h):
        R[n - 1 + i, i] = 1
    J = join(D, R)
    chi = J.det()
    assert abs(chi) == 1
    C = Mat(J.inv().tolist()[n:])
    assert C * D == Mat(h, n)
    return D, C, chi, flags


@cache
def masks(known):
    """All vertex partitions with the specified masks."""
    used = [x for m in known if m is not None for x in m]
    if len(used) != len(set(used)):
        return ()
    free = tuple(j for j in range(3) if j not in used)
    if None not in known:
        return () if free else (known,)
    k = known.index(None)
    return tuple(
        a
        for l in range(min(2, len(free)) + 1)
        for z in combinations(free, l)
        for a in masks(known[:k] + (z,) + known[k + 1 :])
    )


@cache
def components(n, cycle, last, time):
    """Direct Wick rule with either a ghost or an integrated time input."""
    D, _, _, flags = coordinates(n, cycle)
    E = D.nrows()
    data = {2 * E: (0,) if time else ()}
    for k, f in enumerate(flags[-1]):
        data[f] = () if k == last and not time else (0,)
    parts = Counter()

    def visit(i, odds, missing, weight):
        if i == n:
            assert len(missing) == E
            parts[tuple(missing[k] for k in range(E))] += weight * sign(odds)
            return
        for assignment in masks(tuple(data.get(f) for f in flags[i])):
            later = odds.copy()
            local = []
            w = weight
            new = missing.copy()
            fresh = {}
            for f, z in zip(flags[i], assignment, strict=True):
                if len(z) % 2 == 0:
                    local.append(-1)
                    later.append(f)
                local.extend(z)
                fresh[f] = z
                if f ^ 1 in data:
                    a, b = (data[f ^ 1], z) if f % 2 else (z, data[f ^ 1])
                    if len(a + b) != 2 or set(a) & set(b):
                        break
                    (j,) = {0, 1, 2} - set(a + b)
                    new[f // 2] = j
                    w *= sign(a + b) * (-1) ** (j + len(b))
            else:
                data.update(fresh)
                visit(i + 1, later, new, w * sign(local))
                for f in fresh:
                    if f != 2 * E:
                        del data[f]

    visit(0, [] if time else [flags[-1][last]], {}, 1)
    return {k: v for k, v in parts.items() if v}


def currents(n, cycle):
    D, C, _chi, flags = coordinates(n, cycle)
    E = D.nrows()
    h = E - n
    L = len(flags[-1])
    t = [Q((i + 3) ** 2 + 1) for i in range(E)]
    T = diag(t)
    Tin = diag([1 / x for x in t])
    W = col([0] * (E - L) + [-((i + 1) ** 3) - 2 * i for i in range(L)])
    P = Mat(n, 2)
    P[0, 0] = 3
    P[0, 1] = -7
    # Solve first for potentials with Dirichlet boundary data.
    bias = join(Mat(E, 1), W / 4)
    L_inv = (D.transpose() * Tin * D).inv()
    potentials = L_inv * (P - D.transpose() * Tin * bias)
    Y = Tin * (D * potentials + bias)
    projection = Tin - Tin * D * L_inv * D.transpose() * Tin
    # Independently correct an integral tree flow using the cycle equations.
    M = C * T * C.transpose()
    solve = C.transpose() * M.inv()
    tree = (Mat(D.transpose().tolist() + C.tolist())).inv() * Mat(
        P.tolist() + [[0, 0]] * h
    )
    assert Y == tree + solve * C * (bias - T * tree)
    assert projection == solve * C
    assert D.transpose() * Y == P and C * (T * Y - bias) == Mat(h, 2)
    assert (W.transpose() * projection * W)[0, 0] > 0
    harmonic = -L_inv * D.transpose() * Tin * W
    energy = (W.transpose() * solve * C * W)[0, 0] / 4
    assert -(W.transpose() * Y)[0, 1] == P[0, 1] * harmonic[0, 0] - energy
    # Vary C with the times by an invertible row change. Keep the dC term
    # on both sides. A frozen spatial right hand side must fail.
    H = diag([Q(-2)] + [Q(i + 1) for i in range(1, h)])
    wrong = 0
    for i in range(E):
        dT = diag([int(i == j) for j in range(E)])
        dH = Mat(
            [[(i + r + 1) * (c + 2) + (c == r) for c in range(h)] for r in range(h)]
        )
        dY = -projection * dT * Y
        dL = -L_inv * D.transpose() * Tin * dT * Tin * D * L_inv
        # dL is the negative derivative of L_inv.
        dp = (
            -dL * (P - D.transpose() * Tin * bias)
            + L_inv * D.transpose() * Tin * dT * Tin * bias
        )
        assert dY == Tin * (D * dp - dT * Y)
        a = dH * C * T * Y + H * C * (dT * Y + T * dY)
        assert a == dH * C * bias
        wrong += a != Mat(h, 2)
    assert wrong
    return Y, projection, M.det(), wrong


def compare(n, cycle):
    D, C, chi, flags = coordinates(n, cycle)
    Y, projection, U, wrong = currents(n, cycle)
    E = D.nrows()
    L = len(flags[-1])
    j = L - 1
    h = E - n
    ell = h - j
    K = Mat([[C[i, e] * Y[e, k] for e in range(E)] for k in range(2) for i in range(h)])
    minors = []
    for x in combinations(range(E), ell):
        rest = tuple(i for i in range(E) if i not in x)
        r = sign(x + rest) * Mat([[K[i, e] for e in rest] for i in range(2 * h)]).det()
        if r:
            minors.append((x, r))
    cov = -projection / 2
    count = live = pairs = 0
    for order in permutations(range(L)):
        B = Mat(E, j)
        for k in range(j):
            for probe in order[: k + 1]:
                B[E - L + probe, k] = -1
        mu = projection * B * col([(i + 2) ** 2 for i in range(j)]) / 2

        @cache
        def moment(S, mu=mu):
            if not S:
                return Q(1)
            i = S[0]
            return mu[i, 0] * moment(S[1:]) + sum(
                cov[i, k] * moment(S[1:p] + S[p + 1 :]) for p, k in enumerate(S) if p
            )

        P = sign([flags[-1][k] for k in order] + [f for fs in flags[:-1] for f in fs])
        beta = C * B
        folded = Q()
        independent = Q()
        for x, d in minors:
            b = Mat([[C[i, e] for e in x] for i in range(h)])
            coef = d * join(b, beta).det() * (-1) ** ell
            folded += coef * moment(x)
            independent += coef * prod(mu[e, 0] for e in x)
        pairs += folded != independent
        folded *= P * chi * (-1) ** (h + comb(h, 2) + h * j + j)
        for time in (False, True):
            # The only odd probe coefficient in the ghost calculation is last.
            pol = components(n, cycle, order[-1] if not time else -1, time)
            wick = Q()
            for key, v in pol.items():
                z = tuple(i for i, k in enumerate(key) if k == 0)
                assert len(z) == ell
                wick += (
                    v * moment(z) * prod(Y[i, k - 1] for i, k in enumerate(key) if k)
                )
            assert wick * (-1) ** j == folded, (n, cycle, order, time, wick, folded)
        moment.cache_clear()
        count += 1
        live += bool(folded)
    assert live == count and U > 0
    assert bool(pairs) == (ell >= 2)
    print(
        "internal cycles",
        int(cycle),
        "vertices",
        n,
        "both components",
        count,
        "covariance required",
        pairs,
        "frozen-frame failures",
        wrong,
    )
    return count


def oriented_partition(sizes, order):
    """Permutation of consecutive blocks in a list of oriented coordinates."""
    start = 0
    blocks = []
    for n in sizes:
        blocks.append(list(range(start, start + n)))
        start += n
    return sign([v for i in order for v in blocks[i]])


def faces():
    short = bulk = long = multi = 0
    for h in range(9):
        for n in range(h + 1):
            m = h - n
            for s in range(2 * m + 1):
                No = 2 * m - s
                Eo = No + m
                if n % 2 == 0:
                    # The root of the short component is the last inner vertex.
                    extra = oriented_partition([n, m, n, m], [0, 2, 1, 3])
                    extra *= oriented_partition([2 * n + 1, No + 1, n], [0, 2, 1])
                    assert -extra * (-1) ** (comb(h, 2) + h * s) == -(
                        (-1) ** (comb(m, 2) + m * s + n // 2)
                    )
                    bulk += 1
                for k in range(2 * n + 2):
                    Ni = 2 * n + 1 - k
                    Ei = Ni + n
                    for t in range(s + 1):
                        extra = oriented_partition(
                            [Ei, Eo, t, k, s - t], [0, 3, 1, 2, 4]
                        )
                        extra *= oriented_partition([n, m, n, m], [0, 2, 1, 3])
                        extra *= oriented_partition([Ni, No, n], [0, 2, 1])
                        extra *= oriented_partition(
                            [t + k + 1, s - t, 3 * Ni], [0, 2, 1]
                        )
                        face = -extra * (-1) ** (comb(h, 2) + h * (s + k))
                        expected = (-1) ** (
                            comb(n, 2) + n * k + comb(m, 2) + m * s + 1 + s + t
                        )
                        assert face == expected
                        short += 1
                for k in range(2 * n + 1):
                    for t in range(s + 1):
                        blocks = [(0, 0)] * (s + 1)
                        blocks[t] = (n, k)
                        face_at_infinity(m, blocks)
                        long += 1
    # Independent simultaneous permutations, also with free singletons.
    for s in range(1, 4):
        for m in range((s + 1) // 2, 4):
            for blocks in product(
                [(0, 0), (1, 1), (2, 1), (2, 2), (3, 2), (3, 3)], repeat=s + 1
            ):
                if (
                    sum(n for n, k in blocks) > 1
                    and sum(bool(n) for n, k in blocks) >= 2
                ):
                    face_at_infinity(m, blocks)
                    multi += 1
    print(
        "short line",
        short,
        "interior",
        bulk,
        "long",
        long,
        "simultaneous finite blocks",
        multi,
    )


def face_at_infinity(m, blocks):
    s = len(blocks) - 1
    cycles = [n for n, k in blocks] + [m]
    N = [2 * n - k for n, k in blocks] + [2 * m + 1 - s]
    gaps = [k for n, k in blocks]
    h = sum(cycles)
    j = s + sum(gaps)
    E = [v + w for v, w in zip(N, cycles, strict=True)]
    size = len(cycles)
    # Edge times first. Insert all finite gaps into their own blocks.
    variable_sizes = E + [x for k in gaps for x in (k, 1)][:-1]
    var = [x for i in range(size - 1) for x in (i, size + 2 * i)]
    var += [size - 1] + [size + 2 * i + 1 for i in range(s)]
    move = oriented_partition(variable_sizes, var)
    # Radial column at infinity passes all finite blocks.
    move *= sign([*range(1, 1 + sum(E[:-1]) + sum(gaps)), 0])
    shuffle = [j for i in range(size) for j in (i, i + size)]
    move *= oriented_partition(cycles * 2, shuffle)
    move *= oriented_partition(N + cycles, shuffle)
    # Probes, then all inner bulk triples, then the outer bulk triples.
    groups = [k + 1 for k in gaps] + [3 * v for v in N[:-1]]
    move *= oriented_partition(
        groups, [j for i in range(size - 1) for j in (i, i + size - 1)]
    )
    assert move * (-1) ** (comb(h, 2) + h * j) == (-1) ** (
        comb(m, 2) + m * s + sum(comb(n, 2) + n * k + k for n, k in blocks)
    )


if __name__ == "__main__":
    faces()
    if not __debug__:
        raise RuntimeError("enable assertions")
    print(
        "ordered cases",
        sum(compare(n, False) for n in range(1, 6))
        + sum(compare(n, True) for n in range(4, 7))
        + sum(compare(n, 2) for n in (6, 7)),
    )
