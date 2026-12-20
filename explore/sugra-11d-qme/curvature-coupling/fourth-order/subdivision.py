"""Linear vector insertions. Rectangular circuit matrix and a direct htk cross-check."""

from fractions import Fraction
from itertools import combinations, product
from math import comb
from random import Random

from flint import fmpq, fmpq_mat
from htk import brute
from htk.graph import Graph, theta
from htk.linalg import perm_sign, pfaffian_forms


def kernel(cycles, t, y, child=False):
    """Leave one column unfilled in the projective form. Strip det(M)^(-11/2)."""
    n, N = len(cycles), len(t)
    C = fmpq_mat(cycles)
    A = fmpq_mat(
        [[fmpq(int(j == 0)) / t[0] for j in range(N)]]
        + [[row[j] * y[j][i] for j in range(N)] for i in range(5) for row in cycles]
    )
    rr, rank = A.rref()
    if child and rank < 5 * n + 1:
        return fmpq(0)
    assert rank == 5 * n + 1
    pivots = [next(j for j, z in enumerate(r) if z) for r in rr.tolist()]
    free = sorted(set(range(N)) - set(pivots))
    assert len(free) == n - 1 + int(child)
    order = pivots + free
    P = fmpq_mat([[r[j] for j in pivots] for r in A.tolist()])
    inv = P.inv()
    scale = perm_sign(order) * P.det()

    # Use the complement to eliminate the holomorphic columns of the n real forms.
    def period(v):
        return fmpq_mat([[u * z for u, z in zip(r, v)] for r in cycles]) * C.transpose()

    M = period(t)
    cov = -M.inv() / 2
    columns = {}
    for j in free:
        v = [-r[j] for r in rr.tolist()] + [int(j == k) for k in free]
        res = [v[order.index(i)] for i in range(N)]
        assert not any((A * fmpq_mat([res]).transpose()).entries())
        columns[j] = period(res)

    def fill(b):
        dm = list(columns.values())
        if not child:
            h = -(inv * fmpq_mat([[0, *b]]).transpose())
            res = h.entries() + [0] * len(free)
            res = [res[order.index(i)] for i in range(N)]
            assert (A * fmpq_mat([res]).transpose()).entries() == [0, *(-v for v in b)]
            dm.append(period(res))
        forms = [[{} for _ in range(n)] for _ in range(n)]
        for i, j in combinations(range(n), 2):
            t2 = dm[i] * cov * dm[j]
            for k, l in combinations(range(n), 2):
                z = t2[k, l] - t2[l, k]
                if z:
                    forms[k][l][(1 << i) + (1 << j)] = Fraction(int(z.p), int(z.q))
        h = pfaffian_forms(forms).get((1 << n) - 1, Fraction(0))
        return scale * fmpq(h.numerator, h.denominator)

    if child:
        return fill(None)
    return fill, M.det()


def vector_check():
    # Odd-left derivative of X^a X^b partial_a gamma_b. The head test is transverse.
    tests = nonzero = wrong = 0
    for y in [(1, 2, 3, 4, 5), (0, 0, 0, 0, 2), (-5, 1, 0, 3, 2)]:
        for i, j in combinations(range(5), 2):
            v = [0] * 5
            v[i], v[j] = y[j], -y[i]
            for k, a in product(range(5), repeat=2):
                actual = sum(
                    v[b] * (y[b] * int(k == a) - y[a] * int(k == b)) for b in range(5)
                )
                assert actual == -v[k] * y[a]
                tests += 1
                nonzero += bool(actual)
                # Replace v by the i-th coordinate, losing transversality.
                bare = y[i] * int(k == a) - y[a] * int(k == i)
                wrong += bare != -y[a] * int(k == i)
    assert wrong > 0
    print("transverse", tests, "nonzero", nonzero, "longitudinal nonzero", wrong)


def subdivide(G, e):
    i, j = G.edges[e]
    w = G.nv
    return Graph(w + 1, [*G.edges[:e], (i, w), *G.edges[e + 1 :], (w, j)])


def direct(G, t, y, q, e, s):
    """Differentiate at the new vertex using the unmodified htk topological form."""
    child = subdivide(G, e)
    y = [[Fraction(int(x.p), int(x.q)) for x in row] for row in y]
    old_q = [
        [sum(row[i] * p for row, p in zip(G.incidence(), coords)) for coords in zip(*y)]
        for i in range(G.nv - 1)
    ]
    old_q.append([-sum(col) for col in zip(*old_q)])
    original = old_q[-1].copy()
    times = [*t[:e], t[e] * (1 - s), *t[e + 1 :], t[e] * s]

    def at(l):
        old_q[-1] = [r - l * k for r, k in zip(original, q)]
        if G.loops == 2:
            D = brute.density(child, times, old_q, T=1, check_basic=True)
            h = D.coeff * D.radicand**5
            return fmpq(h.numerator, h.denominator)

        def convert(x):
            return fmpq(x.numerator, x.denominator)

        full = brute.currents(child, times, old_q)
        return kernel(
            child.cycle_matrix(),
            list(map(convert, times)),
            [list(map(convert, r)) for r in full],
            child=True,
        )

    # q is a single coordinate. Only n of the holomorphic rows depend on it.
    assert sum(map(bool, q)) == 1
    assert at(0) == 0
    r = G.loops // 2
    return t[e] * sum(
        fmpq((-1) ** (i - 1) * comb(2 * r, r - i), i * comb(2 * r, r))
        * (at(i) - at(-i))
        for i in range(1, r + 1)
    )


def expand(edges, lengths):
    result = []
    i = 1 + max(max(e) for e in edges)
    for (v, w), d in zip(edges, lengths, strict=True):
        for _ in range(d - 1):
            result.append((v, i))
            v = i
            i += 1
        result.append((v, w))
    return Graph(i, result)


def example(n):
    if n == 2:
        return theta(4, 4, 4)[0]
    h = n - 1
    # A prism, with edges subdivided until one short of the contact count.
    links = [(i + h * j, (i + 1) % h + h * j) for i in range(h) for j in range(2)]
    links += [(i, i + h) for i in range(h)]
    return expand(links, [3] * 6 + [2] * (len(links) - 6))


def graph(n):
    G = example(n)
    assert G.loops == n and G.ne == 6 * n
    rng = Random(n * 1835 + 1)
    G = G.reverse_edges([e for e in range(G.ne) if rng.randrange(2)])
    t = [rng.randint(1, 6) for _ in G.edges]
    volt = [[rng.randint(-6, 6) for _ in range(5)] for _ in range(G.nv)]
    y = [
        [fmpq(a - b, r) for a, b in zip(volt[v], volt[w])]
        for r, (v, w) in zip(t, G.edges)
    ]
    C = G.cycle_matrix()
    assert all(
        sum(c * h * q for c, h, q in zip(row, t, col)) == 0
        for row in C
        for col in zip(*y)
    )
    fill, U = kernel(C, t, y)
    assert U == int(brute.symanzik_U(G, t))
    q0 = (1, 0, 0, 0, 0)
    print("loop", n, "vertices", G.nv, "edges", G.ne, "period", U, flush=True)
    for q, u in [(q0, (0, 2, 1, 0, 3)), ((3, -2, 1, 4, 0), (2, 3, 0, 0, -1))]:
        assert sum(a * b for a, b in zip(q, u)) == 0
        vals = []
        for e, c in enumerate(zip(*C)):
            column = [z * b * t[e] for z in q for b in c]
            v = fill(column)
            if q == q0 and (n == 2 or e in (0, G.ne - 1)):
                for s in (Fraction(1, 3), Fraction(3, 5)):
                    assert direct(G, t, y, q, e, s) == v
            vals.append(-v * sum(a * b for a, b in zip(y[e], u)))
        assert sum(vals) == 0
        assert sum(v / t[i] for i, v in enumerate(vals)) != 0
        print(
            "nonzero placements",
            sum(map(bool, vals)),
            "sum",
            sum(vals),
            "missing time factor fails",
            bool(sum(v / t[i] for i, v in enumerate(vals))),
            flush=True,
        )


if __name__ == "__main__":
    vector_check()
    for n in [2, 4, 6]:
        graph(n)
