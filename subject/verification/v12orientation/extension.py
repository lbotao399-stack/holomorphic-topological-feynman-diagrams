"""WW Lemma 3.16, (57), Props 3.17-18, exact arithmetic. See extension.md."""

from fractions import Fraction as Q
from itertools import combinations, permutations

from exact import det


def transpose(a):
    return list(map(list, zip(*a, strict=True)))


def matrix(*factors):
    result = factors[0]
    for a in factors[1:]:
        columns = transpose(a)
        result = [
            [sum(x * y for x, y in zip(row, col, strict=True)) for col in columns]
            for row in result
        ]
    return result


def diagonal(values):
    return [
        [x if i == j else 0 for j in range(len(values))] for i, x in enumerate(values)
    ]


def inverse(a):
    n = len(a)
    aug = [[Q(x) for x in r + e] for r, e in zip(a, diagonal([1] * n), strict=True)]
    for j in range(n):
        pivot = next(k for k in range(j, n) if aug[k][j])
        aug[j], aug[pivot] = aug[pivot], aug[j]
        aug[j] = [x / aug[j][j] for x in aug[j]]
        for k in range(n):
            if k != j:
                aug[k] = [
                    x - aug[k][j] * y for x, y in zip(aug[k], aug[j], strict=True)
                ]
    return [r[n:] for r in aug]


def graphs():
    for v in (2, 3, 4):
        complete = list(combinations(range(v), 2))
        for m in range(v - 1, len(complete) + 1):
            for edges in combinations(complete, m):
                yield v, edges
    yield 2, [(0, 1), (0, 1)]
    yield 3, [(0, 1), (1, 0), (0, 2), (1, 2)]
    yield 7, [(0, 3), (1, 0), (2, 1), (3, 2), (4, 3), (5, 4), (6, 5), (0, 6)]


def samples():
    cases = points = minors = sectors = 0
    for v, edges in graphs():
        h, m = v - 1, len(edges)
        rho = [[int(i == a) - int(i == b) for i in range(h)] for a, b in edges]
        rt = transpose(rho)
        if not det(matrix(rt, rho)):
            continue
        cases += 1
        eye = diagonal([1] * h)
        constant = m * max(abs(x) for row in matrix(rho, rt) for x in row)
        # All permutations of graphs with at most six edges. For eight take two.
        choices = permutations(range(m)) if m <= 6 else [range(m), reversed(range(m))]
        for sequence in choices:
            sequence = tuple(sequence)
            forest = []
            for e in sequence:
                block = [rho[i] for i in forest + [e]]
                if det(matrix(block, transpose(block))):
                    forest.append(e)
            basis = [rho[i] for i in forest]
            assert len(forest) == h and abs(det(basis)) == 1
            paths = matrix(rho, inverse(basis))
            assert all(
                not paths[e][i] or sequence.index(forest[i]) <= sequence.index(e)
                for e in sequence
                for i in range(h)
            )
            sectors += 1
        for j in (0, 1, 2):
            points += 1
            tau = [
                [Q(1)] * m,
                [Q(2 * e + 1, 3 * e + 4) for e in range(m)],
                [Q(1, 2 ** (e * 4)) for e in range(m)],
            ][j]
            inv_t = diagonal([1 / x for x in tau])
            M = matrix(rt, inv_t, rho)
            G = inverse(M)
            K = matrix(inv_t, rho, G)
            assert matrix(rt, K) == eye
            squared = matrix(rt, inv_t, inv_t, rho)
            W = matrix(G, squared, G)
            assert W == matrix(transpose(K), K)
            q = [[Q(1 + i), Q(2 - i)] for i in range(h)]
            real = matrix(K, q)
            assert sum((x / 2) ** 2 for row in real for x in row) == sum(
                row[i] / 4 for i, row in enumerate(matrix(transpose(q), W, q))
            )
            slack = [
                [constant * W[i][k] - eye[i][k] for k in range(h)] for i in range(h)
            ]
            for count in range(1, h + 1):
                for selected in combinations(range(h), count):
                    assert det([[slack[i][k] for k in selected] for i in selected]) >= 0
                    minors += 1
            # Recompute M^-1 and d^-1 using the chart with the smallest edges first.
            order = sorted(range(m), key=tau.__getitem__)
            chosen = min(
                (
                    tuple(order[i] for i in picks)
                    for picks in combinations(range(m), h)
                    if det([rho[order[i]] for i in picks])
                ),
                key=lambda basis: tuple(order.index(j) for j in basis),
            )
            R = [rho[e] for e in chosen]
            Ri = inverse(R)
            P = matrix(rho, Ri)
            Wtree = diagonal([tau[e] for e in chosen])
            smooth = matrix(inv_t, P, Wtree)
            A = matrix(transpose(P), smooth)
            assert det(A) >= 1
            assert matrix(Ri, Wtree, inverse(A), transpose(Ri)) == G
            assert matrix(smooth, inverse(A), transpose(Ri)) == K
            # Complex determinant from D(M wbar / 2) cancels the Gaussian mass.
            for d in (1, 2, 3):
                jac = (det(M) / 2**h) ** d
                mass = (2**h * det(G)) ** d
                assert jac * mass == 1
    print(f"WW16: {cases} connected graphs, {points} exact positive-time assignments")
    print(f"WW16: rho^T d^(-1) = I and (57) with two real coordinates, {points} checks")
    print(f"WW16: {minors} nonnegative principal minors of C K^T K - I")
    print(f"WW16: {sectors} ordered corner charts, all nonzero path ratios smooth")
    print(
        f"WW16: {3 * points} normalized Gaussian mass and exterior Jacobian cancellations"
    )


def failures():
    tau = Q(2)
    actual = tau * (1 / tau**2) * tau
    printed_proof = tau * tau**2 * tau
    assert (actual, printed_proof) == (1, 16)
    print(
        f"WW16: tau=2 single edge, statement matrix {actual}, printed proof substitution {printed_proof}"
    )
    for j in range(1, 10):
        x = Q(1, 2**j)
        assert -x / (x + x) ** 2 == -1 / (4 * x)
    print(
        "WW16: parallel pair, d/dtau1 K_1 at (x,x) = -1/(4x), unbounded in original times"
    )


if __name__ == "__main__":
    samples()
    failures()
