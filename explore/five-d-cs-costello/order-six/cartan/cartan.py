"""Trivalent Cartan variation. Theta contacts by ordered fractions and three beta moments."""

import json
from collections import defaultdict
from math import prod
from itertools import permutations
from functools import cache
from flint import fmpq as Q, fmpq_mpoly_ctx, fmpz_mat

R = fmpq_mpoly_ctx.get(("N", "pi2"))
N, P = R.gens()
k = [
    R.constant(1),
    R.constant(1),
    -(3 * N**2 + 10) / 20,
    -(2 * N**2 + 5) / 30,
    Q(1, 24)
    + N**2 * (Q(1102559, 5443200) - Q(35701, 1935360) * P)
    + N**4 * (Q(4216, 212625) - Q(130727, 92897280) * P),
    Q(1, 120)
    + N**2 * (-Q(98477, 3991680) + Q(64649, 21288960) * P)
    + N**4 * (Q(53281, 3402000) - Q(130727, 92897280) * P),
]
S = fmpq_mpoly_ctx.get(("q0", "q1", "q2", "r0", "r1", "r2"))
q = S.gens()[:3]
r = S.gens()[3:]
mom = ((1, 0), (0, 1), (-1, -1))
C = ((1, 0), (0, 1), (-1, -1))


def parity(a):
    return (-1) ** sum(x > y for i, x in enumerate(a) for y in a[i + 1 :])


def bracket(p, q):
    return p[0] * q[1] - p[1] * q[0]


def shape(paths):
    """Vertices 0,1,then 2+label. Edge slots 4+2e,5+2e. 3 is reserved for H."""
    cyclic = [[] for _ in range(5)]
    edges = []
    for i, labs in enumerate(paths):
        vertices = [0] + [2 + l for l in labs] + [1]
        for a, b in zip(vertices, vertices[1:]):
            cyclic[a].append(4 + 2 * len(edges))
            if a >= 2:
                cyclic[a][-1:] = [a - 2, cyclic[a][-1]]
            cyclic[b].append(5 + 2 * len(edges))
            edges.append((i, a, b))
    assert all(len(U) == 3 for U in cyclic) and len(edges) == 6
    G = [[int(a == v) - int(b == v) for i, a, b in edges] for v in range(4)] + [
        [C[i][j] for i, a, b in edges] for j in range(2)
    ]
    det = fmpz_mat(G).det()
    assert det > 0 or det < 0
    # Path totals, then the marked downstream fractions in label order.
    chart = (-1) ** sum((2 - i) * len(path) for i, path in enumerate(paths)) * parity(
        sum(paths, ())
    )
    # Path lengths T(1-r_0), T(r_0-r_1), ..., T r_last have positive Jacobian.
    sign = parity(sum(cyclic, [])) * (1 if det > 0 else -1) * chart
    return tuple(map(tuple, cyclic)), edges, sign


def contact_word(succ, cut):
    """Use ordinary trace arcs and delete the letters on scalar cuts."""
    p = list(succ)
    for edge in range(6):
        i = 4 + edge * 2
        if not cut >> edge & 1:
            p[i], p[i + 1] = p[i + 1], p[i]
    words = []
    degree = -cut.bit_count()
    for j in range(len(p)):
        if p[j] < 0:
            continue
        letters = []
        while p[j] >= 0:
            if j < 4:
                letters.append(j)
            p[j], j = -1, p[j]
        if not letters:
            degree += 1
        elif len(letters) == 1:
            return None
        else:
            words.append(letters)
    if words == [[0, 1, 2, 3]]:
        return (0, degree)
    if words == [[0, 3], [1, 2]]:
        return (1, degree)
    return None


@cache
def color(cyclic, edge, odd):
    # Restrict scalar cuts to edges with two symmetric endpoints.
    owner = {j: i for i, z in enumerate(cyclic) for j in z}
    allowed = sum(
        1 << e
        for e in range(6)
        if e != edge and all(odd >> owner[4 + 2 * e + j] & 1 for j in (0, 1))
    )
    total = defaultdict(int)
    for reverse in range(32):
        succ = [None] * 16
        for i, arc in enumerate(cyclic):
            d = (-1) ** (reverse >> i & 1)
            for j, U in enumerate(arc):
                succ[U] = arc[(j + d) % 3]
        for side in range(2):
            e = 4 + 2 * edge
            pos = e if side else succ.index(e)
            succ[pos], succ[3] = 3, succ[pos]
            cut = allowed
            while True:
                item = contact_word(succ, cut)
                if item is not None:
                    total[item] += (-1) ** (side + (reverse & ~odd).bit_count() + cut.bit_count())
                if not cut:
                    break
                cut = (cut - 1) & allowed
            succ[pos], succ[3] = succ[3], None
    return {x: c for x, c in total.items() if c}


def areas(paths):
    # On the three paths let d_i be the weighted total downstream offset.
    # Conservation gives
    # Y_i=d_i-q_i sum d_j since T_i(Y_i-d_i) is common to all three.
    d = [[sum(r[l] * mom[l][a] for l in path) for a in (0, 1)] for path in paths]
    y = [[d[i][a] - q[i] * sum(row[a] for row in d) for a in (0, 1)] for i in range(3)]
    # q0+q1+q2=1, so y_0+y_1+y_2=0. Use vertices 0,1,2,3,4.
    W = [bracket(y[0], y[1])] + [None] * 4
    for i, path in enumerate(paths):
        for l in path:
            W[2 + l] = -bracket(y[i], mom[l])
            y[i] = [y[i][a] - mom[l][a] for a in (0, 1)]
    W[1] = bracket(y[0], y[1])
    return W


@cache
def beta(paths, counts, m):
    # Jacobian of x_i=1/T_i in unsigned projective integration.
    # Integrate all powers of q, and each nested r separately.
    answer = Q(1, 2)
    for i, e in enumerate(counts):
        for j in range(2 - e + m[i]):
            answer *= Q(1 + 2 * j, 2)
    for j in range(3 + sum(m[:3])):
        answer /= Q(1 + 2 * j, 2)
    for path in paths:
        degree = 0
        for l in reversed(path):
            degree += 1 + m[3 + l]
            answer /= degree
    return answer


def angular(paths, edges):
    side = [next(i for i, row in enumerate(paths) if l in row) for l in range(3)]

    def column(i, v):
        return [a * b for a in v for b in C[i]]

    rows = [column(side[l], mom[l]) for l in range(3)]
    for i, path in enumerate(paths):
        counts = tuple(len(row) + int(i == j) for j, row in enumerate(paths))
        if max(counts) > 2:
            continue
        determinant = tuple(-int(fmpz_mat([column(i, v)] + rows).det()) for v in ((1, 0), (0, -1)))
        if any(determinant):
            ends = (S.constant(1),) + tuple(r[l] for l in path) + (S.constant(0),)
            for j, e in enumerate(e for e, (ii, _, _) in enumerate(edges) if i == ii):
                yield e, determinant, ends[j] - ends[j + 1], counts


def compositions(n, m=5):
    if m == 1:
        yield (n,)
    else:
        for i in range(n + 1):
            for a in compositions(n - i, m - 1):
                yield (i,) + a


@cache
def factor(exponents):
    m = sum(e % 2 for e in exponents)
    return prod(k[i] for i in exponents) * Q(-1, 4) ** (m // 2) * N ** (m - m % 2)


def packet(paths):
    cyclic, edges, sign = shape(paths)
    data = list(angular(paths, edges))
    W = areas(paths)
    result = [[R.constant(0), R.constant(0)] for i in range(5)]
    for j in range(5):
        for powers in compositions(j):
            odd = sum((e % 2) << i for i, e in enumerate(powers))
            value = prod(a**e for a, e in zip(W, powers))
            for edge, det, frac, counts in data:
                c = color(cyclic, edge, odd)
                if not c:
                    continue
                integral = (
                    sum(x * beta(paths, counts, m) for m, x in (value * frac).terms()) * sign
                )
                for (i, d), mult in c.items():
                    if not det[i]:
                        continue
                    f = factor(powers)
                    if d < 0:
                        f, residual = divmod(f, N ** (-d))
                        assert not residual
                    else:
                        f = f * N**d
                    result[j][i] += f * (integral * det[i] * mult)
    return [[a / 2, b / 2] for a, b in result]


def summation(terms):
    return [[sum(row[j][i] for row in terms) for i in (0, 1)] for j in range(5)]


def run():
    unit = packet(((0,), (1,), (2,)))
    split = summation([packet((s[:2], s[2:], ())) for s in permutations(range(3))])
    exact = summation([unit, split])
    assert unit[0] == [-Q(1, 5), N / 5] and split[0] == [-(N**2) / 20 - Q(4, 5), 4 * N / 5]
    assert exact[0] == [2 * k[2] + N**2 / 4, N] and exact[1] == [3 * k[3] - k[2], 0]

    def line(n, row):
        assert not n % 2 or not row[1]
        return [str(x) for x in row]

    report = {}
    for j, row in enumerate(exact):
        n = j + 2
        if n == 6:
            cyclic = -Q(1, 120) + N**2 * k[5] / 4
        elif n % 2 == 0:
            cyclic = n * k[n] + N**2 * k[n - 1] / 4
        else:
            cyclic = n * k[n] - k[n - 1]
        double = N * k[n - 1] if n % 2 == 0 else 0
        rest = [cyclic - row[0], double - row[1]]
        if n == 6:
            assert rest[0].to_dict().get((0, 0)) == -rest[1].to_dict().get((1, 0))
        report[n] = {
            "111": line(n, unit[j]),
            "210": line(n, split[j]),
            "theta": line(n, row),
            "higher_without_unknowns": line(n, rest),
        }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    run()
