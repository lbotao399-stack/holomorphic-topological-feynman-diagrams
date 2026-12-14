"""An integrated pressure chamber with both nonleading powers on graph 2117."""

from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import itertools, sys, math, json
from flint import fmpq_mat as M, fmpz_mpoly_ctx
import pressure as pr

soft = pr.soft
slots = [2, 4, 5, 10, 13, 17]
ctx = fmpz_mpoly_ctx.get(tuple("abcdef"), ordering="lex")
x = ctx.gens()


def data(path):
    stream = Path(path).read_bytes()
    ref = json.loads(Path(__file__).with_name("shift.json").read_text())
    assert sha256(stream).hexdigest() == ref["outputs_sha256"]
    [(j, g, m, D, W)] = [
        v for v in map(json.loads, stream.splitlines()) if v[0] == 2117
    ]
    assert (g, m, D) == (64, [int(i in (6, 7, 13)) for i in range(15)], 5760)
    G = {
        i["core"]: tuple((c[0], c[-1]) for c in i["chains"])
        for i in soft.load("graphs_10")
    }
    _, edges = soft.census.expanded_graph(G[g], [1 + k for k in m], 10)
    _, C, f = soft.frame(edges)
    return edges, C, f, W


def matrices(C, f, W, r):
    c = M(C)
    eye = M([[int(i == k) for k in range(18)] for i in range(18)])
    t = [r if j in (0, 17) else 1 for j in range(18)]
    T = M([[int(i == j) * t[i] for j in range(18)] for i in range(18)])
    I = M(f) * (T * c.transpose() * (c * T * c.transpose()).inv() * c - eye)
    assert I[0, 0] * I[1, 17] != I[0, 17] * I[1, 0]
    B = M([[i * x for i, x in zip(r, a)] for a in I.tolist() for r in C])
    K = M([eye.tolist()[i] for i in slots] + B.tolist())
    Z = K.inv()
    L = M([v[:6] for v in Z.tolist()])
    S = M([v[6:] for v in Z.tolist()])
    assert (
        all(v >= 0 for v in L.entries())
        and [sum(z * t[j] for z, j in zip(v, slots)) for v in L.tolist()] == t
    )
    A = M([[i * k for i, k in zip(a, b)] for a in C for b in C])
    H = A * L
    N = []
    for w in W:
        U = M([[i * k for i, k in zip(a, w[b::2])] for b in range(2) for a in C])
        N.append(A * S * U * L)
    return K, L, H, N


def expand(H, N, d):
    den = math.lcm(*(int(x.q) for x in H.entries()))
    norm = math.lcm(*(int(x.q) for x in N[d].entries()))
    U = [
        [sum(int(den * H[6 * i + k, v]) * x[v] for v in range(6)) for k in range(6)]
        for i in range(6)
    ]
    R = tuple(range(6))

    def rem(t, *indices):
        return tuple(i for i in t if i not in indices)

    @lru_cache(None)
    def minor(rows, cols):
        if not rows:
            return ctx.constant(1)
        return sum(
            (-1) ** i * U[rows[0]][k] * minor(rows[1:], rem(cols, k))
            for i, k in enumerate(cols)
        )

    D = minor(R, R)
    Q = [[(-1) ** (i + k) * minor(rem(R, i), rem(R, k)) for k in R] for i in R]
    T = [
        [[sum(int(norm * N[d][6 * i + k, v]) * x[v] for v in R) for k in R] for i in R]
    ]
    for v in range(1, 6):
        T.append([[int(den * H[6 * i + k, v]) for k in R] for i in R])
    A = [[[sum(T[v][i][a] * Q[a][k] for a in R) for k in R] for i in R] for v in R]

    @lru_cache(None)
    def term(i, j, a, b):
        return sum(A[a][i][k] * T[b][j][k] - A[a][j][k] * T[b][i][k] for k in R)

    @lru_cache(None)
    def wedge(I, V):
        if len(I) == 2:
            return term(*I, *V)
        s = ctx.constant(0)
        for i, j1 in itertools.combinations(range(len(I)), 2):
            for b in range(1, len(V)):
                a = term(I[i], I[j1], V[0], V[b])
                if not a:
                    continue
                z = wedge(rem(I, I[i], I[j1]), rem(V, V[0], V[b]))
                if (i + j1 + b) % 2:
                    s -= a * z
                else:
                    s += a * z
        return s

    P = wedge(R, R)
    F = P // x[0]
    assert F * x[0] == P
    return D, F, den, norm


def factors(D, F, r):
    a, b, c, d, e, f = x
    mass = 2171085561978219738756710871438662162281598084770248523815840116637696
    m = 10467949144260608
    if r == 2:
        mass = 270992439910372932407705969204411157162376087433056447778532175753971922172789953105493193916416
        m = 327112651025160332214272
    H = D // (m * f)
    assert (
        D == m * f * H and len(H) == 171 and min(H.coeffs()) > 0 and H.degrees()[4] == 4
    )
    s = 17 * a + 22 * e + 13 * f
    t = 17 * c + 22 * e + 13 * f
    P = (
        (3 * e + f)
        * s
        * (s + 102 * d)
        * t
        * (t + 102 * b)
        * (2533 * (a + c) + 2295 * (b + d) + 484 * e + 1850 * f)
    )
    L = 447 * (a + c) + 405 * (b + d) - 132 * e + 254 * f
    if r == 2:
        s = 29 * a + 38 * e + 21 * f
        t = 29 * c + 38 * e + 21 * f
        P = (
            (5 * e + 2 * f)
            * s
            * (s + 203 * d)
            * t
            * (t + 203 * b)
            * (8381 * (a + c) + 7772 * (b + d) + 1444 * e + 3930 * f)
        )
        L = 1445 * (a + c) + 1340 * (b + d) - 380 * e + 426 * f
    assert F == -mass * f**3 * P * L * H
    Z = P * L * H + (50 if r == 1 else 150) * e * (
        -4 * P * H - 2 * e * P.derivative(4) * H + 5 * e * P * H.derivative(4)
    )
    assert min(Z.coeffs()) > 0
    return mass * f**3 * Z, min(map(int, Z.coeffs()))


def rational(a):
    return int(a.p) * pr.inv(int(a.q)) % pr.P


def probes(inputs, K, L, D, F, den, norm, p, q):
    outputs = []
    for u in ([1] * 6, [1, 2, 3, 5, 8, 13], [2, 3, 1, 4, 99, 1]):
        t = [rational(v) for v in (L * M([u]).transpose()).entries()]
        obs = pr.evaluate(*inputs, t)
        U = obs[0]
        assert U * den**6 % pr.P == int(D(*u)) % pr.P
        a = rational(K.det()) * int(F(*u)) * pr.inv(8 * den**20 * norm * U**5) % pr.P
        assert obs[-3:] == [a, a * p * pr.inv(q) % pr.P, 0]
        outputs.append([u, U, *obs[-3:]])
    return outputs


def coefficients(A):
    return {tuple(map(int, u)): int(v) for u, v in A.to_dict().items()}


def interval(D, F, R):
    # Compute gaps for all proper suffixes and the leading term for each flag.
    denominator = coefficients(D)
    numerator = coefficients(R)
    support = set(numerator) | set(coefficients(F))
    assert all(sum(i) == 15 for i in support) and min(numerator.values()) > 0
    indices = range(6)

    def degree(a, j):
        return sum(a[i] for i in j)

    m = {(): 0, tuple(indices): 6}
    gap = {}
    for r in range(1, 6):
        for j in itertools.combinations(indices, r):
            m[j] = min(degree(v, j) for v in denominator)
            gap[j] = 2 * (r + min(degree(v, j) for v in support)) - 7 * m[j]
    assert min(gap.values()) > 0

    # pi bounded by two adjacent integers for 4(atan(1/2)+atan(1/3)).
    def arch(n):
        return sum(
            Q(4 * (-1) ** j, (2 * j + 1) * a ** (2 * j + 1))
            for a in [2, 3]
            for j in range(n)
        )

    lo = Q(314159265358979323846, 10**20)
    hi = lo + Q(1, 10**20)
    assert lo < arch(40) < arch(41) < hi
    scale = Q(8, 48 * 5760)
    box = sum(Q(r, math.prod(j + 1 for j in u[:5])) for u, r in numerator.items())
    dc = sum(denominator.values())
    lower = scale * box / (hi**3 * dc**3 * (1 + math.isqrt(dc)))
    total = sum(numerator.values())
    upper = 0
    for order in itertools.permutations(indices):
        suffix = [tuple(sorted(order[j:])) for j in range(7)]
        b = [0] * 6
        for i, j in enumerate(order):
            b[j] = m[suffix[i]] - m[suffix[i + 1]]
        d = denominator[tuple(b)]
        upper += Q(
            32 * total, d**3 * math.isqrt(d) * math.prod(gap[j] for j in suffix[1:-1])
        )
    upper *= scale / lo**3
    assert upper > lower > 0
    return dict(
        minimum_doubled_gap=min(gap.values()),
        lower20=math.floor(10**20 * lower),
        upper20=math.ceil(10**20 * upper),
    )


def cramer(C):
    remaining = set(range(18)) - set(slots)

    @lru_cache(None)
    def nonsingular(J):
        return bool(M([[row[j] for j in J] for row in C]).det())

    def count(J):
        return sum(
            nonsingular(t) and nonsingular(tuple(i for i in J if i not in t))
            for t in itertools.combinations(sorted(J), 6)
        )

    assert count(remaining) == 64
    pattern = {
        (e, k): count((remaining - {e}) | {i})
        for e in remaining
        for k, i in enumerate(slots)
    }
    assert set(pattern.values()) == {0, 64}
    return pattern


def chamber(inputs, pattern, r):
    K, L, H, N = matrices(*inputs[1:], r)
    assert sum(v == 0 for v in pattern.values()) == 32
    assert all((v == 0) == (L[e, j] == 0) for (e, j), v in pattern.items())
    assert K.det() > 0 and not any(N[2].entries())
    D, F, den, norm = expand(H, N, 0)
    D4, F4, d, s = expand(H, N, 1)
    assert (d, s) == (den, norm) and den == 8 * norm
    ratio = Q(80 * r - 23, 260 * r + 172)
    p, q = ratio.numerator, ratio.denominator
    assert D == D4 and F4 * q == F * p
    R, low = factors(D, F, r)
    return dict(
        r=r,
        ratio=str(ratio),
        determinant=str(K.det()),
        matrix_scales=[den, norm],
        denominator=len(D),
        N2=len(F),
        N2_positive=sum(int(a > 0) for a in F.coeffs()),
        transformed=len(R),
        minimum_Z=low,
        probes=probes(inputs, K, L, D, F, den, norm, p, q),
        magnitude=interval(D, F, R),
    )


def main(path):
    inputs = data(path)
    W = inputs[-1]
    for w, k, j in zip(W[:2], [260, 80], [172, -23]):
        assert [w[i] + w[34 + i] for i in (0, 1)] == [1536 * k, 768 * k]
        assert [-w[2 + i] for i in (0, 1)] == [1536 * j, 768 * j]
    pattern = cramer(inputs[1])
    return dict(
        graph=2117,
        slots=slots,
        structural_zeros=32,
        tests=[chamber(inputs, pattern, r) for r in (1, 2)],
    )


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=2))
