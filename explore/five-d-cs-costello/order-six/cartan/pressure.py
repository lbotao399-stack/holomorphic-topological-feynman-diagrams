"""All-core fixed-current coordinates and the degree-six Gaussian cofactor."""

from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import json, sys
from flint import nmod_mat
import soft

P = 1000000007


def mat(a):
    return nmod_mat(a, P)


def inv(a):
    return pow(int(a), -1, P)


def diag(d):
    return mat([[x if j == i else 0 for j in range(len(d))] for i, x in enumerate(d)])


def pressure(edges, C, I):
    # Use the first two flags at each vertex. Reversing an edge changes
    # both entries in the scalar equation, so the global direction works.
    A = []
    product_det = 1
    for v in range(13):
        e, f = [k for k, path in enumerate(edges) if v in path][:2]
        d = I[0][e] * I[1][f] - I[1][e] * I[0][f]
        product_det = product_det * d % P
        A.append([[(a[f] * r[e] - a[e] * r[f]) * inv(d) % P for r in C] for a in I])
    L = []
    for e, (u, v) in enumerate(edges):
        i = 0 if I[0][e] else 1
        row = [(x - y) * inv(I[i][e]) % P for x, y in zip(A[u][i], A[v][i])]
        for k, x in enumerate(row):
            for j in range(2):
                assert (A[u][j][k] - A[v][j][k] - x * I[j][e]) % P == 0
            assert (I[0][e] * A[u][1][k] - I[1][e] * A[u][0][k] - C[k][e]) % P == 0
        L.append(row)
    B = [[i * x % P for i, x in zip(r, a)] for a in I for r in C]
    l = mat(L)
    pivots = [
        next(k for k, x in enumerate(r) if x) for r in l.transpose().rref()[0].tolist()
    ]
    R = mat([L[i] for i in pivots]).inv() * mat(
        [[int(i == j) for j in range(18)] for i in pivots]
    )
    K = mat(R.tolist() + B)
    J = int(K.det())
    assert J in (product_det, -product_det % P) and mat(B) * l == nmod_mat(12, 6, P)
    return K.inv(), R, J


def cubature(cov):
    # Unit lower triangular factorization over the prime field.
    L = [[int(k == i) for k in range(6)] for i in range(6)]
    a = cov.tolist()
    d = []
    for i in range(6):
        p = a[i][i]
        d.append(int(p))
        for j in range(i + 1, 6):
            L[j][i] = int(a[j][i]) * inv(p) % P
        for j in range(i + 1, 6):
            for k in range(i + 1, 6):
                a[j][k] -= L[j][i] * a[i][k]
    assert mat(L) * diag(d) * mat(L).transpose() == cov
    q = []
    w = []
    singles = [15 * x**3 % P for x in d]
    pairs = {
        (i, j): 3 * d[i] ** 2 * d[j] % P for i in range(6) for j in range(6) if i != j
    }

    def emit(indices, values, weight):
        t = [0] * 6
        for i, x in zip(indices, values):
            t[i] = x
        q.append(t)
        w.append(weight % P)

    for indexes in combinations(range(6), 3):
        a = 1
        for i in indexes:
            a = a * d[i] % P
        for i in indexes:
            singles[i] -= a
            for j in indexes:
                if j != i:
                    pairs[i, j] -= a
        for t in product((-1, 1), repeat=2):
            emit(indexes, (1, *t), a * inv(4))
    for i, j in combinations(range(6), 2):
        b = (pairs[j, i] - pairs[i, j]) * inv(12) % P
        a = (pairs[i, j] - 4 * b) % P
        singles[i] -= a + b
        singles[j] -= a + 64 * b
        for s in (1, -1):
            emit((i, j), (1, s), a * inv(2))
            emit((i, j), (1, 2 * s), b * inv(2))
    for i, w0 in enumerate(singles):
        emit((i,), (1,), w0)
    assert len(q) == 146
    return mat(L) * mat(q).transpose(), w


def adj(A):
    d = A.det()
    if d:
        return A.inv() * d
    # Cayley-Hamilton for possibly singular nodes, dimension six.
    x = diag([1] * 6)
    p = A.charpoly()
    r = x
    for j in range(5, 0, -1):
        r = r * A + x * p[j]
    return -r


def evaluate(edges, C, f, W, t):
    c = mat(C)
    M = c * diag(t) * c.transpose()
    U = int(M.det())
    G = M.inv()
    flows = mat(f)
    y = (G * c * diag(t) * flows.transpose()).transpose() * c - flows
    I = [[int(x) for x in r] for r in y.tolist()]
    Z, R, J = pressure(edges, C, I)
    u = [int(x) for x in (R * mat([t]).transpose()).entries()]
    assert Z * mat([u + [0] * 12]).transpose() == mat([t]).transpose()
    # Linear metric on chamber and three actual perturbations
    terms = mat([[x * y for x, y in zip(a, b)] for a in C for b in C]) * Z
    H = mat([r[:6] for r in terms.tolist()])
    for i in range(6):
        for j in range(6):
            for k in range(6):
                assert H[6 * i + j, k] == H[6 * i + k, j]
    b = mat(
        [
            [sum(r[e] * t[e] * a[2 * e + k] for e in range(18)) % P for a in W]
            for k in range(2)
            for r in C
        ]
    )
    N = (mat([r[6:] for r in terms.tolist()]) * b).transpose().tolist()
    motions = mat([r[6 * i : 6 * i + 6] for r in N for i in range(6)])
    z, w = cubature(G)
    h = (H * z).transpose().tolist()
    rhs = (motions * z).transpose().tolist()
    out = nmod_mat(6, 3, P)
    for k, r in enumerate(h):
        a = nmod_mat(6, 6, r, P)
        n = nmod_mat(3, 6, rhs[k], P).transpose()
        out += adj(a) * n * w[k]
    k = next(i for i, x in enumerate(u) if x)
    assert all(out[i, j] * u[k] == out[k, j] * u[i] for i in range(6) for j in range(3))
    result = [int(out[k, j]) * J * inv(8 * U**2 * u[k]) % P for j in range(3)]
    return [U, J, *u, *result]


def run(path, limit=None):
    d = Path(path).read_bytes()
    receipt = json.loads(Path(__file__).with_name("shift.json").read_text())
    assert sha256(d).hexdigest() == receipt["outputs_sha256"]
    rows = list(map(json.loads, d.splitlines()))
    assert len(rows) == 1293
    cores = {
        g["core"]: tuple((c[0], c[-1]) for c in g["chains"])
        for g in soft.load("graphs_10")
    }
    controls = []
    inp = []
    for j, g, m, D, W in rows[:limit]:
        _, edges = soft.census.expanded_graph(cores[g], [k + 1 for k in m], 10)
        _, C, f = soft.frame(edges)
        t = [
            1 + ((17 * j + 491 * e + 83 * e * e) * (129 + 193 * e + 13 * e * j)) % 50003
            for e in range(1, 19)
        ]
        controls.append([j, *evaluate(edges, C, f, W, t)])
        assert max(abs(x) for r in W for x in r) < P
        inp.append(" ".join(map(str, [j] + sum(C + f + W + [[0] * 36] * 4, []))))
    values, digest = soft.modular(inp, 1)
    for r in controls:
        assert r[-3:] == values[r[0]][0][:3], (r, values[r[0]][0])
    return dict(
        prime=P,
        controls=len(controls),
        nodes=146,
        checked=[sum(bool(r[i]) for r in controls) for i in [-3, -2, -1]],
        first=controls[0],
        last=controls[-1],
        sha256=sha256(json.dumps(controls, separators=(",", ":")).encode()).hexdigest(),
        exterior_sha256=digest,
    )


if __name__ == "__main__":
    print(json.dumps(run(sys.argv[1]), indent=2))
