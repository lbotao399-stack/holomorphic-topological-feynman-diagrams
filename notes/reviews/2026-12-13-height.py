"""Independent five-loop factors and raw one-corner disk values."""

import sys
from hashlib import sha256
from pathlib import Path

cartan = (
    Path(__file__).resolve().parents[2] / "explore/five-d-cs-costello/order-six/cartan"
)
sys.path.insert(0, str(cartan.parent / "planar/triangle"))
import tri, json
from functools import lru_cache
from itertools import combinations
from flint import fmpz_mat as Z, fmpq
from flint import fmpq_mat as M, fmpq as Q


def test(T, t, ground=(9, 8)):
    E = T["edges"]
    C = M(T["cycles"])
    B = M([[int(i == x) - int(i == y) for x, y in E] for i in range(10)])
    D = M([[t[i] * int(i == j) for i in range(15)] for j in range(15)])
    G = C * D * C.transpose()
    U = G.det()
    N = C.transpose() * G.inv() * C
    a = (B * D.inv() * B.transpose()).inv() * M(
        [[int(i == k) for k in [8, 9]] for i in range(10)]
    )
    I = -D.inv() * B.transpose() * a
    a = M(a.tolist() + [[0, 0]])
    A = [[(a[ground[k], k] - a[i, k]) * U for k in range(2)] for i in range(11)]
    z = [(I[e, 0] * A[x][1] - I[e, 1] * A[x][0]) * U for e, (x, y) in enumerate(E)]
    R = M([[C[j, e] * I[e, k] for e in range(14)] for k in range(2) for j in range(5)])
    H = R.tolist()
    V = C.tolist()
    out = [Q(0) for _ in range(5)]
    for K in combinations(range(14), 4):
        a, b, c, d = K
        h = N[a, b] * N[c, d] + N[a, c] * N[b, d] + N[a, d] * N[b, c]
        if not h:
            continue
        h *= (-1) ** sum(K) * M(
            [[r[e] for e in range(14) if e not in K] for r in H]
        ).det()
        if not h:
            continue
        for i in range(5):
            out[i] += (
                (-1) ** i
                * h
                * M([[r[e] for e in K] for j, r in enumerate(V) if i != j]).det()
            )
    out = [sum(C[i, e] * out[i] for i in range(5)) * U**5 / t[-1] for e in range(15)]
    W = [v / p for v, p in zip(out, z) if p]
    assert len(set(W)) == 1 and W[0].denominator == 1
    assert all(p * W[0] == v for v, p in zip(out, z))
    return [int(U), int(W[0]), sum(bool(v) for v in out)]


def density(T, t):
    e = tri.diags(T)
    C = Z([[int(i == a) - int(i == b) for a, b in e] for i in range(3, 9)])
    D = Z([[int(i == a) - int(i == b) for a, b in e] for i in range(1, 3)])
    W = Z([[t[i] * int(i == j) for i in range(18)] for j in range(18)])
    M = C * W * C.transpose()
    U = M.det()
    N = Z([[int(x * U) for x in r] for r in M.inv().tolist()])
    H = C.transpose() * N * C
    V = -C * W * D.transpose()
    J = C.transpose() * N * V + D.transpose() * U
    R = C.tolist()
    H = H.tolist()
    F = [
        [int(a == 0) * V[i, 0]] + [R[i][k] * J[k, a] for k in range(17)]
        for a in range(2)
        for i in range(6)
    ]
    v = 0

    @lru_cache(None)
    def hf(S):
        if not S:
            return 1
        i, *r = S
        return sum(
            H[i][j] * hf(tuple(r[:p] + r[p + 1 :])) for p, j in enumerate(r) if H[i][j]
        )

    for K in combinations(range(17), 6):
        c = Z([[r[k] for k in K] for r in R]).det()
        if not c:
            continue
        h = Z([[r[0]] + [r[k + 1] for k in range(17) if k not in K] for r in F]).det()
        if h:
            v += (-1) ** sum(K) * c * h * hf(K)
    return U, tri.orientation(T) * fmpq(v, 8 * t[-1] * U**9)


def receipt(path):
    data = path.read_bytes()
    assert (
        sha256(data).hexdigest()
        == json.loads((cartan / "star.json").read_bytes())["outputs_sha256"]
    )
    height = json.loads((cartan / "height.json").read_bytes())
    checks = {}
    for r in map(json.loads, data.splitlines()):
        if isinstance(r, dict) and str(r["id"]) in height["quotients"]:
            k = str(r["id"])
            z = height["quotients"][k]
            checks[k] = [test(r, [1] * 15), test(r, list(range(1, 16)))]
            assert checks[k][0][0] == z["cotrees"]
            assert checks[k][0][1] == z["W"][-1]
            assert checks[k][1][1] == z["W_increasing"]
    assert len(checks) == 3
    signed = {
        k: 1 if k in height["positive"] else -1
        for k in height["positive"] + height["negative"]
    }
    classes = json.loads((cartan / "disk_map.json").read_bytes())["classes"]
    groups = {i: (int(k), v["cut"]) for k, v in classes.items() for i in v["disks"]}
    disks = tri.tri(6)
    assert len(groups) == 97 and len(signed) == 31
    controls = {}
    for i, (j, cut) in sorted(groups.items()):
        values = []
        for t in [[1] * 18, list(range(1, 19))]:
            U, y = density(disks[i], t)
            assert (8 * y).denominator == 1
            if i in signed:
                assert y * signed[i] > 0
            values.append([int(U), str(y)])
        controls[i] = dict(parent=j, cut=cut, controls=values)
    assert controls[1055]["controls"][0] == [4216, "-920160000"]
    return dict(five=checks, raw=controls)


if __name__ == "__main__":
    print(json.dumps(receipt(Path(sys.argv[1])), indent=2))
