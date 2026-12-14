"""Direct cleared coefficient evaluations, then 35-point Newton interpolation."""

from hashlib import sha256
from pathlib import Path
from itertools import product
from tempfile import TemporaryDirectory
import json, sys, subprocess, runpy
from flint import nmod_poly

here = Path(__file__).resolve().parent
audit = runpy.run_path(str(here / "2026-12-13-cartan-poles.py"))
base, p, core = map(audit.__getitem__, ("base", "p", "core"))
import poles

K = list(product(range(7), repeat=3))
K = [k for k in K if sum(k) <= 11]
ys = range(21, 57)


def raw_samples(path, T, E, placement):
    packet = Path(path).read_bytes()
    assert (
        sha256(packet).hexdigest()
        == json.loads(
            (
                base / ("cartan/star.json" if placement == 2135 else "cartan/fold.json")
            ).read_text()
        )["outputs_sha256"]
    )
    j, g, m, D, W = next(
        i
        for i in map(json.loads, packet.splitlines())
        if type(i) == list and i[0] == placement
    )
    assert g == 64
    W[:2] = [[0] * 36] * 2
    expanded = []
    for i, (a, b) in enumerate(E):
        if m[i]:
            l = 10 + sum(m[:i])
            expanded.extend([(a, l), (l, b)])
        else:
            expanded.append((a, b))
    _, C, f = core.soft.frame(expanded)
    points, _ = core.nodes()
    assert len(points) == 123 and max(m) == 1
    rows = [str(len(points))] + [
        " ".join(str(x.numerator * pow(x.denominator, -1, p) % p) for x in point)
        for point in points
    ]
    rows.append(" ".join(map(str, [g, j, D, *m] + sum(C + f + W, []))))
    rows += [" ".join(map(str, t)) for t in T]
    source = (base / "color-spans/values.cpp").read_text().split("int main()")[0]
    source = source.replace("F density(", "F velocity[12];\nF density(").replace(
        "F factor=scale;",
        "for(int i=0;i<12;++i)hol[i][0]=velocity[i];\nF factor=scale;",
    )
    main = (base / "cartan/core_main.cpp").read_text()
    a, b = main.index("totals[k]=1+"), main.index("if(mark[k])")
    main = main[:a] + "std::cin >> totals[k].v;\n" + main[b:]
    main = main.replace("pt<=3", f"pt<={len(T)}")
    with TemporaryDirectory() as tmp:
        cpp = Path(tmp) / "sample.cpp"
        cpp.write_text(source + main)
        exe = cpp.with_suffix("")
        subprocess.run(
            ["c++", "-O3", "-march=native", "-std=c++17", str(cpp), "-o", str(exe)],
            check=True,
        )
        raw = subprocess.check_output([exe], input=("\n".join(rows) + "\n").encode())
    g, j, *s = map(int, raw.split())
    assert (
        (g, j) == (64, placement) and len(s) == len(T) * 3 and not any(s[::3] + s[1::3])
    )
    return sha256(raw).hexdigest(), [
        z * pow(audit["cotree"](E, t), 7, p) % p for z, t in zip(s[2::3], T)
    ]


def settings(y, k, A0, B, C):
    t = list(range(1, 16))
    t[:3] = [8 + n for n in k]
    t[11] = y
    t[14] = ((A0 + y) * (B + C) + B * C) % p
    return t


def sample(path, placement=2135):
    first = json.loads((base / "cartan/five_lengths.json").read_text())["cores"]["64"][
        "first"
    ]
    E = json.loads((base / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ][64]["edges"]
    V, A0, B, C = map(poles.field, first[-4:])
    T = [settings(y, k, A0, B, C) for y in ys for k in K]
    return raw_samples(path, T, E, placement)


def direct(vals, beta, A, B, C):
    # Forward differences in three variables, with independent lower-set lines.
    coeff = dict(zip(K, vals, strict=True))
    for i in range(3):
        for k in K:
            if k[i]:
                continue
            line = [u for u in K if all(k[j] == u[j] for j in range(3) if j != i)]
            z = [coeff[u] for u in line]
            for d, u in enumerate(line, 1):
                coeff[u] = z[0]
                z = [(y - x) * pow(d, -1, p) % p for x, y in zip(z, z[1:])]
    D = ((B + C) * A + B * C) % p
    Q = (A + B + D) % p
    N = [A * D % p, B * D % p, (C * Q + A * B) % p]
    pol = []
    for v in N:
        row = [nmod_poly([1], p)]
        for j in range(6):
            row.append(row[-1] * nmod_poly([(-v - Q * (8 + j)) % p, N[0]], p))
        pol.append([list(map(int, r.coeffs())) for r in row])
    ans = 0
    for k in K:
        if not coeff[k]:
            continue
        terms = [list(enumerate(r[i])) for i, r in zip(k, pol)]
        moment = sum(
            beta[i, j, l] * x * y * z for (i, x), (j, y), (l, z) in product(*terms)
        )
        ans += 2 * coeff[k] * pow(Q, 12 - sum(k), p) * moment
    return ans % p


def commutation(E, T):
    import sympy as sp

    C = sp.Matrix(poles.helper["frame"](E)[0])
    M = C * sp.diag(*T) * C.T
    K = sp.Matrix.hstack(*M.nullspace())
    assert K.shape == (6, 2)
    # Each column maps a single length variation to dM K in column order.
    q = sp.Matrix.hstack(*[(C[:, j] * C[:, j].T * K).reshape(12, 1) for j in range(15)])
    kernel = q.nullspace()
    assert q * sp.Matrix(T) == sp.zeros(12, 1)
    B = sp.eye(6)[:, list(M.rref()[1])]
    G = (B.T * M * B).inv()
    variation = [B.T * C * sp.diag(*h) * C.T * B * G for h in kernel]
    return dict(
        nullity=len(kernel),
        commutes=all(X * Y == Y * X for X in variation for Y in variation),
    )


def check_control():
    import sympy as sp

    cert = json.loads((base / "cartan/five_lengths.json").read_text())["cores"]["64"][
        "first"
    ]
    E = json.loads((base / "census/receipt_10.json").read_text())["census"]["core_rows"]
    control = {}
    for k in sorted(
        map(int, json.loads((base / "cartan/poles.json").read_text())["cores"])
    ):
        edges = E[k]["edges"]
        T = list(range(1, 16))
        star, U, a = poles.tripod(edges, T, 0)
        assert star == [0, 1, 2]
        T[:3] = [-sp.Rational(z.p, z.q) for z in a]
        control[k] = commutation(edges, T)
    _, A0, B, C = map(sp.Rational, cert[-4:])
    T = list(range(1, 16))
    T[0], T[1], T[2] = 0, -B * C / (1 + C), -C
    T[11], T[14] = -A0, B * C
    control["moving"] = commutation(E[64]["edges"], T)
    assert control["moving"]["commutes"] and all(
        v["nullity"] == 4 for v in control.values()
    )
    return control


def compute(digest, vals):
    first = json.loads((base / "cartan/five_lengths.json").read_text())["cores"]["64"][
        "first"
    ]
    _, A0, B, C = map(poles.field, first[-4:])
    beta = {
        k: poles.field(row[1]) for k, row in poles.reduced_moments((1, 1, 1)).items()
    }
    z = [
        direct(vals[i * len(K) : (i + 1) * len(K)], beta, A0 + y, B, C)
        for i, y in enumerate(ys)
    ]
    X = nmod_poly([0, 1], p)
    num = nmod_poly([0], p)
    base_poly = nmod_poly([1], p)
    for d, y in enumerate(ys, 1):
        num += z[0] * base_poly
        base_poly *= X - ((A0 + y) % p)
        z = [(b - a) * pow(d, -1, p) % p for a, b in zip(z, z[1:])]
    assert num.degree() <= 34
    q0 = B * (1 + C) % p
    Q = q0 + ((1 + B + C) % p) * X
    D = (B * C % p) + ((B + C) % p) * X
    sq = (
        num**2 * pow(q0, 15, p) * (Q**15 * D**22).inverse_series_trunc(14)
    ).truncate(14)
    lead = next(i for i in range(12) if num[i])
    s = [0] * lead + [int(num[lead]) * pow(int(D[0]), -11, p) % p]
    while len(s) < 12:
        i = len(s)
        tail = sum(s[j] * s[i + lead - j] for j in range(lead + 1, i))
        s.append((int(sq[lead + i]) - tail) * pow(2 * s[lead], -1, p) % p)
    assert lead == 2 and s[-1]
    return dict(
        placement=2135,
        settings=len(vals),
        position_nodes=123,
        curvature=check_control(),
        digest=digest,
        laurent=s,
        cleared=[int(num[i]) for i in range(35)],
    )


def main(star_path, fold_path):
    def records(path):
        return {
            r[0]: r
            for r in map(json.loads, Path(path).read_bytes().splitlines())
            if isinstance(r, list) and r[1] == 64 and any(r[4][2])
        }

    assert records(star_path) == {2135: records(fold_path)[2135]}
    data = {2135: sample(star_path)}
    active = [
        r[0]
        for r in map(json.loads, Path(fold_path).read_bytes().splitlines())
        if type(r) == list and r[1] == 64 and any(r[4][2])
    ]
    assert active == [2129, 2132, 2135]
    data.update({i: sample(fold_path, i) for i in active if i != 2135})
    return join(data)


def join(data):
    result = compute(*data[2135])
    original = json.loads((base / "cartan/moving.json").read_text())
    assert all(original[k] == result[k] for k in ("laurent", "cleared"))
    total = [sum(t) % p for t in zip(*(q for s, q in data.values()), strict=True)]
    a = compute(None, total)
    result["folded"] = dict(
        digests={k: d for k, (d, v) in sorted(data.items())},
        laurent=a["laurent"],
        cleared=a["cleared"],
    )
    return result


if __name__ == "__main__":
    print(json.dumps(main(*sys.argv[1:]), indent=2))
