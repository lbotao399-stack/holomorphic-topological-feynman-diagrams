"""Exceptional first-current directions and five-channel lift by one square."""

from pathlib import Path
import json

from flint import nmod_mat, nmod_poly, fmpq, fmpz_poly
from sympy import primerange
from z5_general import load, minors, algebra, primitive, Z, CHANNELS

PRIMES = {127: (17, 19, 43), 96: (7, 19, 61), 82: (17, 37, 107), 90: (19, 23, 109)}


def chart(i):
    E, I = load(i)
    S = [E[j] for j in I]
    assert Z(minors(S, 3, 4)).rank() == 10
    if i in (82, 90):
        # (a,b,c)=(1+t,t+u,u) on the new affine chart.
        S = [[v[j] + v[j - 4] if j >= 4 else v[j] for j in range(12)] for v in S]
    out = algebra(minors(S, 4, 4), 4)
    factors = fmpz_poly(out["polynomial"]).factor()[1]
    large = max(factors, key=lambda x: x[0].degree())[0]
    d = large.degree()
    assert d == (9 if i == 82 else 10)
    P = [int(x) for x in large]
    g = list(map(fmpq, out["c_of_b"]))
    if i == 82:
        assert fmpz_poly(out["polynomial"])(-1) == 0 and sum(
            z * (-1) ** j for j, z in enumerate(g)
        ) == fmpq(1, 2)
    profiles = []
    for p in PRIMES[i]:
        F = nmod_poly([x % p for x in P], p)
        parts = sorted(f.degree() for f, k in F.factor()[1] if k == 1)
        assert sum(parts) == d
        profiles.append((p, parts))
    assert [d] in [w for p, w in profiles]
    assert [1, d - 1] in [w for p, w in profiles]
    assert any([x for x in w if x % 2 == 0] == [2] for p, w in profiles)
    out.update(profiles=profiles)
    return out, P, g


def test(i):
    chart_data, P, g = chart(i)
    A, B = json.loads(Path("../fiveloop/enum_d3.json").read_bytes())["bulk3"][i][
        "edges"
    ][-1]
    A -= 8
    B -= 8
    x, y = [j for j in range(3) if j != A]
    tensors = json.loads(Path(f"current_{i}.json").read_bytes())

    def vector(v):
        assert set(v) <= set(CHANNELS)
        return [fmpq(v.get(k, "0")) for k in CHANNELS]

    K = vector(tensors["bare"])
    C = [[vector(z) for z in e] for e in tensors["currents"]]
    data = json.loads(Path(f"squares_{i}.json").read_bytes())
    assert data["index"] == i
    slots = {row["slot"]: vector(row["channels"]) for row in data["integrals"]}
    Q = [slots[s] for s in [f"{x}{x}", f"{x}{y}", f"{y}{y}"]]
    if i == 82:
        R = (
            [K]
            + [[z - w for z, w in zip(C[j][1], C[j][2])] for j in (0, 1, 3)]
            + [slots["1"]]
        )
        det = int(Z([primitive(v) for v in R]).det())
        assert det
        chart_data["direct_determinant"] = det

    # Work at one simple residue of the large irreducible component.
    def val(z):
        return int(z.p) % p * pow(int(z.q) % p, -1, p) % p

    for p in primerange(1009, 6100):
        if P[-1] % p == 0:
            continue
        try:
            c = [val(z) for z in g]
            k = [val(z) for z in K]
            base = [[[val(z) for z in w] for w in E] for E in C]
            sq = [[val(z) for z in w] for w in Q]
        except ValueError:
            continue
        for r, mult in sorted(
            nmod_poly([v % p for v in P], p).roots(), key=lambda a: int(a[0])
        ):
            if mult != 1:
                continue
            t = int(r)
            u = sum(z * pow(t, j, p) for j, z in enumerate(c)) % p
            s = [1, t, u] if i in (96, 127) else [(1 + t) % p, (t + u) % p, u]
            R = [k] + [
                [sum(a * z for a, z in zip(s, row)) % p for row in zip(*E)]
                for E in base
            ]
            assert nmod_mat(R, p).rank() <= 4
            J = [0]
            for j in range(1, len(R)):
                if nmod_mat([R[h] for h in J + [j]], p).rank() > len(J):
                    J.append(j)
            if len(J) < 4:
                continue
            if B < 3:
                s[B] += s[A]
            W = [
                sum(a * z for a, z in zip([s[x] ** 2, 2 * s[x] * s[y], s[y] ** 2], row))
                % p
                for row in zip(*sq)
            ]
            det = int(nmod_mat([R[h] for h in J] + [W], p).det())
            if det:
                return dict(
                    index=i,
                    exceptional=chart_data,
                    lift=dict(
                        p=p, t=t, u=u, edges=[h - 1 for h in J[1:]], determinant=det
                    ),
                )
    raise ArithmeticError("Increase search interval")


if __name__ == "__main__":
    print(json.dumps([test(i) for i in (82, 90, 96, 127)], indent=1))
