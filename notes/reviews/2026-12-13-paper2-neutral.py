"""End-to-end checks of the additional neutral rows in Paper II."""

from fractions import Fraction as F
from itertools import product
from math import factorial
from pathlib import Path
import json, sys
import sympy as sp

BASE = Path(__file__).resolve().parents[2] / "explore/physics/3d-induced-level"
sys.path.insert(0, str(BASE))
from pure_bound import basis, solution, apply, insert, word
from flint import fmpq


def detector(z):
    q = (1, z)
    b = (-z, 1)
    S = 1 + z**3
    B = ((0, 0),)
    c = ((5, 1), (5, 2))
    w = lambda i, r: ((i, r), (i + 2, 0))
    tris = [
        (B + w(1, 1) + w(2, 2), -3 * z, F(5 - 6 * z**4, 90)),
        (B + w(1, 2) + w(2, 1), 3 * z * z, F(5 * z**4 - 6, 90)),
        (B * 3 + c, -F(z * (z + 1), 2), -F(sum(b[i] * q[i] ** 3 for i in range(2)), 3)),
    ]
    for i in range(2):
        tris += [
            (
                B * 2 + w(i + 1, 1) + c[1:],
                F(3 * z * q[i], 2),
                F(4 * b[i] * q[i] ** 3, 45),
            ),
            (
                B * 2 + w(i + 1, 2) + c[:1],
                -F(3 * z * q[1 - i], 2),
                F(b[i] * (2 * S - q[i] ** 3), 9),
            ),
        ]
    v = solution(q, 3, 1, 0)
    assert {tuple(sorted(m)): x for m, x, h in tris if x} == {
        m: F(str(x)) for m, x in v.items()
    }
    total = 0
    for m, x, h in tris:
        a = apply({tuple(sorted(m)): 1}, q, "two")
        value = 0
        for word, r in a.items():
            (i, p), (j, s), *rem = word
            assert i in (1, 2) and j == i + 2 and p + s <= 2
            d = p + s + 1
            assert rem == [(5, e) for e in range(1, 4) if e != d]
            value += (
                F(str(r))
                * b[i - 1]
                * (-1) ** (d - 1)
                * F(factorial(p) * factorial(s), factorial(d))
            )
        assert value == h, (z, m, value, h)
        total += h * x
    assert total == F(z * (z - 1) * (z + 1) ** 2 * (z * z + 1), 2)
    return str(total)


def direct_ranks(db, q=(1, -3)):
    # Compare the full classical operator at level one with the eliminations.
    J = db["J"]
    rows = {}
    for r in (2, 3, 4, 5, 6):
        full = {}
        for a in range(J + 1):
            if r == 2 and f"D2,{a}" not in db["ranks"]:
                continue
            part = {}
            for m in basis(a, r, J):
                z = apply({m: fmpq(1)}, q)
                insert(part, z.copy())
                if r == 2:
                    continue
                for i, (k, d) in enumerate(m):
                    if k == 0:
                        word(z, ((5, d + 1),) + m[:i] + m[i + 1 :], fmpq(1))
                insert(full, z)
            assert len(part) == db["ranks"].get(f"D{r},{a}", [0])[0]
        if r >= 3:
            rows[r] = len(full)
    return rows


def dimensions(db):
    J = db["J"]
    alt = []
    for r in range(0, J + 1):
        total = 0
        for a in range(J + 1):
            n = sum(1 for m in basis(a, r, J))
            assert n == db["dimensions"].get(f"{r},{a}", 0)
            total += n
        alt.append(total)
    chi = sum((-1) ** r * n for r, n in enumerate(alt))
    assert chi == db["chi"]
    ranks = {}
    for label, (n, drop, _) in db["ranks"].items():
        assert set(drop) <= {"-1,1", "1,1", "0,1"}
        ranks[label] = n
    survivors = {}
    for r, a in product(range(4, J + 1), range(J + 1)):
        h = (
            db["dimensions"].get(f"{r},{a}", 0)
            - ranks.get(f"D{r},{a}", 0)
            - ranks.get(f"D{r-1},{a}", 0)
        )
        assert h >= 0
        if h:
            survivors[f"{r},{a}"] = h
    if J == 10:
        for a in (6, 8, 9, 10):
            assert db["dimensions"].get(f"3,{a}", 0) - ranks.get(
                f"D3,{a}", 0
            ) - ranks.get(f"D2,{a}", 0) == int(a == 6)
        assert survivors == {"4,0": 1, "4,1": 1, "4,4": 1}
    else:
        assert not survivors
    full = direct_ranks(db)
    for r in (4, 5, 6):
        assert alt[r] - full[r - 1] - full[r] == int(J == 10 and r == 4)
    return dict(J=J, dimensions=alt[:7], chi=chi, H=survivors, full=full)


def series():
    t = sp.Symbol("t")
    p = 1 - t
    d = 1 - t * t
    normalized = (
        t**3 / (p * d)
        + 2 * (t**3 + t) / (p * d)
        + (1 + t) / p**2
        + (t**2 + t**3) / p
        - t**3 / (p * d)
        + t**2 / (p**2 * d)
    )
    H = normalized + 2 * t / p**3 - 2 / p**3 - t / (p**2 * d) + 1 / (p * d)
    assert (
        sp.cancel(H - t * (1 + 2 * t + 3 * t * t - t**3 - t**4) / (p * p * (1 + t)))
        == 0
    )
    full = H * t**2 + t**3 / (p * d) + t**3 * (1 + t) / p**2 + t**5 / p
    # 2j+5 and 2j+6 give coefficients 15+9j and 18+9j.
    closed = (
        3 * t**3 + 7 * t**4 + t**5 * ((15 + 18 * t) / d + 9 * (1 + t) * t**2 / d**2)
    )
    assert sp.cancel(full - closed) == 0
    return str(sp.factor(full))


if __name__ == "__main__":
    data = json.loads((BASE / "level_ten.json").read_bytes())
    print(
        json.dumps(
            dict(
                detectors={z: detector(z) for z in (-4, -3, -2, -1, 1, 2, 3, 4)},
                series=series(),
                ranks=[dimensions(db) for db in data["spins"]],
            ),
            indent=2,
        )
    )
