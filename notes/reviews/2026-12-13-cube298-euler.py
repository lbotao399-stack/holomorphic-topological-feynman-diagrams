"""Cross the two divergence rows and evaluate cube 298 by real Euler equations."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from importlib import import_module
from itertools import combinations
from pathlib import Path
import gc
import gzip
import json
import sys
from flint import fmpq as Q

u = import_module("2026-12-13-wagner-stream")
cube = u.base.first.BULK / "cube"
sys.path.insert(0, str(cube))
import pivot
from ladder_regulator_check import equations

K = pivot.K


def valid(t):
    for i in range(7):
        assert sum(t[K[i][j]] for j in range(7) if i != j) == 16
    assert max(t) < 8
    assert (
        max(
            t[K[i][j]] + t[K[i][k]] + t[K[j][k]]
            for i, j, k in combinations(range(7), 3)
        )
        < 16
    )


def fresh(t, H, i):
    """Keep both off-diagonal terms until generating the full polarized rows."""
    A = 6
    B = 2 if H == 4 else 0
    u, v, h = [t[K[i][j]] for j in [A, B, H]]
    assert t[K[H][A]] < 0 and t[K[H][B]] == 0
    alt = list(t)
    for e, f in ((H, A), (i, B)):
        alt[K[e][f]] += 1
    for e, f in ((i, A), (H, B)):
        alt[K[e][f]] -= 1
    alt = tuple(alt)
    if v:
        valid(alt)
    D = (u - h) * (v + 1 - h) - (u - 1) * v
    assert D
    out = []
    for z, m, c in [(t, A, v + 1 - h), (alt, B, -v)]:
        if not c:
            continue
        for k in range(7):
            if k in (i, H, m):
                continue
            w = z[K[i][k]]
            if not w:
                continue
            for r, s in [(H, +1), (m, -1)]:
                a = list(z)
                a[K[i][k]] += 1
                a[K[H][m]] += 1
                a[K[i][r]] -= 1
                a[K[k][H if r == m else m]] -= 1
                a = tuple(a)
                if a in (t, alt):
                    continue
                valid(a)
                assert a[K[H][A]] == 1 + t[K[H][A]] and a[K[H][B]] == 0
                out.append((a, s * w * c, D))
    assert Counter(out) == Counter(pivot.step(t, H, i))
    return out


def crossed(archive):
    new = Counter()
    cells = [Counter() for i in range(8)]
    initial = steps = 0
    for z, w in pivot.source():
        initial += 1
        valid(z)
        H = next(
            h
            for h in sorted((4, 5), key=lambda m: -z[K[m][6]])
            if pivot.choose(z, h) != None
        )
        cells[-z[K[H][6]]][H, z] += w
    for n in reversed(range(8)):
        for (H, z), w in cells[n].items():
            if not w:
                continue
            i = pivot.choose(z, H)
            if i == -1:
                assert not z[K[H][6]] or sum(z[k] > 0 for k in K[H] if k >= 0) <= 3
                order = [H, 9 - H, 6, 2 if H == 4 else 0, 0 if H == 4 else 2, 1, 3]
                key = tuple(z[K[i][j]] for i, j in combinations(order, 2))
                new[key] += w
            else:
                steps += 1
                for t, m, d in fresh(z, H, i):
                    cells[n - 1][H, t] += Q(m, d) * w
        cells[n].clear()
    pivot.choose.cache_clear()
    rows = 0
    digest = sha256()
    with gzip.open(archive / "pivot.gz", "rb") as f:
        for line in f:
            digest.update(line)
            a, b = line.decode().split()
            assert new.pop(tuple(map(int, a.split(",")))) == Q(b)
            rows += 1
    assert not any(new.values())
    return dict(input=initial, pivots=steps, terminal=rows, sha256=digest.hexdigest())


def enlarge(bank, src):
    """Use convergent symmetric representatives of the additional J integrals."""
    labels = []
    for n in range(4):
        for q in range(n + 1):
            for f in (["G", "g", ""] if n == 0 else [""]):
                for pole in [0, 1]:
                    terms = (
                        [(0, -1, "1/2"), (-1, 0, "1/2")]
                        if pole == 0
                        else [(1, 0, "1/2"), (0, 1, "1/2"), (0, 0, "-1")]
                    )
                    iv = [
                        [i, -pole, j, -pole, 1, 1, n - q, q, f, c] for i, j, c in terms
                    ]
                    tag = f"J{n-q}{q}{f}_{pole}"
                    for p, z in equations(iv).items():
                        if p:
                            continue
                        rem, _ = bank.clear(z)
                        if rem:
                            bank.insert(tag, z, {tag: 1})
                            src[tag] = z
                            labels.append(tag)
    return labels


def clean(a):
    return {s: str(q) for s, q in sorted(a.items()) if q}


def translate(terms):
    a = Counter({k: Fraction(x) for k, x in terms.items()})
    assert {k for k in a if k.startswith("J")} <= {
        "J20_0",
        "J10_1",
        "J21_0",
        "J00G_0",
        "J00G_1",
        "J30_0",
    }
    row = Counter({s: x for s, x in a.items() if not s.startswith("J")})
    row["z5"] += 8 * a["J20_0"]
    row["J(Y)"] -= a["J10_1"]
    row["J(X^2 Y)"] += a["J21_0"] + (a["J00G_0"] - a["J00G_1"]) / 6
    row["J(L)"] += a["J00G_0"] + a["J00G_1"] / 2
    row["z3*z3"] -= 4 * a["J00G_1"]
    p = row.pop("J(X^2 Y)")
    row["z3*z3"] += 24 * p
    row["J(L)"] -= 3 * p / 2
    expanded = row.copy()
    expanded["z4"] -= 6 * expanded.pop("J(Y)")
    expanded["z6"] += Fraction(80, 3) * expanded.pop("J(L)")
    return clean(row), clean(expanded)


def run(archive):
    p = crossed(archive)
    u.report("verified", p)
    master, _ = u.signed.cascade.calibration()
    pieces = []
    total = Counter()
    for i in range(8):
        if i == 1:
            labels = enlarge(*master)
        name = "products" if not i else "path" + str(i)
        with gzip.open(archive / (name + ".plane.gz"), "rt") as f:
            _, rows = json.load(f)
        calc = u.base.integrate(rows, master, name)
        basis, value = translate(calc.pop("channels"))
        total.update({s: Fraction(q) for s, q in basis.items()})
        pieces.append(dict(name=name, **calc, moment_basis=basis, channels=value))
        u.report("verified", name, value)
        gc.collect()
    assert all(not x for k, x in total.items() if k.startswith("J"))
    reference = json.loads((cube / "result.json").read_bytes())
    assert p["sha256"] == reference["pivot"]["sha256"]
    for r, s in zip(pieces, reference["parts"], strict=True):
        assert all(r[k] == s[k] for k in ("name", "rows", "moment_basis", "channels"))
    assert clean(total) == reference["total"]["channels"]
    return dict(crossed=p, labels=labels, parts=pieces, total=clean(total))


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=2))
