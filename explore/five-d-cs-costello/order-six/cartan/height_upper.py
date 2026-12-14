"""Upper bounds for all eight positive disks outside the marked placements."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb, factorial as fac, prod
import numpy as np
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import height as h
import holder
from height import fs, cs

here = Path(__file__).resolve().parent

# Class, selected path, power rule, absolute signed denominator / 1728.
# 0 = square root on a plain path, 1 = reciprocal root on a pair,
# 2 = square root on the upstream segment of a marked path.
plan = [
    (1077, 10, 2, 1),
    (1867, 1, 0, 1),
    (2129, 0, 0, 2),
    (797, 11, 1, 2),
    (1094, 9, 1, 1),
]


def tables():
    values = []
    for r in range(3):
        for i in range(6):
            for j in range(6):
                z = 0
                if i + j <= 5:
                    if r == 0:
                        z = 60 * Q(fac(i) * fac(j), fac(i + j + 1))
                    if r == 1:
                        z = 256 * Q(
                            comb(2 * i, i) * comb(2 * j, j),
                            4 ** (i + j) * comb(i + j, j),
                        )
                    if r == 2 and i + j <= 4:
                        z = 3465 * Q(
                            2 ** (j + 1) * fac(j),
                            prod(range(2 * i + 3, 2 * (i + j) + 4, 2)),
                        )
                assert 0 <= z <= 3465 and int(z) == z
                values.append(int(z))
    return values + [0] * 36


def compact(poly, chains, L, dest):
    assert poly and 0 < min(poly.coeffs()) <= max(poly.coeffs()) < 2**32
    pairs = [e for j in sorted(L, key=L.get) for e, s in chains[j]]
    E = np.array(list(poly.monoms()), dtype=np.int64)
    k = np.array([sum(E[:, i] for i, s in path) for path in chains]).T
    code = k @ (6 ** np.arange(12))
    assert k.max() <= 5 and code.max() < 2**32
    packed = np.column_stack(
        (code, E[:, pairs], np.array(poly.coeffs(), dtype=np.int64))
    )
    packed.astype("<u4").tofile(dest)
    return k.max(axis=0)


def restore(r, rep, g, folder):
    # Recover W from the first field, pinned to the three-prime certificate.
    gen, payload, rep, L, _ = cs.tables(
        dict(r, terms=[r["terms"][0]]),
        rep,
        g,
        None,
        0,
        3 * 1728,
        section=0,
        pair_count=288,
    )
    _, chains, _, _, s = fs.paths(r, rep, g)
    (folder / "generated.h").write_text(gen)
    subprocess.run(
        [
            "g++",
            "-std=c++17",
            "-march=native",
            "-O3",
            "-I",
            str(folder),
            str(here / "height.cpp"),
            "-o",
            str(folder / "height"),
        ],
        check=True,
    )
    out = folder / "grid.bin"
    subprocess.run([str(folder / "height"), "0", str(out)], input=payload, check=True)
    v = h.interpolate(cs.ps[0], s, np.fromfile(out, dtype="<i8"))
    ref = json.loads((here / "height.json").read_text())["quotients"]["232"]
    assert sha256(v.astype("<i8").tobytes()).hexdigest() == ref["sha256"]
    return h.restore(chains, L, v)


def prepare(r, g, rep, folder):
    U, J, A, Z = h.geometry(r)
    C, chains, L, F, _ = fs.paths(r, rep, g)
    W = restore(r, rep, g, folder)
    assert L == {9: 0, 10: 1, 11: 2}
    p = compact(W, chains, L, folder / "W.bin")
    for j, m, k, c in plan:
        (term,) = [x for x in r["terms"] if x["j"] == j]
        D = term["signed_denominator"]
        assert abs(D) == 1728 * c
        if "pair" in term:
            assert k == 1
            ix = {e for e in L if r["slots"][L[e]] in term["pair"]}
            assert ix == ({10, 11} if m == 11 else {9, 10})
            poly = sum(e * v * z for e, v, z in zip(term["weights"][-1], h.t, Z))
        else:
            a, b, u = term["flags"]
            x, y = abs(a) - 1, abs(b) - 1
            (vertex,) = set(r["edges"][x]) & set(r["edges"][y])
            (w,) = [w for w in term["vectors"][-1] if any(w)]
            assert any(
                abs(flag) - 1 == chains[m][0][0] and not any(v)
                for flag, v in zip(term["flags"], term["vectors"][-1])
            )
            assert k == (2 if m in L else 0)
            poly = (
                h.det(J[x], J[y]) // U * h.det(w, A[vertex]) * (1 if a * b > 0 else -1)
            )
        assert poly.content() == 1728
        q = compact(
            poly // (1728 * (1 if D > 0 else -1)), chains, L, folder / f"P{j}.bin"
        )
        assert np.max(p + q) <= (5 if k == 1 else 4)


def main(path, d):
    reps, G = fs.groups_from(path)
    ((r, g, rep),) = [(r, g, reps[j]) for j in G for r, g in G[j] if r["id"] == 232]
    assert rep == [
        (0, 5),
        (0, 6),
        (0, 7),
        (1, 4),
        (1, 6),
        (1, 7),
        (2, 3),
        (2, 5),
        (2, 7),
        (3, 4),
        (3, 5),
        (4, 6),
    ]
    prepare(r, g, rep, d)
    payload = holder.payload(
        dict(placement=232, section=0, markers=[9, 10, 11], distinguished=9),
        (" ".join(map(str, holder.constants() + tables())) + "\n").encode(),
    )
    exe = d / "upper"
    subprocess.run(
        [
            "g++",
            "-O3",
            "-std=c++17",
            "-ffp-contract=off",
            str(here / "height_upper.cpp"),
            "-o",
            str(exe),
        ],
        check=True,
    )
    rows = []
    for j, m, k, c in plan:
        raw = subprocess.check_output(
            [str(exe), str(d / "W.bin"), str(d / f"P{j}.bin"), str(m), str(k)],
            input=payload,
        )
        n, redirected, hi, lo = map(int, raw.split())
        denominator = 60**2 * [60, 256, 3465][k] * c
        bound = Q((hi << 64) + lo, 2**100 * denominator) * (
            Q(128, 45045) if k == 1 else Q(1, 16)
        )
        upper = -(-bound.numerator * 10**11 // bound.denominator)
        rows.append(dict(index=j, terms=n, other_endpoint=redirected, upper11=upper))
        print(rows[-1], file=sys.stderr, flush=True)
    combined = sum(r["upper11"] for r in rows)
    marked = 244940050512641742485146905928
    residual = marked - combined * 10**24
    assert residual > 0
    return dict(
        classes=rows,
        joint_upper11=combined,
        all_one_plus_five_negative_floor35=residual,
    )


if __name__ == "__main__":
    with TemporaryDirectory() as d:
        print(json.dumps(main(sys.argv[1], Path(d)), indent=2))
