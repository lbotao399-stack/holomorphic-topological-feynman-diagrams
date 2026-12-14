"""Five signed eleven-fold sixth-power periods on marked core three."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from math import prod, lcm, comb
from fractions import Fraction
import numpy as np
import networkx as nx
import json
import subprocess
import sympy
import fold, lift, soft, periods5
from cube_sign import tables, certificate, den, ps, here

# Section, determinant summands, coefficient sign.
plan = {
    204: (1, 288, -1),
    286: (1, 288, -1),
    292: (4, 512, -1),
    232: (0, 288, 1),
    295: (0, 288, 1),
}


def placements(path):
    raw = Path(path).read_bytes()
    assert (
        sha256(raw).hexdigest()
        == json.loads((here / "fold.json").read_text())["outputs_sha256"]
    )
    five = [z for e in raw.splitlines() if isinstance(z := json.loads(e), dict)]
    reps, groups = fold.marked_groups(five)
    assert len(groups[3]) == 58
    out = {}
    for r, h, _, perm, edge, _ in groups[3]:
        (term,) = r["terms"]
        j = term["j"]
        rep = reps[3]
        _, _, labels, _, _ = periods5.fractions5.paths(r, rep, h)
        l = labels[perm[edge]]
        p = soft.mom[l]
        x, y, z = term["vectors"][-1]
        assert soft.bracket(x, p) == soft.bracket(y, p)
        br = soft.bracket([3 * u + v for u, v in zip(x, z)], p)
        if br:
            assert j not in out
            out[j] = (r, rep, h, perm[edge], l, br)
    assert out.keys() == plan.keys()
    return out


def slice_row(filename, section, markers, distinguished):
    # The four connector lengths are x^2. All others are one.
    data = np.fromfile(filename, dtype=[("idx", "<i4"), ("coef", "<i8")])
    code, coef = data["idx"], data["coef"]
    selected = {0, 1, 5, 8}
    k = np.zeros(len(data), dtype=np.int8)
    left = 22
    for i in range(11):
        exponent = (code // 5**i % 5).astype(np.int8)
        left = left - exponent
        if (11 if i == section else i) in selected:
            k += exponent
    if section in selected:
        k += left
    degree = 2 * (k + len(selected.intersection(markers))) + int(
        distinguished in selected
    )
    assert degree.min() >= 0 and degree.max() < 28
    # The signed coefficients all have one sign, bounded in sum.
    assert len(data) * int(abs(coef).max()) < 2**63
    result = np.zeros(28, dtype=np.int64)
    np.add.at(result, degree, coef)
    return result.tolist()


def zero_test(rep, out):
    edges = [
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
    assert list(map(tuple, rep)) == edges
    G = nx.Graph(edges)
    sym = list(nx.isomorphism.GraphMatcher(G, G).isomorphisms_iter())
    fixed = {edges[i] for i in (0, 1, 5, 8)}
    assert len(sym) == 4 and all(
        {tuple(sorted((p[u], p[v]))) for u, v in fixed} == fixed for p in sym
    )
    c = list(map(sum, zip(*(t["slice"] for t in out))))
    # (2+2x)^27 P(x/(2+2x)), 2^27 P((1+x)/2)
    for j in range(28):
        assert sum(2 ** (27 - i) * comb(27 - i, j - i) * c[i] for i in range(j + 1)) > 0
        assert (1 if j == 0 else -1) * sum(
            2 ** (27 - i) * comb(i, j) * c[i] for i in range(j, 28)
        ) > 0
    for x, sgn in [(Fraction(96, 173), 1), (Fraction(5, 9), -1)]:
        assert sgn * sum(z * x**i for i, z in enumerate(c)) > 0
    return c


def collect(path, folder, mode):
    assert all(sympy.isprime(q) and q < 1 << 48 for q in ps)
    assert den == 32 * prod(
        lcm(*(int(lift.moment(i, f).q) for i in range(5))) for f in (0, 0, 1)
    )
    bound = den * 3 * 512 * 3 * (336 * 5**5) ** 5 // 16
    candidate = (1 << 47) * 5**33
    assert bound + candidate < prod(ps)
    out = []
    for j, row in placements(path).items():
        section, count, sign = plan[j]
        gen, payload, rep, marks, l = tables(*row, section, count)
        d = folder / str(j)
        d.mkdir(exist_ok=True)
        base = d / "full-0.bin"
        if mode == "cached":
            ref = json.loads((here / "triangle_sign.json").read_text())["placements"]
            assert sha256(base.read_bytes()).hexdigest() == next(
                v["digest"] for v in ref if v["placement"] == j
            )
        else:
            (d / "generated.h").write_text(gen)
            exe = d / "solver"
            subprocess.run(
                [
                    "g++",
                    "-O3",
                    "-std=c++17",
                    "-march=native",
                    "-fopenmp",
                    "-I",
                    str(d),
                    str(here / "cube_sign.cpp"),
                    "-o",
                    str(exe),
                ],
                check=True,
            )
            for i, q in enumerate(ps):
                dest = d / f"full-{i}.bin"
                raw = subprocess.check_output(
                    [str(exe), str(i), "11", str(dest)], input=payload
                )
                p0, n, pos, lo, hi = map(int, raw.split())
                assert (
                    p0 == q
                    and pos == (n if sign > 0 else 0)
                    and dest.stat().st_size == n * 12
                )
                if i:
                    assert base.read_bytes() == dest.read_bytes()
                    dest.unlink()
        item = certificate(base, rep, marks, l, sign, 336)
        vals, U = fold.point(*row[:3], [periods5.Q(1)] * 12)
        assert U == 336 and vals[2] * U**7 * den == item["at_unit"]
        item.update(
            placement=j,
            section=section,
            markers=sorted(row[1].index(rep[k]) for k in marks),
            distinguished=row[3],
        )
        item["slice"] = slice_row(base, section, item["markers"], row[3])
        out.append(item)
    return dict(
        primes=ps,
        denominator=den,
        sample_bound=bound,
        candidate_bound=candidate,
        placements=out,
        signed_slice=zero_test(row[1], out),
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("path")
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--verify-cache", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        folder = args.cache or Path(tmp)
        folder.mkdir(exist_ok=True, parents=True)
        print(
            json.dumps(
                collect(
                    args.path,
                    folder.resolve(),
                    "cached" if args.verify_cache else "fresh",
                ),
                indent=2,
            )
        )
