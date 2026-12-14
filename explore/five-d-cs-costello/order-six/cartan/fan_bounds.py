"""Exact comparison of the complete fan periods after integrating three splits."""

from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from math import factorial as fac, lcm, prod
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
import json
import re
import struct
import subprocess
import sys
from flint import fmpz_mpoly_ctx
import holder

here = Path(__file__).resolve().parent
t = fmpz_mpoly_ctx.get(tuple(f"t{i}" for i in range(15))).gens()
a, b, x, v = t[:5], t[5:10], t[10:14], t[14]
X = prod(x) * a[0] * a[4]

# The three sums are a[0], a[4] and v. Their positions are integrated below.
edges = (
    [(i, 6) for i in range(5)]
    + [(i, 5) for i in range(5)]
    + [(i, i + 1) for i in range(4)]
    + [(5, 6)]
)
C = [[int(i == p) - int(i == q) for p, q in edges] for i in range(6)]
M = [[sum(i * j * w for i, j, w in zip(c, d, t)) for c in C] for d in C]


@cache
def det(I, J):
    if not I:
        return 1
    return sum(
        (-1) ** k * M[I[0]][j] * det(I[1:], J[:k] + J[k + 1 :])
        for k, j in enumerate(J)
        if M[I[0]][j]
    )


def adj(i, j):
    return (-1) ** (i + j) * det(
        tuple(k for k in range(6) if k != j), tuple(k for k in range(6) if k != i)
    )


def beta(i, j):
    return Q(fac(i) * fac(j), fac(i + j + 1))


def polynomials():
    N = tuple(range(6))
    U = det(N, N)
    assert len(U) == 1463 and set(U.coeffs()) == {1} and max(U.degrees()) == 1
    parts = [
        (a[0] * a[4] * adj(0, 4), (1, 1, 0, 0)),
        (a[0] * v * adj(0, 5), (1, 0, 0, 1)),
        (a[4] * v * adj(5, 4), (0, 1, 1, 0)),
        (v**2 * adj(5, 5), (0, 0, 1, 1)),
    ]
    assert all(min(p.coeffs()) > 0 for p, e in parts)

    def positions(extra):
        blocks = []
        for i, (p, first) in enumerate(parts):
            for j, (q, second) in enumerate(parts[: i + 1]):
                k, l, r, s = [u + w + h for u, w, h in zip(first, second, extra[:4])]
                z = (1 if i == j else 2) * beta(k, 0) * beta(l, extra[4]) * beta(r, s)
                blocks.append((p, q, z))
        D = lcm(*(z.denominator for p, q, z in blocks))
        return sum(p * q * int(z * D) for p, q, z in blocks), D

    p, d = positions((2, 2, 1, 0, 0))
    yield U, p * X**2 * v, None, d
    for j, ids in [(1, (2, 3, 4)), (4, (1, 2, 3))]:
        h = a[j] * b[j] * det(ids, ids)
        p, d = positions((3, 1, 0, 0, int(j == 4)))
        yield U, p * X * a[0] ** 2, h, d * 5


def encode(first, second, filename):
    base = [1 + int(i in (0, 4, 14)) for i in range(15)]
    degree = [int(q) + k for q, k in zip(first.degrees(), base)]
    if second is not None:
        degree = [q + int(k) for q, k in zip(degree, second.degrees())]
    assert max(degree) <= 7
    with filename.open("wb") as f:
        if second is not None:
            f.write(struct.pack("<QQ", len(first), len(second)))
        for i, p in enumerate((first, second)):
            if p is None:
                continue
            for e, c in p.terms():
                assert 0 < c < 2**50
                code = sum(
                    (int(k) + (0 if i else z)) << (4 * j)
                    for j, (k, z) in enumerate(zip(e, base))
                )
                f.write(struct.pack("<QQ", code, int(c)))
    return sha256(filename.read_bytes()).hexdigest()


def source(upper):
    # Reuse the integer verifiers with fifteen lengths and six-edge bases.
    if upper:
        text = (here / "holder.cpp").read_text().split("  W bound(int code)")[0]
        for p, q in [
            ("D = 12, E = 11", "D = 15, E = 14"),
            ("edge[5]", "edge[6]"),
            ("j == 5", "j == 6"),
            ("k < 5", "k < 6"),
            ("[512]", "[1500]"),
            ("1e-10", "1e-12"),
        ]:
            assert p in text
            text = text.replace(p, q)
        return text + (here / "fan_upper.inc").read_text()
    text = (
        (here / "gaussian.cpp")
        .read_text()
        .split("  std::vector<std::pair<int, U>> records;")[0]
    )
    text = (
        text.replace("std::array<int, 5>", "std::array<int, 6>")
        .replace("[5]", "[6]")
        .replace("< 5;", "< 6;")
    )
    text = re.sub(r"\b12\b", "15", text).replace("step == 15", "step == 12")
    text = re.sub(r"\b11\b", "14", text)
    text = (
        text.replace("n == 336 || n == 384", "n==1463")
        .replace("a[k] <= 13", "a[k] <= 14")
        .replace("8192", "1024")
    )
    text = text[: text.index("  auto [a, b, d, e, f]")] + """
  for(int i=0;i<6;i++){
    z+=u[c[i]];
    for(int j=0;j<i;j++)z+=v[c[j]][c[i]];
  }
  return z;
}
""" + text[text.index("bool propose") :]
    return text + (here / "fan_lower.inc").read_text()


def payload(U, upper):
    if upper:
        masks = [sum(1 << i for i, x in enumerate(z) if x) for z in U.monoms()]
        rng = Random(543)
        orders = [rng.sample(range(15), 15) for i in range(15)]
        assert all(sorted(w) == list(range(15)) for w in orders)
        out = [
            len(U),
            len(orders),
            *masks,
            *(k for row in orders for k in row),
            *([0] * 16),
            *holder.constants(),
        ]
    else:

        def series(k, n):
            return sum(Q((-1) ** j, (2 * j + 1) * k ** (2 * j + 1)) for j in range(n))

        pi = 16 * series(5, 16) - 4 * series(239, 5)
        e = sum(Q(1, fac(i)) for i in range(20))
        factor = (4 * pi * e / 15) ** 14 * 2 ** (24 * 15 - 12 * 28) * 10**70
        out = [
            len(U),
            0,
            *(i for z in U.monoms() for i, k in enumerate(z) if k),
            *sum(C, []),
            *([0] * 15),
            factor.numerator,
            factor.denominator,
        ]
    return " ".join(map(str, out)).encode()


def run(folder):
    width = 10**13
    files = []
    for i, (U, P, H, d) in enumerate(polynomials()):
        upper = i == 0
        if i < 2:
            cpp = folder / "driver.cpp"
            cpp.write_text(source(upper))
            exe = folder / "driver"
            subprocess.run(
                [
                    "g++",
                    "-O3",
                    "-std=c++17",
                    "-ffp-contract=off",
                    str(cpp),
                    "-lgmpxx",
                    "-lgmp",
                    "-o",
                    str(exe),
                ],
                check=True,
            )
        path = folder / "poly"
        digest = encode(P, H, path)
        data = subprocess.check_output([str(exe), str(path)], input=payload(U, upper))
        n, x, y = map(int, data.split())
        info = dict(denominator=d, terms=n, sha256=digest)
        if upper:
            assert n == len(P)
            info["upper13"] = -(-((x << 64) + y) * width // (d * 2**100))
        else:
            info.update(omitted=x, lower13=y * width // (d * 10**35))
        print(info, file=sys.stderr, flush=True)
        files.append(info)
    margin = sum(r["lower13"] for r in files[1:]) - files[0]["upper13"]
    assert margin > 0
    return dict(parts=files, margin13=margin)


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        print(json.dumps(run(Path(folder)), indent=2))
