"""Fifth-order planar heat coefficient and direct seven-input Ward checks."""

import json
import subprocess
import sys
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial, prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from marked import SHAPES, dot, root, scaled, total, volume


def polar(soft):
    # [s1 s2 s3 s4] (-tr(M^2)/2)^2 on four rank-one traceless matrices.
    k, ell = (1, 0, 0, 0, 0), (0, 1, 0, 0, 0)

    def pair(i, j):
        q, a = soft[i]
        r, b = soft[j]
        return volume(k, ell, q, r, a) * volume(k, ell, q, r, b)

    return 2 * sum(
        pair(0, j) * pair(*(i for i in range(1, 4) if i != j)) for j in range(1, 4)
    )


def local_checks(exe):
    archive = json.loads((root / "third-order/constant-forms/ward.json").read_text())
    e = [tuple(int(i == j) for j in range(5)) for i in range(5)]
    k, ell, u, v, w = e
    soft_sets = [
        [(u, w), (v, w)] * 2,
        [(u, w), (v, w), (w, total(u, scaled(-1, v))), (v, total(u, w))],
    ]
    lines, tests = [], []
    for vectors in (0, 2):
        book = archive["rank_certificates"][vectors]["basis"]
        data = archive["positive_current_primitive"][-1 - vectors // 2]
        assert data["vectors"] == vectors
        cases = []
        for soft in soft_sets:
            m = scaled(-1, total(k, ell, *(q for q, a in soft)))
            c = F(3, 10) * polar(soft)
            assert c
            # All cases saturate normal balance, so no higher soft order enters.
            if vectors == 0:
                indices = product(e[2:], repeat=3)
            else:
                indices = [
                    (scaled(-1, ell), k, k),
                    *((a, k, b) for a, b in product(e[2:], repeat=2)),
                    *((scaled(-1, ell), a, b) for a, b in product(e[2:], repeat=2)),
                ]
            for a, b, h in indices:
                if vectors == 0:
                    cubic = volume(k, a, ell, b, h)
                else:
                    p = scaled(-1, total(k, ell))
                    cubic = dot(p, a) * dot(h, b) - dot(p, b) * dot(h, a)
                waves = [(k, a), (ell, b), (m, h), *soft]
                cases.append(
                    " ".join(str(i) for pair in waves for t in pair for i in t)
                )
                tests.append((data, c * cubic))
        lines.append(" ".join(map(str, [len(book), *book, len(cases)])))
        lines.extend(cases)
    rows = subprocess.check_output(
        [exe], text=True, input="\n".join(lines) + "\n"
    ).splitlines()
    for (data, expected), row in zip(tests, rows, strict=True):
        values = list(map(int, row.split()))
        assert len(values) == len(data["numerators"])
        assert -F(dot(values, data["numerators"]), data["denominator"]) == expected
    print(
        "K controls",
        len(tests),
        "nonzero",
        sum(bool(c) for _, c in tests),
        "polarized d^2",
        *(polar(soft) for soft in soft_sets),
    )


def jacobi(r, s):
    t = 1, -r, -s

    def j(a, b):
        return sum(t[i] ** a * (t[i - 2] - t[i - 1]) ** b for i in range(3))

    return [j(m, 12 - m) + j(12 - m, m) for m in (1, 3, 5)]


def basis(r, s):
    t = -r, -s, 1, 0
    u = [4 * x - sum(t) for x in t]
    v = prod(a - b for a, b in combinations(t, 2))
    p, q, r = (sum(prod(c) for c in combinations(u, j)) for j in (2, 3, 4))
    return v * p**3, v * q**2, v * p * r


def replay(exe):
    weighted = {(1, 2): F(), (2, 3): F(), (1, 3): F()}
    for shape, scalar, symmetry in SHAPES:
        rows = subprocess.check_output([exe, shape, "5"], text=True).splitlines()
        for frame, row in zip(weighted, rows, strict=True):
            key, r, s, count, live, controls, passed, mean = row.split()
            assert key == shape and (int(r), int(s)) == frame
            assert int(count) >= int(live) > 0 and int(controls) >= int(passed) > 0
            weighted[frame] += F(mean) / (scalar * symmetry)
            print(row, flush=True)
    minor = volume(*(basis(*f) for f in weighted))
    print("alternating minor", minor)
    assert minor
    print("weighted", *weighted.values())
    results = set()
    for f, w in weighted.items():
        a, b, c = jacobi(*f)
        assert a and 3 * a + 55 * b + 198 * c == 0
        graph = 48 * w
        cross = -F(6200209, 45831035250) * b - F(323, 2252250) * c
        x = -(graph + cross) / a
        print("frame", f, "J", a, b, c, "T", graph, "c5 mixed", x)
        results.add(x)
    assert results == {-F(19736083, 1229799445875)}
    print("c5 d^5", F(6**5, factorial(11)), "d^2 V", results.pop())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    local_checks(sys.argv[2])
    replay(sys.argv[1])
