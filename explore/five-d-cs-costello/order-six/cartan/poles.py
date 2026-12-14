"""Tripod integration with the sharp physical pole order on fourteen six-loop cores."""

from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from itertools import product
from math import comb, prod
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess, json

from flint import fmpq as Q, nmod_mat
from orbits import evaluator, helper, setup
from tripod import add, scale, moments, quadrature, tripod

HERE = Path(__file__).resolve().parent
P = helper["p"]
GRID = [k for k in product(range(7), repeat=3) if sum(k) <= 11]


def field(x):
    x = Q(x)
    return int(x.p) * pow(int(x.q), -1, P) % P


def reduced_moments(a):
    """Multiply the numerator of the earlier rule by the sixth power of the star determinant."""
    full = moments(a)
    powers = [
        (k, comb(6, k[0]) * comb(6 - k[0], k[1]))
        for k in product(range(7), repeat=3)
        if sum(k) == 6
    ]
    return {
        key: add(
            *(
                scale(c, full[tuple(x + 6 - y for x, y in zip(key, k))])
                for k, c in powers
            )
        )
        for key in GRID
    }


def evaluate(exe, g, edges, rows):
    # The six-row orbit evaluator is used in fixed edge order with only the
    # three physical rows filled. The ordinary density omits the common root.
    points = " ".join(
        str(x) for k in GRID for x in [*(1 + n for n in k), *range(4, 16)]
    )
    lines = [" ".join(map(str, helper["nodes"] + helper["weights"]))]
    for item in setup(edges, g, rows):
        lines.append(item + " " + str(len(GRID)) + " " + points)
    return subprocess.check_output([exe], input=("\n".join(lines) + "\n").encode())


def analyze(raw, g, edges, rows):
    star, U, a = tripod(edges, list(range(1, 16)), 0)
    assert star == [0, 1, 2]
    weights = quadrature(a, reduced_moments(a))
    factors = []
    for k in GRID:
        x, y, z = [1 + n + field(t) for n, t in zip(k, a)]
        u = field(U) * (x * y + x * z + y * z) % P
        assert u
        factors.append(pow(u, 7, P))
    rule = nmod_mat([[field(c) for c in weights[k]] for k in GRID], P).transpose()
    post = json.loads((HERE / "post.json").read_text()) if g == 64 else None
    total = nmod_mat(len(GRID), 3, P)
    for line, term in zip(raw.splitlines(), rows, strict=True):
        c, j, *z = map(int, line.split())
        assert c == g and j == term[0] and len(z) == 6 * len(GRID)
        assert all(x == 0 for i, x in enumerate(z) if i % 6 >= 3)
        values = nmod_mat(
            [[f * z[6 * i + d] % P for d in range(3)] for i, f in enumerate(factors)], P
        )
        if post:
            original = nmod_mat(post["per_graph"][str(j)], P)
            assert (rule * values) * pow(field(U), 6, P) == original
        total += values
    integrated = rule * total
    active = 3 if any(any(r[3][2]) for r in rows) else 2
    assert integrated.rank() == active
    # Polynomial interpolation on the line (x,1,1), tested at the root
    # of the determinant. No singular resistance enters a network solve.
    y, z = [1 + field(t) for t in a[1:]]
    root = (-field(a[0]) - y * z * pow(y + z, -1, P)) % P
    line = [0] * len(GRID)
    for x in range(1, 8):
        i = GRID.index((x - 1, 0, 0))
        line[i] = (
            prod((root - h) * pow(x - h, -1, P) for h in range(1, 8) if h != x) % P
        )
    at_root = [int(v) for v in (nmod_mat([line], P) * total).tolist()[0]]
    assert all(at_root[:active]) and not any(at_root[active:])
    difference = nmod_mat(
        [
            [
                (
                    (-1) ** (sum(k) - sum(j)) * prod(comb(x, y) for x, y in zip(k, j))
                    if all(x >= y for x, y in zip(k, j))
                    else 0
                )
                for j in GRID
            ]
            for k in GRID
        ],
        P,
    )
    coeff = (difference * total).tolist()
    high = []
    for d in range(active):
        support = [k for k, row in zip(GRID, coeff) if row[d]]
        high.append(
            [max(k[j] for k in support) for j in range(3)] + [max(map(sum, support))]
        )
    if g == 59:
        assert high[:2] == [[6, 6, 6, 11]] * 2
    return dict(
        placements=len(rows),
        digest=sha256(raw).hexdigest(),
        root=root,
        at_root=at_root,
        degrees=high,
        rank=active,
        matrix=[[int(v) for v in r] for r in integrated.tolist()],
    )


def read(path):
    stream = Path(path).read_bytes()
    assert (
        sha256(stream).hexdigest()
        == json.loads((HERE / "star.json").read_bytes())["outputs_sha256"]
    )
    groups = {}
    for line in stream.splitlines():
        y = json.loads(line)
        if isinstance(y, list):
            j, g, m, D, W = y
            groups.setdefault(g, []).append([j, m, D, W + [[0] * 36] * 3, None])
    assert len(groups) == 14 and sum(map(len, groups.values())) == 598
    cores = json.loads((HERE.parent / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ]
    return groups, cores


def main(path, jobs, cache=None):
    groups, cores = read(path)
    # Reuse only rows already authenticated by the committed receipt.
    expected = {}
    if cache is not None:
        cache.mkdir(parents=True, exist_ok=True)
        certificate = HERE / "poles.json"
        if certificate.exists():
            expected = json.loads(certificate.read_text())["cores"]
    with TemporaryDirectory() as d:
        exe = evaluator(Path(d))

        def check(g):
            E = cores[g]["edges"]
            rows = groups[g]
            if cache is not None:
                file = cache / str(g)
                if file.exists():
                    saved = file.read_bytes()
                    if sha256(saved).hexdigest() == expected.get(str(g), {}).get(
                        "digest"
                    ):
                        return analyze(saved, g, E, rows)
            raw = evaluate(exe, g, E, rows)
            result = analyze(raw, g, E, rows)
            if cache is not None and not file.exists():
                with file.open("xb") as stream:
                    stream.write(raw)
            return result

        ids = sorted(groups, key=lambda g: -len(groups[g]))
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            out = dict(zip(ids, pool.map(check, ids), strict=True))
    return receipt(out)


def receipt(out):
    return dict(
        prime=P,
        nodes=len(GRID),
        rank=sum(r["rank"] for r in out.values()),
        cores=dict(sorted(out.items())),
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("path")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument(
        "--cache", type=Path, help="save or reuse verified per-core evaluation streams"
    )
    args = parser.parse_args()
    print(json.dumps(main(args.path, args.jobs, args.cache), indent=2))
