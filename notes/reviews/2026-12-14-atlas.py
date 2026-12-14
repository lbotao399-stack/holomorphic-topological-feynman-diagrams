"""Independent support and finite-field checks for all 32 Cartan disk lifts."""

from pathlib import Path
import json, sys, subprocess, tempfile
from fractions import Fraction as Q
from hashlib import sha256
from itertools import permutations
from math import comb, factorial, isqrt, prod

base = Path(__file__).resolve().parents[2] / "explore/five-d-cs-costello/order-six"
cartan = base / "cartan"
sys.path.insert(0, str(base / "planar/triangle"))
import tri


def prime(p):
    return p >= 2 and all(p % k for k in range(2, isqrt(p) + 1))


def generate(p):
    q = p - 1
    factors = set()
    for k in range(2, isqrt(p) + 1):
        if q % k == 0:
            factors.add(k)
            while q % k == 0:
                q //= k
    if q > 1:
        factors.add(q)
    return next(
        t for t in range(2, p) if all(pow(t, (p - 1) // d, p) != 1 for d in factors)
    )


def data(docs):
    qs = docs["primes"]
    assert len(set(qs)) == 9 and all(
        prime(p) and 10**9 < p < 2**30 and (p - 1) % 16384 == 0 for p in qs
    )
    assert all(pow(generate(p), (p - 1) // 2, p) == p - 1 for p in qs)
    lines = [qs]
    graphs = tri.tri(6)
    for id, row in docs["disks"].items():
        D = tri.diags(graphs[int(id)])
        assert D == sorted(D) and len(D) == 18
        n = [sum(a in edge for edge in D) for a in range(9)]
        weights = [x - y for x, y in zip([5, 7, 6] + [12] * 6, n)]
        assert max(weights[:3]) <= 5 and max(weights[3:]) <= 8 and min(weights) >= 0
        spokes = [j for i, j in D if i < 3]
        A = set(spokes)
        B = set(range(3, 9)) - A
        assert max(spokes.count(j) for j in A) <= 2
        assert any(
            all(tuple(sorted(e)) in D for e in zip(B, M))
            for M in permutations(A, len(B))
        )
        edge_count = 18 - len(spokes)
        assert edge_count == row["interior_edges"] == sum(weights[:3])
        assert 9 <= edge_count <= 11 and sum(weights[3:]) == 54 - edge_count
        assert 16 ** (edge_count) * 8**6 < 2**63
        assert row["candidates"] < 7000000
        assert row["order"] & (row["order"] - 1) == 0
        lines.append(
            [
                id,
                row["order"],
                row["frequency_sizes"][1],
                *sum((list(e) for e in D), []),
                *weights,
                *row["trials"],
            ]
        )
    assert len(lines) == 33
    return "\n".join(" ".join(map(str, line)) for line in lines) + "\n"


def run():
    docs = json.loads((cartan / "atlas.json").read_text())
    params = data(docs)
    controls = json.loads((cartan / "factorial.json").read_text())
    for i, d in docs["disks"].items():
        assert (
            d["unit_value"]
            == next(block[i] for block in controls.values() if i in block)["value"]
        )
        if len(sys.argv) > 1:
            digest = sha256()
            path = Path(sys.argv[1]) / f"{i}.bin.zst"
            with subprocess.Popen(
                ["zstd", "-dc", str(path)], stdout=subprocess.PIPE
            ) as pipe:
                while b := pipe.stdout.read(1024 * 1024):
                    digest.update(b)
                assert pipe.wait() == 0
            assert digest.hexdigest() == d["sha256"]
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "check"
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-march=native",
                "-O3",
                "-I",
                str(cartan),
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                str(exe),
            ],
            check=True,
        )
        output = subprocess.check_output([str(exe)], input=params.encode())
    total = 0
    for line, (id, r) in zip(output.splitlines(), docs["disks"].items(), strict=True):
        i, num, lo, hi, checksum = map(int, line.split())
        assert (
            i == int(id) and num == r["candidates"] and [lo, hi] == r["frequency_sizes"]
        )
        assert r["verified_samples"] == 9 * r["order"] * 16 * ((hi + 15) // 16)
        total += num
    height = (
        comb(17, 6) * 15 * 484**3 * 28**11 * 6 * 2**5 * Q(3, 2) ** 16 * 64**18 * 8**9
    )
    assert docs["height"] == height and height + 32768 < prod(docs["primes"])
    assert 7000000 * 32768 * factorial(5) ** 3 * 6**18 < 2**127
    assert Q(9, 8) + Q(5, 24) + Q(6, 64) < Q(3, 2)
    assert Q(1, 2) + Q(6, 64) < Q(5, 8)
    assert Q(7, 8) - Q(5, 24) - Q(6, 64) > Q(9, 16)
    assert Q(3, 16) - Q(6, 64) > Q(1, 11)
    return dict(
        graphs=len(docs["disks"]),
        order_nodes=9 * total,
        control=sha256(output).hexdigest(),
        generators=[generate(p) for p in docs["primes"]],
        height=int(height),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
