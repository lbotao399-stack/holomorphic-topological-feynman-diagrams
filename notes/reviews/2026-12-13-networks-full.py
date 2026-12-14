"""Stream all marked interpolations through one instance of the independent solver."""

from fractions import Fraction
from hashlib import sha256
from importlib import import_module
import json, re, subprocess, sys, tempfile
from pathlib import Path

review = import_module("2026-12-13-networks")
old, home, P = review.old, review.home, review.P


def bounds(cases):
    from math import comb
    from itertools import combinations
    from collections import Counter

    counts = Counter(L[0] for L in cases)
    assert counts == {1: 151, 2: 175, 3: 111}
    trees = [0, 1]
    for e in range(2, 13):
        trees.append(sum(trees[k] * trees[e - k] for k in range(1, e)))
        assert trees[e] == comb(2 * e - 2, e - 1) // e
    examples = []
    for r in range(4):
        V = 14 + 2 * r
        triples = sum(0 in t or V - 1 in t for t in combinations(range(V), 3))
        assert triples == (V - 2) ** 2
        for N in range(5):
            simultaneous = triples
            per_graph = []
            for L in (1, 2, 3):
                E = 3 * r + L
                monomials = 0
                degree = 0
                for i in range(N + 1):
                    for j in range(N + 1 - i):
                        for k in range(N + 1 - i - j):
                            multiplicity = (
                                comb(E + i - 1, i)
                                * comb(E + j - 1, j)
                                * comb(E + k - 1, k)
                            )
                            monomials += multiplicity
                            degree += (6 + r + i) * multiplicity
                assert monomials == comb(3 * E + N, N)
                assert degree == (6 + r) * monomials + E * (
                    comb(3 * E + N, N - 1) if N else 0
                )
                size = 1 + triples + degree
                simultaneous += degree * counts[L] * trees[E]
                per_graph.append(
                    dict(
                        edges=E,
                        expressions=counts[L] * trees[E],
                        monomials=monomials,
                        grid=size,
                    )
                )
            examples.append(
                dict(
                    added_loops=r,
                    order=N,
                    by_length=per_graph,
                    all_grid=simultaneous + 1,
                )
            )
    return examples


def run(cache):
    archive = json.loads((home / "networks/marked.json").read_bytes())
    vectors = [old.source(seed) for seed in (-1, -2, -3)]
    assert vectors == archive["matrices"]
    cases = review.census()
    assert list(sorted(cases)) == sorted(tuple(x["lengths"]) for x in archive["cases"])
    control = json.loads(Path(review.__file__).with_suffix(".json").read_bytes())
    prior = {tuple(row["lengths"]): row for row in control["integration"]}
    records = []
    with tempfile.TemporaryDirectory() as work, tempfile.TemporaryFile(mode="w+") as f:
        prefix, mark, _ = (
            Path(old.__file__).with_suffix(".cpp").read_text().partition("int main(){")
        )
        assert mark
        (Path(work) / "cycle-audit.hpp").write_text(prefix)
        exe = Path(work) / "cycle"
        subprocess.run(
            [
                "c++",
                "-O3",
                "-std=c++17",
                "-I",
                work,
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                str(exe),
            ],
            check=True,
        )
        table = (home.parents[1] / "k5/tables/K5_q9.json").read_bytes()
        assert sha256(table).hexdigest() == archive["period_sha256"]
        n = 0
        for m in re.finditer(rb'\[\[[1-8](?:,[1-8]){9}\],"[^"]*",\{[^}]*\}\]', table):
            a, _, channels = json.loads(m[0])
            row = []
            for ch in ("1", "z3", "z5"):
                v = Fraction(channels.get(ch, 0))
                row.append(v.numerator * pow(v.denominator, -1, P) % P)
            print(*a, *row, file=f)
            n += 1
        assert n == 136940
        del table
        for j, z in enumerate(archive["cases"]):
            L = tuple(z["lengths"])
            if L in prior or (cache / f"{j}.json").exists():
                continue
            print(old.geometry(L, False), *L, file=f)
            for rows in vectors:
                for i, row in enumerate(rows):
                    if i != 4:
                        print(*(x if i < 4 else x // P for x in row), file=f)
        f.seek(0)
        with subprocess.Popen([str(exe)], stdin=f, stdout=subprocess.PIPE) as job:
            nodes, supported = map(int, job.stdout.readline().split())
            assert nodes == archive["nodes"] and supported == archive["supported"]
            for j, z in enumerate(archive["cases"]):
                L = tuple(z["lengths"])
                path = cache / f"{j}.json"
                if L in prior:
                    obs = prior[L]
                elif path.exists():
                    obs = json.loads(path.read_bytes())
                else:
                    vals = [
                        list(map(int, job.stdout.readline().split())) for _ in range(3)
                    ]
                    data = job.stdout.read(12 * supported)
                    assert len(data) == 12 * supported
                    obs = dict(
                        lengths=list(L),
                        residues=vals,
                        nodes=nodes,
                        supported=supported,
                        sha256=sha256(data).hexdigest(),
                    )
                assert obs["nodes"] == nodes and obs["supported"] == supported
                assert all(z[k] == obs[k] for k in ("lengths", "residues", "sha256"))
                det = old.reduce([r.copy() for r in obs["residues"]])
                assert det == z["det"] and det
                if L not in prior and not path.exists():
                    tmp = path.with_suffix(".tmp")
                    tmp.write_text(json.dumps(obs, sort_keys=True))
                    tmp.replace(path)
                records.append([list(L), obs["residues"], obs["sha256"], det])
                print(j, det, file=sys.stderr, flush=True)
            assert job.stdout.read() == b"" and job.wait() == 0
    digest = lambda x: sha256(json.dumps(x, separators=(",", ":")).encode()).hexdigest()
    return dict(
        total=len(records),
        bounds=bounds(cases),
        prior=len(prior),
        new=len(records) - len(prior),
        nodes=nodes,
        supported=supported,
        table_rows=n,
        channel_entries=len(records) * 9,
        polynomial_entries=len(records) * 3 * supported,
        full_sha256=digest(records),
        polynomials_sha256=digest([r[2] for r in records]),
        channels_sha256=digest([r[1] for r in records]),
        determinants_sha256=digest([r[3] for r in records]),
    )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as temporary:
        cache = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(temporary)
        cache.mkdir(exist_ok=True, parents=True)
        print(json.dumps(run(cache), indent=1, sort_keys=True))
