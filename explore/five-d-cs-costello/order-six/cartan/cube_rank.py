"""Exact merged three-rank polynomial on the marked cube."""

import argparse
from math import prod
from itertools import combinations
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
import json, struct, subprocess, sys
import networkx as nx
import numpy as np
import cube_sign as cs
import fold
import periods5 as pos
import soft

here = Path(__file__).resolve().parent
norm = 60 * 60 * 13860
velocity = 288
probe = 1000000007
section = {
    88: 0,
    92: 3,
    89: 3,
    91: 3,
    93: 3,
    94: 3,
    100: 3,
    95: 3,
    102: 3,
    103: 3,
    96: 0,
    104: 0,
    97: 0,
    106: 0,
    99: 5,
    101: 0,
    105: 0,
}


def bounds(rep, marks, d):
    def rank(S):
        labels = list(range(8))
        c = 8
        for e, (a, b) in enumerate(rep):
            if not (S >> e) & 1 and labels[a] != labels[b]:
                labels = [labels[a] if x == labels[b] else x for x in labels]
                c -= 1
        return S.bit_count() + 1 - c

    b = [0] * 4096
    minimum = 90
    for S in range(1, 4095):
        r = rank(S)
        k = max(
            5 - rank(4095 ^ S) - ((S >> d) & 1),
            S.bit_count() - 1 + sum((S >> i) & 1 for i in marks) - 2 * r,
        )
        b[S] = min(5 * r - 1 - (k + 1) // 2, 4 * S.bit_count())
        m = sum((S >> i) & 1 for i in marks)
        gap = 15 * r - 2 * (min(22, b[S]) + m + S.bit_count()) - ((S >> d) & 1)
        minimum = min(minimum, gap)
    assert minimum > 0
    for i in range(11):
        for S in range(2048):
            if S & (1 << i):
                b[S ^ (1 << i)] = min(b[S ^ (1 << i)], b[S])
            else:
                b[S ^ (1 << i)] = min(b[S ^ (1 << i)], b[S] + 4)
    rules = {}
    for S in range(1, 2048):
        if any(b[S] == b[S ^ (1 << i)] + 4 * ((S >> i) & 1) for i in range(11)):
            continue
        if any(b[S] >= b[J] + b[S ^ J] for J in range(1, S) if J & S == J):
            continue
        rules[S] = b[S]
    return rules, minimum


def inputs(path, core=1, sections=section, choose=None):
    assert core in (0, 1, 2, 3)
    trees, terms, order = ((363, 29, 12), (384, 17, 48), (392, 45, 16), (336, 58, 4))[
        core
    ]
    data = Path(path).read_bytes()
    assert (
        sha256(data).hexdigest()
        == json.loads((here / "fold.json").read_text())["outputs_sha256"]
    )
    five = [v for line in data.splitlines() if isinstance(v := json.loads(line), dict)]
    cores, groups = fold.marked_groups(five)
    rep = cores[core]
    assert len(groups[core]) == len(sections) == terms
    G = nx.Graph(rep)
    assert nx.number_of_nodes(G) == 8
    autos = sorted(
        tuple(rep.index(tuple(sorted((p[i], p[k])))) for i, k in rep)
        for p in nx.isomorphism.GraphMatcher(G, G).isomorphisms_iter()
    )
    assert len(autos) == order
    assert (
        sum(
            nx.is_tree(nx.Graph([e for j, e in enumerate(rep) if j not in cut]))
            for cut in combinations(range(12), 5)
        )
        == trees
    )
    for row, h, _, perm, edge, _ in groups[core]:
        (term,) = row["terms"]
        j = term["j"]
        d = perm[edge]
        target = 11 if core == 1 else min(a[d] for a in autos)
        if choose is not None and target not in choose:
            continue
        _, _, labels, _, _ = pos.fractions5.paths(row, rep, h)
        l = labels[d]
        p = soft.mom[l]
        w = []
        for x, y, z in term["vectors"]:
            assert soft.bracket(x, p) == soft.bracket(y, p)
            v = Q(
                soft.bracket([3 * u + s for u, s in zip(x, z)], p) * velocity,
                16 * term["signed_denominator"],
            )
            assert v.denominator == 1
            w.append(int(v))
        maps = [a for a in autos if a[d] == target]
        assert (
            1 <= len(maps) <= 4 and len(set(labels)) == 3 and max(map(abs, w)) < 2**16
        )
        assert core != 1 or len(maps) == 4
        s = sections[j]
        assert s not in labels
        g = list(rep)
        g[s], g[11] = g[11], g[s]
        pairs, C, L, F, sg = pos.combos(row, g, h)
        assert len(pairs) == sum(abs(c) for c, *_ in pairs) <= 824
        assert len(set(four for c, four, x in pairs)) <= 330
        v = [list(r) for r in F]
        for a, z in L.items():
            v[a] = [max(abs(t), abs(t - u)) for t, u in zip(F[a], soft.mom[z])]
        assert max(abs(x) for r in v for x in r) <= 1
        assert max(sum(i * i for i in r) for r in zip(*v)) <= 4
        assert norm * trees**5 * len(pairs) * 3 * 3**7 * 2 < cs.ps[0] * cs.ps[1]
        assert sorted(L) == sorted(i if i != 11 else s for i in labels)
        rules, gap = bounds(g, L, s if d == 11 else d)
        raw, U = fold.point(row, rep, h, [pos.Q(1)] * 12)
        assert U == trees
        unit = [Q(str(v)) * norm * velocity * trees**7 for v in raw]
        assert all(v.denominator == 1 for v in unit)
        T = [(i + 1) ** 2 for i in range(12)]
        raw, U = fold.point(row, rep, h, list(map(pos.Q, T)))
        sample = [
            Q(str(v))
            * norm
            * velocity
            * int(U) ** 7
            / ((d + 1) * prod(T[i] for i in labels))
            for v in raw
        ]
        assert all(v.denominator == 1 for v in sample)
        record = dict(
            square_residues=[int(v) % probe for v in sample],
            j=j,
            d=d,
            marks=sorted(labels),
            weights=w,
            section=s,
            pairs=len(pairs),
            minimum_gap=gap,
            unit=list(map(int, unit)),
        )
        yield record, maps, rules, (row, rep, h, d, l, 1)


def reconstruct(target, info, rules, desc):
    fragment, payload, *_ = cs.tables(
        *desc, section=info["section"], pair_count=info["pairs"], normalized=True
    )
    target.parent.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory() as d:
        root = Path(d)
        (root / "generated.h").write_text(fragment)
        (root / "rules").write_text("".join(f"{k} {v}\n" for k, v in rules.items()))
        exe = root / "polynomial"
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-march=native",
                "-fopenmp",
                "-I",
                d,
                str(here / "cube_sparse.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        paths = []
        for i, p in enumerate(cs.ps[:2]):
            out = root / str(i)
            log = subprocess.check_output(
                [str(exe), str(i), str(root / "rules"), str(out)], input=payload
            )
            assert int(log.split()[0]) == p
            paths.append(out)
        subprocess.run(["cmp", *paths], check=True)
        subprocess.run(
            ["zstd", "-q", "-f", "-5", str(paths[0]), "-o", str(target)], check=True
        )


def check(target, info):
    # Each block is divisible by the 12-byte row width.
    by_power = np.zeros(5, dtype=np.int64)
    tot = 0
    T = [(i + 1) ** 2 for i in range(12)]
    s = info["section"]
    T[s], T[11] = T[11], T[s]
    powers = np.array([[pow(t, i, probe) for i in range(5)] for t in T], dtype=np.int64)
    total = negative = positive = 0
    digest = sha256()
    with subprocess.Popen(["zstd", "-dc", str(target)], stdout=subprocess.PIPE) as p:
        while block := p.stdout.read(12 * 65536):
            digest.update(block)
            row = np.frombuffer(block, dtype=[("k", "<i4"), ("v", "<i8")])
            q = row["v"]
            ids = row["k"].copy()
            assert np.all((0 <= ids) & (ids < 5**11))
            val = q % probe
            rem = np.full_like(ids, 22)
            for i in range(11):
                digit = ids % 5
                rem -= digit
                val = val * powers[i, digit] % probe
                ids //= 5
            assert rem.min() >= 0 and rem.max() <= 4
            d = info["d"] if info["d"] != 11 else info["section"]
            by_power += np.bincount((row["k"] // 5**d) % 5, minlength=5)
            tot = (tot + int(((val * powers[11, rem]) % probe).sum())) % probe
            assert len(q) and all(int(x).bit_length() <= 47 for x in (q.min(), q.max()))
            assert np.all(q != 0)
            positive += int((q > 0).sum())
            negative += int((q < 0).sum())
            total += int(q.sum())
        assert p.wait() == 0
    assert [tot * w % probe for w in info["weights"]] == info["square_residues"]
    assert [total * w for w in info["weights"]] == info["unit"]
    return dict(
        negative=negative,
        positive=positive,
        at_one=total,
        by_power=by_power.tolist(),
        sha256=digest.hexdigest(),
    )


def merge(jobs, base, output, target=11):
    header = [str(len(jobs))]
    for v, maps in jobs:
        header.append(
            " ".join(
                map(
                    str,
                    [
                        v["section"],
                        v["d"],
                        *v["marks"],
                        *v["weights"],
                        len(maps),
                        *(e for m in maps for e in m),
                    ],
                )
            )
        )
    prefix = ("\n".join(header) + "\n").encode()
    totals = [0] * 7
    with TemporaryDirectory() as d:
        exe = Path(d) / "merge"
        subprocess.run(
            ["g++", "-O3", "-std=c++17", str(here / "cube_rank.cpp"), "-o", str(exe)],
            check=True,
        )
        with subprocess.Popen(
            ["zstd", "-q", "-T1", "-f", "-5", "-o", str(output)], stdin=subprocess.PIPE
        ) as compressor:
            for b in range(1, 6):
                with subprocess.Popen(
                    [str(exe), str(target), str(b), str(b)],
                    stdin=subprocess.PIPE,
                    stdout=compressor.stdin,
                    stderr=subprocess.PIPE,
                ) as collect:
                    n = sum(v["by_power"][b - 1] for v, _ in jobs)
                    collect.stdin.write((str(n) + "\n").encode() + prefix)
                    for v, _ in jobs:
                        collect.stdin.flush()
                        path = base / str(v["j"]) / "stream.bin.zst"
                        subprocess.run(
                            ["zstd", "-dc", str(path)], stdout=collect.stdin, check=True
                        )
                        collect.stdin.write(struct.pack("<i", -1))
                    collect.stdin.close()
                    result = collect.stderr.read()
                    assert collect.wait() == 0, result
                    part = list(map(int, result.split()))
                    assert len(part) == 7
                    totals = [x + y for x, y in zip(totals, part)]
            compressor.stdin.close()
            assert compressor.wait() == 0
    digest = sha256()
    rows = 0
    with subprocess.Popen(["zstd", "-dc", str(output)], stdout=subprocess.PIPE) as f:
        while block := f.stdout.read(32 * 65536):
            digest.update(block)
            rows += len(block) // 32
        assert f.wait() == 0 and rows == totals[0]
    return dict(
        rows=rows,
        negative=totals[1::2],
        positive=totals[2::2],
        sha256=digest.hexdigest(),
    )


def main(path, base, out, cached, only):
    jobs = []
    for record, maps, rules, desc in inputs(path):
        j = record["j"]
        if only and j not in only:
            continue
        target = base / str(j) / "stream.bin.zst"
        if not cached:
            reconstruct(target, record, rules, desc)
        record.update(check(target, record))
        print(j, record["negative"], record["positive"], file=sys.stderr, flush=True)
        jobs.append((record, maps))
    assert len(jobs) == (len(only) if only else 17)
    answer = dict(denominator=norm * velocity, placements=[v for v, a in jobs])
    if out:
        answer["merged"] = merge(jobs, base, out)
    return answer


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("fold", type=Path)
    cli.add_argument("base", type=Path)
    cli.add_argument("--out", type=Path)
    cli.add_argument("--cached", action="store_true")
    cli.add_argument("--only", nargs="+", type=int)
    args = cli.parse_args()
    print(
        json.dumps(
            main(args.fold, args.base, args.out, args.cached, args.only), indent=2
        )
    )
