"""Certify all single-placement response ranks after the position integrals."""

from pathlib import Path
from tempfile import TemporaryDirectory
from collections import Counter
from hashlib import sha256
from flint import nmod_mat, fmpq_mat
import subprocess, velocity, soft, json

P = velocity.P
here = Path(velocity.__file__).parent


def support(g, m):
    chains, edges = soft.census.expanded_graph(g, [1 + x for x in m], 10)
    cuts = list(soft.critical(edges))
    if cuts:
        ((r, V, ext),) = cuts
    else:
        r, V, ext = 0, (1 << 13) - 1, 0
    assert (r, ext) in [(0, 0), (1, 0), (3, 0), (5, 1)]
    widths = []
    for i, seq in enumerate(chains):
        active = any((V >> a & 1) and (V >> b & 1) for a, b in zip(seq, seq[1:]))
        widths.append(min(2 - ext, 2 - m[i]) if active else 0)
    assert sum(widths) == {0: 27, 1: 6, 3: 18, 5: 14}[r]
    return r, widths, soft.mom[(V >> 10).bit_length() - 1] if ext else None


def prepare(path):
    raw = json.loads((here / "velocity.json").read_text())
    labels = raw["leading"]
    sizes = Counter(g for g, d, v in labels.values())
    box, pair = velocity.short()
    grids = [box, pair, [(z, x, y, w) for x, y, z, w in pair]]
    cores = {
        g["core"]: tuple((r[0], r[-1]) for r in g["chains"])
        for g in soft.load("graphs_10")
    }
    info = {}
    streams = {"top": [], "other": []}
    for j, g, m, d, W, C, f, Z in velocity.stream(path):
        active = str(j) in labels
        if active:
            assert labels[str(j)][:2] == [g, d]
        r, widths, interior = support(cores[g], m)
        pts = 27 * sizes[g] if active else sum(widths)
        grid = grids[0 if max(m) == 1 else 1 if m.index(2) < m.index(1) else 2]
        assert max(map(abs, [d] + sum(C + f, []))) < P
        fields = (
            [len(grid)]
            + [v for row in grid for v in row]
            + [g, j, d, pts]
            + m
            + sum(C + f, [])
        )
        streams["top" if active else "other"].append(" ".join(map(str, fields)))
        info[j] = (g, m, d, r, widths, pts, Z, interior)
    return info, streams


def evaluate(stream):
    src = (here.parent / "color-spans/values.cpp").read_text().split("int main()")[0]
    assert all(
        src.count(t) == 1
        for t in ("constexpr int prime = 1000000007;", "F density(", "F factor=scale;")
    )
    src = src.replace(
        "constexpr int prime = 1000000007;", f"constexpr int prime = {P};"
    )
    src = src.replace("F density(", "F velocity[12];\nF density(").replace(
        "F factor=scale;",
        "for(int i=0;i<12;++i)hol[i][0]=velocity[i];\nF factor=scale;",
    )
    with TemporaryDirectory() as name:
        d = Path(name)
        cpp = d / "eval.cpp"
        exe = d / "eval"
        cpp.write_text(src + (here / "edge_poles_main.cpp").read_text())
        subprocess.run(
            ["g++", "-std=c++17", "-O3", str(cpp), "-o", str(exe)], check=True
        )
        text = subprocess.check_output(
            [str(exe)], input="\n".join(stream) + "\n", text=True
        )
    return text


def audit(info, texts):
    raw = json.loads((here / "velocity.json").read_text())
    labels = raw["leading"]
    groups = {g: ([], [], []) for g, _, _ in labels.values()}
    kinds = Counter()
    settings = Counter()
    samples = {}
    supports = Counter()
    placements = Counter()
    edge_ranks = Counter()
    placement_ranks = Counter()
    seen = set()
    digest = []
    for key, text in texts.items():
        for line in text.splitlines():
            j, *v = map(int, line.split())
            assert j not in seen and ((str(j) in labels) == (key == "top"))
            seen.add(j)
            g, m, d, r, widths, pts, Z, interior = info[j]
            assert len(v) == 30 * pts
            mat = [v[k::30] for k in range(30)]
            n = sum(widths)
            rank = nmod_mat(mat, P).rank()
            assert rank == n
            kinds[r] += 1
            settings[r] += pts
            six = []
            coeff = [[], [], []]
            triples = [[0] * pts for _ in range(3)]
            idx = 0
            for e, (h, w) in enumerate(zip(m, widths)):
                x, y = mat[2 * e : 2 * e + 2]
                assert nmod_mat([x, y], P).rank() == w
                # Restriction modulo the single forbidden direction, when present.
                if w == 1:
                    a, b = interior if interior else soft.mom[idx - e]
                    assert all((a * u + b * v) % P == 0 for u, v in zip(x, y))
                cols = []
                for color, z in enumerate(Z):
                    a0, b0 = z[2 * idx : 2 * idx + 2]
                    u = [a0, b0] if w == 2 else [a * b0 - b * a0] if w == 1 else []
                    coeff[color] += u
                    cols.append(u)
                    if any(u):
                        supports[2 * (1 + color)] += 1
                    part = [(a0 * p + b0 * q) % P for p, q in zip(x, y)]
                    assert bool(any(part)) == bool(any(u))
                    triples[color] = [(p + q) % P for p, q in zip(triples[color], part)]
                    if color == 2 and any(u):
                        six.append([e, a0, b0])
                        groups[g][1].append(part)
                edge_ranks[fmpq_mat(cols).rank() if w else 0] += 1
                idx += 1 + h
            for k, x in enumerate(coeff):
                if any(x):
                    placements[2 * (k + 1)] += 1
            assert idx == 18
            physical = fmpq_mat(coeff).rank()
            assert nmod_mat(triples, P).rank() == physical
            placement_ranks[physical] += 1
            digest.append([j, r, widths, rank, physical])
            if key == "top":
                assert [g, d, six] == labels[str(j)]
                groups[g][0].extend(mat)
                groups[g][2].append(triples[2])
            else:
                assert not six
            values = samples.setdefault(g, [[0] * 3 for _ in range(3)])
            for k, a in enumerate(triples):
                values[k] = [(p + q) % P for p, q in zip(values[k], a[:3])]
    assert seen == set(info) and len(info) == 1143
    for g, v in samples.items():
        check = raw["check"]["controls"][str(g)]
        assert check["rank"] == nmod_mat(v, P).rank() and check["top"] == v[2]
    results = {}
    for g, (A, B, C) in sorted(groups.items()):
        s = sum(sum(y[4]) for j, y in info.items() if y[0] == g and str(j) in labels)
        assert nmod_mat(A, P).rank() == s
        assert nmod_mat(B, P).rank() == len(B)
        assert nmod_mat(C, P).rank() == len(C)
        results[g] = dict(
            points=len(C[0]),
            joint_rank=s,
            physical_edges=len(B),
            physical_placements=len(C),
        )
    return dict(
        prime=P,
        sha256={k: sha256(t.encode()).hexdigest() for k, t in texts.items()},
        strata={
            r: dict(placements=kinds[r], length_samples=settings[r])
            for r in sorted(kinds)
        },
        total_rank=sum(row[3] for row in digest),
        ranks_sha256=sha256(json.dumps(sorted(digest)).encode()).hexdigest(),
        physical=dict(
            nonzero_edges=dict(sorted(supports.items())),
            nonzero_placements=dict(sorted(placements.items())),
            by_edge=dict(sorted(edge_ranks.items())),
            by_placement=dict(sorted(placement_ranks.items())),
        ),
        leading=results,
    )


def main():
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("fold", type=Path)
    p.add_argument(
        "--cache", type=Path, help="Reuse completed sample streams or save new ones"
    )
    o = p.parse_args()
    info, streams = prepare(o.fold)
    texts = {}
    for k, stream in streams.items():
        fn = "all-edge.txt" if k == "top" else "all-other-edge.txt"
        if o.cache and (o.cache / fn).is_file():
            text = (o.cache / fn).read_text()
            ref = json.loads((here / "edge_rank.json").read_text())["sha256"][k]
            assert sha256(text.encode()).hexdigest() == ref
        else:
            text = evaluate(stream)
            if o.cache:
                o.cache.mkdir(parents=True, exist_ok=True)
                with (o.cache / fn).open("x") as f:
                    f.write(text)
        texts[k] = text
    print(json.dumps(audit(info, texts), indent=2))


if __name__ == "__main__":
    main()
