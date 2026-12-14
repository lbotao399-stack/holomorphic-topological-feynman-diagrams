"""Independent construction using integral cycles and simultaneous complementary minors."""

from collections import deque
from functools import cache
from hashlib import sha256
from itertools import combinations
import json
from math import comb, prod
from pathlib import Path

from flint import fmpz_mat as Matrix

ROOT = Path(__file__).resolve().parent


def cycles(edges):
    """Integral cycle basis from shortest paths in one greedy tree."""
    V = 1 + max(max(e) for e in edges)
    B = Matrix([[int(a == v) - int(b == v) for v in range(V - 1)] for a, b in edges])
    tree = [[] for _ in range(V)]
    basis = []
    for j, (a, b) in enumerate(edges):
        parent = {b: None}
        todo = deque([b])
        while todo:
            x = todo.popleft()
            for y, k, sign in tree[x]:
                if y not in parent:
                    parent[y] = (x, k, sign)
                    todo.append(y)
        if a not in parent:
            tree[a].append((b, j, 1))
            tree[b].append((a, j, -1))
        else:
            row = [0] * len(edges)
            row[j] = 1
            while a != b:
                a, k, sign = parent[a]
                row[k] = sign
            basis.append(row)
    assert len(basis) == len(edges) - V + 1
    if Matrix(B.transpose().tolist() + basis).det() < 0:
        basis[0] = [-x for x in basis[0]]
    C = Matrix(basis)
    assert C * B == Matrix(C.nrows(), V - 1)
    assert (C * C.transpose()).det() == (B.transpose() * B).det()
    return B, C


def colored(C, H):
    """For every omission, partition all other cycle columns by augmenting paths."""
    n, N = C.nrows(), C.ncols()
    assert N == n * H + 1
    rows = C.transpose().tolist()

    @cache
    def independent(s):
        return not s or (len(s) <= n and Matrix([rows[i] for i in s]).rank() == len(s))

    sequences = []
    for omit in range(N):
        groups = [set() for _ in range(H)]
        for add in range(N):
            if add == omit:
                continue
            todo = deque([add])
            prev = {add: None}
            success = False
            while todo and not success:
                i = todo.popleft()
                for j, s in enumerate(groups):
                    if i in s:
                        continue
                    if independent(frozenset(s | {i})):
                        groups[j].add(i)
                        while prev[i] is not None:
                            i0, h = prev[i]
                            groups[h].remove(i)
                            groups[h].add(i0)
                            i = i0
                        success = True
                        break
                    for y in sorted(s):
                        if y not in prev and independent(frozenset((s - {y}) | {i})):
                            prev[y] = i, j
                            todo.append(y)
            if not success:
                blocked = sorted(prev)
                rank = Matrix([rows[i] for i in blocked]).rank()
                assert len(blocked) > H * rank
                return None, dict(omitted=omit, blocked=blocked, rank=rank)
        assert all(len(s) == n and independent(frozenset(s)) for s in groups)
        assert set.union(*groups) == set(range(N)) - {omit}
        sequences.append(
            [next((j for j, s in enumerate(groups) if i in s), -1) for i in range(N)]
        )
    return sequences, None


def simultaneous(C, H, sequences):
    """Choose component directions, keeping every omission completable."""
    n, N = C.nrows(), C.ncols()
    choices = [i for k in range(1, N) for i in (k, -k)]
    columns = [[int(v) for v in row] for row in C.transpose().tolist()]

    def column(e, g):
        return [a * b for a in g for b in columns[e]]

    bases = [[[int(j == h) for j in range(H)] for h in seq] for seq in sequences]

    def arrange(h):
        return Matrix([column(e, bases[h][e]) for e in range(N) if e != h])

    assert all(abs(arrange(h).det()) == 1 for h in range(N))
    g = []
    for e in range(N):
        forms = []
        for h in range(N):
            if h == e:
                continue
            inv = arrange(h).inv()
            f = [
                sum(columns[e][r] * inv[j * n + r, e - int(h < e)] for r in range(n))
                for j in range(H)
            ]
            assert f[sequences[h][e]] == 1
            forms.append(f)
        x = [1]
        for j in range(1, H):
            live = [f for f in forms if f[j] and not any(f[j + 1 :])]
            bad = {-sum(a * b for a, b in zip(f, x)) / f[j] for f in live}
            x.append(next(k for k in choices if k not in bad))
        assert all(sum(a * b for a, b in zip(f, x)) for f in forms)
        assert all(x) and max(map(abs, x)) <= (N + 1) // 2
        g.append(x)
        for h in range(N):
            if h != e:
                bases[h][e] = x
    minors = [(-1) ** h * int(arrange(h).det()) for h in range(N)]
    assert all(minors)
    return g, minors


def frame(edges, H):
    B, C = cycles(edges)
    n, N = C.nrows(), C.ncols()
    seq, blocked = colored(C, H)
    if blocked:
        return blocked
    g, minors = simultaneous(C, H, seq)
    Y = Matrix([[a * b for a in x] for x, b in zip(g, minors)])
    assert C * Y == Matrix(n, H)
    sources = B.transpose() * Y
    potentials = (B.transpose() * B).inv() * sources
    assert B * potentials == Y
    psi = Matrix(
        [[C[r, e] * Y[e, j] for e in range(N)] for j in range(H) for r in range(n)]
    )
    det = prod(minors)
    for e in range(N):
        assert Matrix([[int(i == e) for i in range(N)]] + psi.tolist()).det() == det
    features = Matrix(
        [[C[i, e] * C[j, e] for e in range(N)] for i in range(n) for j in range(i + 1)]
    )
    R = features.rank()
    w = [sum(C[i, e] ** 2 for i in range(n)) for e in range(N)]
    assert min(w) > 0
    assert Matrix([w] + psi.tolist()).det() == sum(w) * det
    r = min(n, H)
    return dict(
        n=n,
        H=H,
        R=R,
        word=min(R - 1, n * r - comb(r, 2)),
        directions=g,
        minor=minors,
        cofactor=det,
        tree_count=int((C * C.transpose()).det()),
        source=[[int(x) for x in row] for row in sources.tolist()],
    )


def subdivide(edges, lengths):
    v = 1 + max(max(e) for e in edges)
    out = []
    for (s, t), length in zip(edges, lengths, strict=True):
        path = [s, *range(v, v + length - 1), t]
        v += length - 1
        out.extend(zip(path, path[1:]))
    return out


def audit():
    cases = json.loads((ROOT / "2026-12-13-source-support-weight.json").read_text())[
        "cores"
    ]
    results = []
    for i, row in enumerate(cases):
        for H in (2, 3):
            sample = row[f"H{H}"]
            if not sample:
                continue
            edges = subdivide(
                row["edges"],
                [1 + (i in sample["split"]) for i in range(len(row["edges"]))],
            )
            value = frame(edges, H)
            assert value["n"] == 6
            results.append([i, H, value])
    assert len(results) == 119
    extra = []
    for H in range(2, 10):
        e = subdivide(list(combinations(range(4), 2)), [2, 1, 1, H - 1, H - 1, H - 1])
        extra.append(["tetrahedron", H, frame(e, H)])
    for H in range(1, 10):
        e = [(j, (j + 1) % (H + 1)) for j in range(H + 1)]
        extra.append(["cycle", H, frame(e, H)])
    for n in range(2, 10):
        extra.append(["parallel", n, frame([(0, 1)] * (n + 1), 1)])
    assert all(v["cofactor"] for _, _, v in extra)
    invalid = []
    for H in range(2, 10):
        edges = subdivide([(0, 1)] * 3, [H + 1, H - 1, 1])
        invalid.append(frame(edges, H))
    assert all("blocked" in x for x in invalid)

    def summarize(rows):
        return dict(
            tested=len(rows),
            word_bound_counts={
                w: sum(v["word"] == w for _, _, v in rows)
                for w in sorted(set(v["word"] for _, _, v in rows))
            },
            maximum_direction=max(
                abs(a) for _, _, v in rows for x in v["directions"] for a in x
            ),
            total_minors=sum(len(v["minor"]) for _, _, v in rows),
            maximum_source=max(
                abs(a)
                for _, _, v in rows
                for x in v["source"] + [[-sum(z) for z in zip(*v["source"])]]
                for a in x
            ),
            sha256=sha256(
                json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
            ).hexdigest(),
        )

    return dict(
        six=summarize(results),
        extra=summarize(extra),
        example=results[0],
        invalid=invalid,
    )


if __name__ == "__main__":
    print(json.dumps(audit(), sort_keys=True, indent=1))
