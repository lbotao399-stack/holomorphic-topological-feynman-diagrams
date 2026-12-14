"""Signed cube currents, four-symbol reconstruction and directional supports."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from math import comb
import gzip, json, sys, os
from flint import fmpq_mat, fmpq

CUBE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CUBE))
import evaluate
from direct import CurrentRelations, ROWS, certify, encoded
from current_190 import flat, packed, combine, scale


def load(p):
    return json.loads(Path(p).read_bytes())


def section(label, proof):
    with gzip.open("pivot.gz", "rb") as src:
        h = sha256()
        n = 0
        for line in src:
            h.update(line)
            n += 1
    assert (
        n == sum(v[-1] for v in proof["terminal"]) and h.hexdigest() == proof["sha256"]
    )
    parts = []
    for name in evaluate.FILES:
        meta, rows = evaluate.load(name)
        meta.pop("blocks")
        parts.append(meta)
    total = load("total.words.json")
    assert total["name"] == "total"
    assert total["channels"] == total["moment_basis"] and set(total["channels"]) <= {
        "1",
        "z3",
        "z5",
        "z3*z3",
        "z7",
    }
    joined = evaluate.join()
    assert len(joined) == total["rows"] and evaluate.digest(joined) == total["digest"]
    fields = [
        "name",
        "rows",
        "digest",
        "polynomial_checks",
        "partial_rows",
        "diagonal_terms",
        "moment_basis",
        "channels",
    ]
    summary = {k: total[k] for k in fields}
    summary["word_digest"] = evaluate.digest(total)
    return dict(bridges=load("bridges.json"), parts=parts, total=summary)


def reconstruct(K, F, D, h, rel):
    return rel.reconstruct(
        K, {34: F, 38: combine((Q(1, 2), D), (-Q(1, 2), K), (Q(1, 2), h)), 47: h}
    )


def supports(z, E):
    u = [w[0].get("F", 0) for w in z]
    v = [w[0].get("D", 0) for w in z]
    for k, (a, b, c) in enumerate(z):
        assert [t.get("F", 0) for t in (a, b, c)] == [u[k], -u[k], 0]
        assert [t.get("D", 0) for t in (a, b, c)] == [v[k], v[k], 2 * v[k]]
    pairs = [
        (i, j) for i, j in combinations(range(16), 2) if u[i] * v[j] != u[j] * v[i]
    ]

    def pad(S):
        a = list(range(12))
        for j, (x, y) in enumerate(E):
            if j not in S:
                a = [a[x] if w == a[y] else w for w in a]
        return len(set(a[8:])) == 4

    counts = []
    first = None
    for k in range(17):
        hits = [
            S
            for S in combinations(range(16), k)
            if pad(S) and any(a in S and b in S for a, b in pairs)
        ]
        if hits and first is None:
            first = hits
        counts.append(len(hits))
    assert len(pairs) == 60 and counts[6] == 36 and not any(counts[:6])
    return dict(
        u=list(map(str, u)), v=list(map(str, v)), pairs=pairs, padded=counts, six=first
    )


def tensor(rows):
    rel = CurrentRelations(ROWS[298])
    assert rel.free == [34, 38, 47] and rel.rank == 45 and len(rel.rows) == 153
    letters = ("K", "F", "D", "h")
    symbolic = reconstruct(*({k: Q(1)} for k in letters), rel)
    cases = load(CUBE.parent / "cube_first.json")["tensor"]
    for x, y in zip(flat(symbolic), flat(cases), strict=True):
        r = combine(
            (1, {k: w for k, w in x.items() if k != "h"}),
            (Q(3, 8) * x.get("h", 0), {"K": Q(1)}),
        )
        assert [r.get(k, 0) for k in letters[:3]] == list(map(Q, y))
    assert sum("F" in w for w in flat(symbolic)) == 16
    K, F, D = ({k: Q(w) for k, w in r.items()} for r in rows)
    actual = reconstruct(K, F, D, scale(Q(3, 8), K), rel)
    checks = certify(flat(actual))
    assert checks["row_rank"] == 3

    def convert(a):
        return fmpq(a.numerator, a.denominator)

    M = fmpq_mat(
        [[convert(r.get(k, Q(0))) for k in checks["columns"]] for r in [K, F, D]]
    )
    for J in combinations(range(5), 3):
        det = fmpq_mat([[M[i, j] for j in J] for i in range(3)]).det()
        if det:
            break
    assert det
    return dict(
        index=298,
        bare=encoded(K),
        currents=packed(actual),
        checks=checks,
        determinant=dict(columns=[checks["columns"][i] for i in J], value=str(det)),
        supports=supports(symbolic, ROWS[298]["edges"]),
        weighted=packed(symbolic),
    )


def main():
    pivot = load("both.json")
    data = dict(pivot=pivot)
    for label in "FD":
        os.chdir(label)
        data[label] = section(label, pivot["receipts"][label])
        os.chdir("..")
    sets = [load(CUBE / "result.json"), data["F"], data["D"]]
    data["tensor"] = tensor([entry["total"]["channels"] for entry in sets])
    return data


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
