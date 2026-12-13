"""Exact four-loop source compression using the node equations and oriented path checks."""

from pathlib import Path
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from math import prod, lcm
import gzip
import json
from runpy import run_path
import sys

from flint import fmpq_mat as Rat, fmpz_mat as Int, fmpq as Q

HIGH = Path(__file__).resolve().parents[2] / "explore/circuit-general/high-four"
sys.path[:0] = [str(HIGH / "lifts"), str(HIGH / "census")]
import chart
from enumerate_four import census, skeletons, record


def sgn(p):
    return (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i + 1 :])


def matrix(vertices, edges):
    return Int([[int(v == i) - int(v == j) for i, j in edges] for v in range(vertices - 1)])


def signed_basis(B):
    # Last available spanning-tree columns, independent of the production basis.
    n, m = B.nrows(), B.ncols()
    rev = Rat([[B[j, m - 1 - i] for i in range(m)] for j in range(n)])
    echelon, rank = rev.rref()
    assert rank == n and m == n + 4
    tree = [m - 1 - next(j for j in range(m) if echelon[i, j]) for i in range(n)]
    cotree = [j for j in range(m) if j not in tree]
    raw = []
    for x in cotree:
        row = [int(i == x) for i in range(m)]
        for i, j in enumerate(tree):
            row[j] = -int(echelon[i, m - 1 - x])
        raw.append(row)
    assert B * Int(raw).transpose() == Int(n, 4)
    signed = Int(B.tolist() + raw).det()
    assert signed
    if signed < 0:
        raw[0] = [-v for v in raw[0]]
    return raw


def direct(edges, sources, t, omit):
    """Integer numerator via reduced potential Laplacian and derivative of the flow."""
    n = len(sources)
    d = len(sources[0])
    m = len(edges)
    assert m == 4 * d + 1 and all(sum(w) == 0 for w in zip(*sources))
    B = matrix(n, edges)
    K = Rat([[Q(int(i == j), t[i]) for j in range(m)] for i in range(m)])
    L = Rat(B) * K
    V = L * Rat(B.transpose())
    U = V.det() * prod(t)
    assert U.denominator == 1 and U > 0
    U = int(U)
    R = V.solve(L).transpose()
    currents = (R * Rat(sources[:-1]) * U).numer_denom()
    defect = ((R * L - K) * U).numer_denom()
    assert currents[1] == defect[1] == 1
    # Pivot the flow response into its four independent rows. Their complement
    # is a spanning tree, and the tree determinant fixes the cotree orientation.
    E, rank = Rat(defect[0].transpose()).rref()
    assert rank == 4
    J = [next(j for j in range(m) if E[i, j]) for i in range(4)]
    T = [j for j in range(m) if j not in J]
    tree = Int([[B[i, j] for j in T] for i in range(n - 1)])
    sigma = sgn(T + J) * int(tree.det())
    assert abs(sigma) == 1
    M = defect[0].tolist()
    Y = currents[0].transpose().tolist()
    raw = Int([[M[j][x] * row[x] for x in range(m) if x != omit] for row in Y for j in J])
    numerator = raw.det() * sigma**d * (-1) ** omit
    denominator = t[omit] * U ** (7 * d - 4)
    p, r = divmod(numerator, denominator)
    assert r == 0
    RU = (R * U).numer_denom()
    assert RU[1] == 1
    return U, int(p), RU[0], currents[0].tolist()


@lru_cache(maxsize=1024)
def base(sk, lengths, seed):
    d = (sum(lengths) - 1) // 4
    spec = skeletons()[sk]
    it = iter(lengths)
    row = tuple(tuple(next(it) for _ in range(m)) for m in spec[2])
    g = record(d, 0, sk, spec, row)
    assert g["lengths"] == lengths
    if isinstance(seed, int):
        src = chart.frame(d, sk, seed)
    else:
        assert len(seed) == len(g["bivalent"]) and all(len(row) == d for row in seed)
        src = [[0] * d for _ in spec[0]] + [list(row) for row in seed]
        assert len(src) == 4 * d - 2 and all(not sum(col) for col in zip(*src))
    B = matrix(len(src), g["edges"])
    signatures = {tuple(i for i, e in enumerate(g["edges"]) if v in e): v for v in range(len(src))}
    assert len(signatures) == len(src)
    return g, src, signed_basis(B), signatures


def verify_all_currents(old, src, image, edge, paths, t, T, U, Ru, Y_top, y_base):
    """Reconstruct every original current with endpoint re-injection.
    Ru is U times the base node response and Y_top is U times the target current.
    Work over integers by clearing the split denominators in one batch.
    """
    d = len(old[0])
    D = len(src[0])
    common = lcm(*(T[i] for i, p in enumerate(paths) if len(p) > 1))
    effective = [[common * a for a in src[image[v]]] for v in range(len(old))]
    pieces = []
    for i, path in enumerate(paths):
        a, b = edge[i]
        offset = [0] * D
        mean = [0] * D
        prefix = []
        for j, tail, head, sgn_edge in path:
            prefix.append(offset)
            mean = [x + y * t[j] for x, y in zip(mean, offset)]
            offset = [x + y for x, y in zip(offset, src[head])] if head != image[b] else offset
        assert not any(x * common % T[i] for x in mean)
        mean = [x * common // T[i] for x in mean]
        for k in range(D):
            effective[a][k] += mean[k]
            effective[b][k] += common * offset[k] - mean[k]
        pieces.append((mean, prefix))
    assert all(sum(c) == 0 for c in zip(*effective))
    assert all(effective[i][:d] == [common * v for v in old[i]] for i in range(len(old)))
    weighted = (Ru * Int(effective[:-1])).tolist()
    for i, path in enumerate(paths):
        mean, prefix = pieces[i]
        assert weighted[i][:d] == [common * x for x in y_base[i]]
        for (j, tail, head, sgn_edge), V in zip(path, prefix):
            assert all(
                common * sgn_edge * Y_top[j][a] == weighted[i][a] + U * (common * V[a] - mean[a])
                for a in range(D)
            )
    return sum(map(len, paths)) * D


def proof(D, target, line):
    dimension, index, sk, ls, seed, owner, scale, bivalent = line
    assert (D, target["index"], target["sk"]) == (dimension, index, sk)
    g, old, C, signatures = base(sk, tuple(ls), seed)
    d = len(old[0])
    edge = g["edges"]
    edges = target["edges"]
    assert 3 <= d <= D and len(owner) == len(edges) and set(owner) == set(range(len(edge)))
    assert len(bivalent) == len(target["bivalent"])
    src = [[0] * D for _ in range(4 * D - 2 - len(bivalent))] + bivalent
    assert len(src) == 4 * D - 2 and all(len(row) == D for row in src)
    assert all(not sum(col) for col in zip(*src))
    # Read the embedding solely from the partition of the actual target edges.
    around = [[] for _ in src]
    for i, (u, v) in enumerate(edges):
        around[u].append(i)
        around[v].append(i)
    image = {}
    insertion = {}
    for v, incident in enumerate(around):
        ids = tuple(sorted(owner[i] for i in incident))
        if len(set(ids)) == 1:
            assert len(ids) == 2 and not any(src[v][:d]) and sum(bool(x) for x in src[v]) == 1
            a = next(j for j, x in enumerate(src[v]) if x)
            insertion[v] = (a, ids[0], src[v][a])
        else:
            q = signatures[ids]
            assert q not in image and src[v] == old[q] + [0] * (D - d)
            image[q] = v
    assert len(image) == len(old) and len(insertion) == 4 * (D - d)
    # Traverse each fibre in the orientation of the corresponding base edge.
    first = []
    following = {}
    direction = [0] * len(edges)
    paths = []
    for i, (a, b) in enumerate(edge):
        paths.append([])
        prev = -1
        x = image[a]
        while x != image[b]:
            (j,) = [t for t in around[x] if t != prev and owner[t] == i]
            assert direction[j] == 0
            if prev == -1:
                first.append(j)
            else:
                assert x in insertion and x not in following
                following[x] = j
            direction[j] = 1 if edges[j][0] == x else -1
            paths[-1].append((j, x, sum(edges[j]) - x, direction[j]))
            x = sum(edges[j]) - x
            prev = j
    assert all(direction) and following.keys() == insertion.keys()
    # Reference cycles transported over paths, followed by the target calibration.
    lifted = [[c[t] * v for t, v in zip(owner, direction)] for c in C]
    B = matrix(len(src), edges)
    assert B * Int(lifted).transpose() == Int(B.nrows(), 4)
    orient = int(Int(B.tolist() + lifted).det())
    assert orient
    factor = (-1 if orient < 0 else 1) ** D
    ordering = first[:]
    for dim in range(d, D):
        added = sorted(v for v in insertion if insertion[v][0] == dim)
        assert sorted(insertion[v][2] for v in added) == [-3, 1, 1, 1]
        cot = [insertion[v][1] for v in added]
        assert len(set(cot)) == 4
        minor = Int([[c[j] for j in cot] for c in C]).det()
        assert abs(minor) == 1
        factor *= int(minor) * prod(insertion[v][2] for v in added)
        ordering.extend(following[v] for v in added)
    assert sorted(ordering) == list(range(len(edges)))
    assert scale == factor * sgn(ordering), (index, scale, factor, ordering)
    t = [1 + pow(17 + j, 5, 509) for j in range(len(edges))]
    grouped = [0] * len(edge)
    for j, x in zip(owner, t):
        grouped[j] += x
    u, p, Ru, Y_base = direct(edge, old, grouped, len(edge) - 1)
    v, q, _, Y_top = direct(edges, src, t, 1)
    assert u == v and q != 0 and q == scale * p, (D, index, p, q, scale)
    count = verify_all_currents(old, src, image, edge, paths, t, grouped, u, Ru, Y_top, Y_base)
    return d, tuple(ls), seed, scale, count, p, q


def supplement():
    """Use explicit base sources on the second frames for the vanishing first triples."""
    from fractions import Fraction

    bounds = run_path(str(Path(__file__).with_name("2026-12-13-primitive.py")))["zeta_bounds"]
    box = [(x, y) for x in bounds(3) for y in bounds(5)]
    intervals = {}
    final_signs = {4: Counter(), 5: Counter()}

    def register(dimension, triple):
        a, b, c = map(Fraction, triple)
        choices = [a + b * x + c * y for x, y in box]
        assert min(choices) > 0 or max(choices) < 0
        sign = 1 if choices[0] > 0 else -1
        positive = [abs(x) for x in choices]
        intervals[sign * a, sign * b, sign * c] = min(positive), max(positive)
        label = "positive" if sign == 1 else "negative"
        final_signs[dimension][label] += 1
        return label

    zeros = set()
    for line in gzip.open(HIGH / "lifts/values.jsonl.gz"):
        d, i, *triple = json.loads(line)
        if not any(map(Q, triple)):
            zeros.add((d, i))
        else:
            register(d, triple)
    targets = {(d, g["index"]): g for d in (4, 5) for g in census(d) if (d, g["index"]) in zeros}
    assert len(targets) == len(zeros) == 170
    summaries = {}
    bases = set()
    with (HIGH / "lifts/supplement.jsonl").open() as stream:
        for line in stream:
            D, i, sk, ls, src, owner, scale, bivalent, triple = json.loads(line)
            explicit = tuple(tuple(p) for p in src)
            target = targets.pop((D, i))
            row = D, i, sk, ls, explicit, owner, scale, bivalent
            d, ls, _, s, size, p, q = proof(D, target, row)
            summary = summaries.setdefault(
                D,
                dict(
                    dimensions=Counter(),
                    scales=Counter(),
                    signs=Counter(),
                    components=0,
                    digest=sha256(),
                ),
            )
            summary["dimensions"][d] += 1
            summary["scales"][s] += 1
            summary["signs"][register(D, triple)] += 1
            summary["components"] += size
            summary["digest"].update(str((D, i, s, p, q, triple)).encode() + b"\n")
            bases.add((sk, ls, explicit))
    assert not targets
    out = {"bases": len(bases)}
    for D, r in sorted(summaries.items()):
        out[str(D)] = dict(
            count=sum(r["dimensions"].values()),
            base_dimensions=sorted(r["dimensions"].items()),
            signs=sorted(r["scales"].items()),
            integral_signs=r["signs"],
            current_components=r["components"],
            digest=r["digest"].hexdigest(),
        )
    ordered = sorted(intervals.values())
    assert len(ordered) == 11797 and ordered[0][0] > Fraction(1, 10**17)
    assert all(v[0] - u[1] > Fraction(1, 10**21) for u, v in zip(ordered, ordered[1:]))
    assert [sum(s.values()) for s in final_signs.values()] == [1798, 10605]
    out["after_replacements"] = dict(
        signs=final_signs,
        absolute_values=len(ordered),
        minimum_strictly_greater_than="1/10^17",
        gap_strictly_greater_than="1/10^21",
    )
    return out


def run():
    results = {}
    with gzip.open(HIGH / "lifts/frames.jsonl.gz", "rt") as lines:
        for D in (4, 5):
            count = Counter()
            signs = Counter()
            components = 0
            bases = set()
            digest = sha256()
            for g in census(D):
                row = json.loads(next(lines))
                d, ls, seed, scale, size, p, q = proof(D, g, row)
                digest.update(str((D, g["index"], scale, p, q)).encode() + b"\n")
                count[d] += 1
                signs[scale] += 1
                components += size
                bases.add((g["sk"], ls, seed))
            assert components == sum(count.values()) * (4 * D + 1) * D
            results[str(D)] = dict(
                count=sum(count.values()),
                bases=len(bases),
                base_dimensions=sorted(count.items()),
                signs=sorted(signs.items()),
                current_components=components,
                digest=digest.hexdigest(),
            )
            print(D, results[str(D)], flush=True)
        assert next(lines, None) is None
    assert [results[str(i)]["count"] for i in (4, 5)] == [1798, 10605]
    results["supplement"] = supplement()
    print("Supplement", results["supplement"], flush=True)
    return results


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    receipt = Path(__file__).with_suffix(".json")
    data = json.dumps(run(), indent=2) + "\n"
    if options.write:
        receipt.write_text(data)
    elif receipt.read_text() != data:
        raise ArithmeticError("Lift receipt changed")
