"""Finite incidence and scale checks for unmarked two-line crossing graphs."""

from itertools import combinations, permutations, product
from math import factorial
import json

from flint import fmpz_mat


def shapes(order):
    # Bulk labels first. A repeated line attachment is an exterior square.
    for n in range(2 * order - 1):
        if n and 3 * n - (2 * order - n) > 3 * n - 4:
            continue
        vertices = tuple(range(n))
        internal = list(combinations(vertices, 2))
        for count in range(len(internal) + 1):
            if count and 2 * count > 3 * n - 4:
                continue
            direct = order - 2 * n + count
            if direct < 0:
                continue
            for chosen in combinations(internal, count):
                legs = [3 - sum(i in e for e in chosen) for i in vertices]
                if any(k < 0 or k > 2 for k in legs):
                    continue
                for lines in product(*[combinations("AB", k) for k in legs]):
                    if any(all(line not in u for u in lines) and direct == 0 for line in "AB"):
                        continue

                    def moved(mapping):
                        return tuple(
                            sorted(tuple(sorted((mapping[i], mapping[j]))) for i, j in chosen)
                        ), tuple(lines[i] for i in sorted(vertices, key=mapping.__getitem__))

                    code = (chosen, lines)
                    orbit = [moved(q) for q in permutations(vertices)]
                    if min(orbit) != code:
                        continue
                    symmetry = orbit.count(code) * factorial(direct)
                    labels = ["V"] * n
                    edges = list(chosen)
                    for i, attachments in enumerate(lines):
                        for line in attachments:
                            edges.append((i, len(labels)))
                            labels.append(line)
                    for _ in range(direct):
                        edges.append((len(labels), len(labels) + 1))
                        labels += ["A", "B"]
                    assert len(labels) == 2 * order
                    # No nontrivial bulk permutation fixes every ordered attachment.
                    if any(u != "V" for u in labels):
                        for q in permutations(vertices):
                            if moved(q) == code and all(q[i] == i or not lines[i] for i in vertices):
                                assert q == vertices
                    weight = factorial(labels.count("A")) * factorial(labels.count("B"))
                    assert weight % symmetry == 0
                    yield n, count, direct, tuple(labels), edges, weight // symmetry


def parts(labels, es):
    comp = [{i} for i in range(len(labels))]
    for a, b in es:
        merged = comp[a] | comp[b]
        for i in merged:
            comp[i] = merged
    return [sub for i, sub in enumerate(comp) if i == min(sub)]


def audit(data):
    n, bulk, direct, labels, edges, weight = data
    N = len(edges)
    Nall = (1 << N) - 1
    sets = []
    for mask in range(Nall + 1):
        chosen = [e for i, e in enumerate(edges) if mask >> i & 1]
        cover = parts(labels, chosen)
        mixed = False
        dim = 0
        for comp in cover:
            if len(comp) == 1:
                continue
            types = [labels[i] for i in comp]
            v = types.count("V")
            m = len(comp) - v
            d = sum(i in comp for i, _ in chosen)
            both = "A" in types and "B" in types
            if not both and 2 * d > 3 * v + m - (2 if m else 4):
                return
            mixed |= both
            dim += 4 * v + m - (0 if both else 1 if m else 4)
        sets.append((mask, chosen, dim, mixed))

    def rank(rows, stop):
        columns = [i for i, c in enumerate(labels) if c not in stop]
        if not columns or not rows:
            return 0
        return fmpz_mat([[int(i == a) - int(i == b) for i in columns] for a, b in rows]).rank()

    bases = [M for M, rows, _, _ in sets if len(rows) == n and rank(rows, "AB") == n]
    ultraviolet = []
    infrared = []
    full = 4 * n + len(labels) - n
    for mask, chosen, dim, mixed in sets:
        spectral = rank(chosen, "AB")
        assert dim == rank(chosen, "A") + rank(chosen, "B") + 2 * spectral
        barred = min((mask & ~m).bit_count() for m in bases)
        assert barred == len(chosen) - spectral
        if not mixed and mask:
            ultraviolet.append(dim - 3 * len(chosen) + barred)
        if mask != Nall:
            infrared.append(3 * (N - len(chosen)) - full + dim)
    assert min(infrared) > 0
    assert not ultraviolet or min(ultraviolet) > 0
    return dict(
        vertices=n,
        internal=bulk,
        exchanges=direct,
        line_sizes=[labels.count(i) for i in "AB"],
        ordered=weight,
        bases=len(bases),
        masks=len(sets),
        uv_tests=len(ultraviolet),
        min_uv=min(ultraviolet, default=None),
        min_ir=min(infrared),
    )


def main():
    summary = []
    for order in range(1, 5):
        records = [check for data in shapes(order) if (check := audit(data))]
        total = sum(r["ordered"] for r in records)
        assert total == (1, 2, 8, 57)[order - 1]
        summary.append(dict(order=order, ordered=total, records=records))
    return summary


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
