"""Enumerate incidences and the complete horizontal kernel spaces for M=n=2."""

from itertools import combinations, combinations_with_replacement, product
from math import comb
import json


def primary_bases(vertices, edge, degree):
    # Each vertex carries five unprotected one-forms, namely two tangent
    # polyvectors and three normal barred forms. A non-loop also has the
    # five protected differences. Here there are at most two vertices.
    i, j = edge
    rows = [5 * i + t for t in range(5)]
    if i != j:
        assert vertices == 2
        rows += [5 * j + t for t in range(5)]
        rows += [10 + t for t in range(5)]
    return [sum(1 << s for s in mask) for mask in combinations(rows, degree)]


def flags(background):
    g = (2 - background) // 2
    for v in range(1, 3):
        # Every sum of positive intrinsic genera violates the remaining
        # bound. Enumerate zero and one explicitly as an independent check.
        for genera in product(range(g + 1), repeat=v):
            E = g - sum(genera) + v - 1
            if E < 0:
                continue
            for edges in combinations_with_replacement(
                list(combinations_with_replacement(range(v), 2)), E
            ):
                if v == 2 and (0, 1) not in edges:
                    continue
                for ext in product(range(v), repeat=2 + background):
                    halfsites = tuple(a for edge in edges for a in edge)
                    degrees = [ext.count(i) + halfsites.count(i) for i in range(v)]
                    levels = [degrees[i] - 3 - 2 * genera[i] for i in range(v)]
                    if min(levels) < 0:
                        continue
                    assert not any(genera) and sum(levels) == 2 - v
                    # Both physical flags, then ordered ends of each edge.
                    # Explicit fluxes are fixed primaries.
                    for assigned in product(range(1 + max(levels)), repeat=2 + 2 * E):
                        where = ext[:2] + halfsites
                        if any(
                            sum(a for a, b in zip(assigned, where) if b == i)
                            != levels[i]
                            for i in range(v)
                        ):
                            continue
                        yield v, edges, ext, assigned


def flux(v, j):
    # The angular form omits normal coordinate j.
    return sum(1 << (5 * v + s) for s in range(5) if s != j + 2)


def verify(background):
    tested = {}
    for v, edges, ext, assigned in flags(background):
        case = (
            ("quartic" if background else "quartic_loop")
            if v == 1
            else (
                "tree"
                if background
                else ("parallel" if edges == ((0, 1), (0, 1)) else "lollipop")
            )
        )
        rec = tested.setdefault(
            case,
            dict(placements=0, background_components=0, kernel_products=0, nonzero=0),
        )
        rec["placements"] += 1
        if background:
            # Two independent angular-form components, all possible legs.
            factors = [primary_bases(v, e, 8) for e in edges]
            for i, j in product(range(3), repeat=2):
                rec["background_components"] += 1
                p, q = flux(ext[-2], i), flux(ext[-1], j)
                rec["kernel_products"] += len(factors[0]) if factors else 1
                if p & q:
                    continue
                if not factors:
                    rec["nonzero"] += 1
                else:
                    rec["nonzero"] += sum(not ((p | q) & a) for a in factors[0])
        else:
            factors = [
                primary_bases(v, e, 8 - 2 * sum(assigned[2 + 2 * r : 4 + 2 * r]))
                for r, e in enumerate(edges)
            ]
            if len(factors) == 1:
                rec["kernel_products"] += len(factors[0])
                rec["nonzero"] += len(factors[0])
            else:
                x, y = factors
                rec["kernel_products"] += len(x) * len(y)
                if x and y:
                    assert case == "parallel" and len(x) == len(y) == comb(15, 8)
                    # Enumerate the complete second basis by complement
                    # count for every actual first basis element.
                    rec["nonzero"] += sum(comb(15 - z.bit_count(), 8) for z in x)
        assert not rec["nonzero"]
    return tested


def sharp():
    # Coefficient order: barred tangent, barred normal, tangent bivector,
    # normal trivector. The omitted angular component meets dbar chi.
    out = []
    for i in range(3):
        flux_word = [5, 6] + [2 + j for j in range(3) if i != j]
        scalar = [0, 1, 2 + i]
        trivector = [7, 8, 9]
        w = flux_word + scalar + trivector
        assert sorted(w) == list(range(10))
        sign = (-1) ** (i + sum(a > b for j, a in enumerate(w) for b in w[j + 1 :]))
        assert sign == 1
        out.append(sign)
    return out


if __name__ == "__main__":
    print(
        json.dumps(
            dict(planar=verify(2), handle=verify(0), sharp_signs=sharp()),
            indent=2,
            sort_keys=True,
        )
    )
