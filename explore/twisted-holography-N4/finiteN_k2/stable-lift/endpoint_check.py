"""Expand regular polarized minors in the original trace and meson word basis."""

from functools import cache
from itertools import permutations, product

from primary import ALG, BETA, GAMMA
from holography.bg_complex_k import BGk, M, P, T
from polarized import add, alternating, cycles, extend, minor_primitive


def sign_of(order):
    return (-1) ** sum(a > b for p, a in enumerate(order) for b in order[p + 1 :])


@cache
def determinant(rows, columns):
    return tuple(
        (tuple((M, (), a, b) for a, b in zip(rows, order)), sign_of(order))
        for order in permutations(columns)
    )


def in_mesons(poly, bg, rank, letters):
    """Multiply by det(m)^rank. Expand inverse entries by their signed cofactors."""
    flavours = tuple(range(bg.k))
    det = determinant(flavours, flavours)
    out = {}
    for (perm, marks), coefficient in poly.items():
        n = len(perm)
        assert len(letters) == n and marks.count("y") <= rank
        bare, paths, bare_slots = [], [], []
        trace_sign = 1
        for loop in cycles(perm):
            cuts = [i for i in loop if marks[i] != "x"]
            if not cuts:
                cyclic_sign, word = ALG.canon_cyclic(tuple(letters[i] for i in loop))
                trace_sign *= cyclic_sign
                bare_slots.extend((i, "field") for i in loop if ALG.par[letters[i]])
                bare.append((T, word, 0, 0))
            for i in cuts:
                j = perm[i]
                slots = [j]
                while marks[j] == "x":
                    j = perm[j]
                    slots.append(j)
                paths.append((i, j, tuple(slots)))
        # Auxiliary odd fields in the ordered product versus the reconstructed open words.
        odd = []
        for i, m in enumerate(marks):
            if m == "y":
                odd.append((i, "psi"))
            if m != "x":
                odd.append((i, "barpsi"))
        odd.extend((i, "field") for i in range(n) if ALG.par[letters[i]])
        moved = list(bare_slots)
        for i, j, slots in paths:
            moved.append((i, "barpsi"))
            moved.extend((p, "field") for p in slots if ALG.par[letters[p]])
            if marks[j] == "y":
                moved.append((j, "psi"))
        sign = trace_sign * sign_of([odd.index(v) for v in moved])
        cut_rows = sorted(i for i, m in enumerate(marks) if m != "x")
        options = [
            list(product(flavours, repeat=2))
            if marks[i] == "y"
            else [(a, a) for a in flavours]
            for i in cut_rows
        ]
        for choices in product(*options):
            endpoint = dict(zip(cut_rows, choices))
            mesons = [
                (
                    M if marks[j] == "y" else P,
                    tuple(letters[p] for p in slots),
                    endpoint[i][0],
                    endpoint[j][1],
                )
                for i, j, slots in paths
            ]
            factors = [det] * (rank - marks.count("y"))
            cofactor_sign = 1
            for i, (a, b) in endpoint.items():
                if marks[i] == "y":
                    cofactor_sign *= (-1) ** (a + b)
                    factors.append(
                        determinant(
                            tuple(u for u in flavours if u != a),
                            tuple(v for v in flavours if v != b),
                        )
                    )
            for terms in product(*factors):
                unit = list(bare) + mesons
                weight = sign * cofactor_sign * coefficient
                for zeros, parity in terms:
                    unit.extend(zeros)
                    weight *= parity
                order, mono = bg.canon(unit)
                if order:
                    add(out, mono, weight * order)
    return out


def native_checks():
    rows = []
    for k, rank in ((1, 1), (2, 1), (1, 2), (2, 2), (3, 2)):
        bg = BGk(ALG, k)
        for letters in (GAMMA[: rank + 1], (BETA[0], GAMMA[1], BETA[2])[: rank + 1]):
            preimage = in_mesons(minor_primitive(k, rank), bg, rank, letters)
            target = in_mesons(alternating("x" * (rank + 1)), bg, rank, letters)
            result = {}
            for mono, c in preimage.items():
                extend(result, bg.Delta(list(mono), rank), c)
            assert target and result == target, (k, rank, letters)
            rows.append(
                dict(
                    flavours=k,
                    physical_rank=rank,
                    physical_parities=[ALG.par[i] for i in letters],
                    preimage_terms=len(preimage),
                    delta_terms=len(result),
                    residual=0,
                )
            )
    return rows


def differential_checks():
    from descent import classical, collect, endpoint
    from polarized import delta
    from primary import FIELD_STRENGTH

    count = 0
    for k in (1, 2):
        bg, rank = BGk(ALG, k), 2
        letters = (BETA[0], GAMMA[0], FIELD_STRENGTH)
        for marks in ("hxy", "hhy", "yhh", "hhh", "hhx"):
            for perm in ((1, 2, 0), (1, 0, 2)):
                initial = {}
                collect(initial, letters, perm, marks, 1)

                def expand(poly):
                    out = {}
                    for (seq, p, m), c in poly.items():
                        extend(out, in_mesons({(p, m): c}, bg, rank, seq))
                    return out

                native = expand(initial)
                q, d = {}, {}
                for mono, c in native.items():
                    extend(q, bg.Q(list(mono)), c)
                    extend(d, bg.Delta(list(mono), rank), c)
                assert q == expand(classical(initial))
                assert d == expand(endpoint(initial, delta, k, rank))
                count += 2
    return count


if __name__ == "__main__":
    print(native_checks())
