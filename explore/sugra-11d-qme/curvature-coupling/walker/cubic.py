"""Primitive tests for the physical minimal complex on a twisted background."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
import json


# The basis is ordered holomorphic, antiholomorphic, real. Its dual weights
# are denoted by labels 0..10. The flat metric identifies both tensor models.
def weight(labels):
    return tuple(labels.count(i + 5) - labels.count(i) for i in range(5))


def equal(x, y):
    return len(set(i - j for i, j in zip(x, y))) == 1


def physical():
    directions = range(11)
    specs = [
        ("metric", 0, 0, combinations_with_replacement(directions, 2), False),
        ("C", 0, 0, combinations(directions, 3), False),
        ("psi", 1, 0, combinations(directions, 1), True),
        ("coordinate_ghost", -1, 1, combinations(directions, 1), False),
        ("spinor_ghost", 0, 1, [()], True),
        ("two_form_ghost", -1, 1, combinations(directions, 2), False),
        ("one_form_ghost", -2, 2, combinations(directions, 1), False),
        ("scalar_ghost", -3, 3, [()], False),
    ]
    by_name = Counter()
    for name, m, h, slots, spin in specs:
        for seq in slots:
            base = weight(seq)
            for bits in range(32 if spin else 1):
                w = tuple(a + ((bits >> i) & 1) for i, a in enumerate(base))
                charge = 2 * sum(w) - 5 * int(spin) + 5 * h
                for field, mass, q, x in [
                    (name, m, charge, w),
                    (name + "*", 3 - m, -5 - charge, tuple(-i for i in w)),
                ]:
                    by_name[field] += 1
                    yield field, mass, q, x
    assert list(by_name.values())[::2] == [66, 165, 352, 11, 32, 55, 11, 1]


def outputs(fields, block, momentum, *, equations=False):
    """One holomorphic index first. Momentum orthogonal to the block."""
    found = Counter()
    for name, m, q, x in fields:
        jets, rem = divmod(m + int(equations), 2)
        if rem or jets < 0:
            continue
        source = weight(block + (momentum,) * jets)
        if 2 * sum(source) == q + 5 * equations and equal(source, x):
            found[name, jets] += 1
    return [[name, j, k] for (name, j), k in sorted(found.items())]


def sign(w):
    return (-1) ** sum(y < x for k, x in enumerate(w) for y in w[k + 1 :])


def wedge(parts):
    s = 0
    for terms in product(*parts):
        seq = sum((a for a, z in terms), ())
        if len(set(seq)) == len(seq):
            z = sign(seq)
            for a, t in terms:
                z *= t
            s += z
    return s


def cliff(word):
    """Vacuum action. Suppress nonzero common Clifford normalizations."""
    occ = set()
    phase = 1
    for k in reversed(word):
        if k == 10:
            phase *= (-1) ** len(occ)
            continue
        j = k % 5
        if (j in occ) == (k < 5):
            return None
        phase *= (-1) ** sum(v < j for v in occ)
        occ.symmetric_difference_update({j})
    return phase, sorted(occ)


def bilinears():
    # One incident gauge jet with holomorphic label 0 and antiholomorphic label 7.
    t = 10
    assert cliff((7,)) is None and cliff((0,)) == (1, [0])
    assert cliff((0, t)) == cliff((0,)) and cliff((t, 0)) == (-1, [0])
    for a, b in ((7, t), (0, 7), (0, 8), (7, 8)):
        assert cliff((a, b)) is None and cliff((b, a)) is None
    # Same exterior-order conversion for both exact inputs.
    assert sign((10, 0, 7)) == sign((8, 0, 7)) == 1
    assert sign((10, 7)) == sign((8, 7)) == -1
    return {"metric": [[0, 7]], "C_time": [[0, 10, 7]], "C_without_time": []}


def test():
    fields = list(physical())
    blocks = ((0, 7, 10), (2, 8, 9), (4, 5, 6))
    momenta = (((1,), (3,)), ((1,),), ((3,),))
    rows = {}
    for k, (block, momentum) in enumerate(zip(blocks, momenta)):
        for (p,) in momentum:
            assert p != block[0] and all(p + 5 != j and block[0] + 5 != j for j in block[1:])
            row = (outputs(fields, block, p), outputs(fields, block, p, equations=True))
            assert row[0] == (
                [["C", 0, 1], ["metric", 0, 1], ["psi*", 1, 1]] if not k else [["C", 0, 1]]
            )
            assert not row[1]
            rows[k + 1] = row
            # Raise indices of the four-form, test Clifford contraction and each
            # contraction with a single free field index. No internal traces.
            g = tuple((i + 5) % 10 if i != 10 else 10 for i in (p,) + block)
            for r in (3, 4):
                assert all(cliff(w) is None for w in permutations(g, r))
    # Check the mixed momentum terms on the first input as well.
    for _, m, q, x in fields:
        for eq in (False, True):
            n, rem = divmod(m + int(eq), 2)
            if rem or n < 2:
                continue
            for j in range(1, n):
                src = weight(blocks[0] + (1,) * j + (3,) * (n - j))
                assert 2 * sum(src) != q + 5 * eq or not equal(src, x)
    products = []
    for i, j, k in permutations(range(3)):
        terms = []
        for idx, g in ((i, False), (j, True), (k, True)):
            if g:
                terms.append([(p, -1 if idx == 0 else 1) for p in momenta[idx]])
            terms.append([(blocks[idx], 1)])
        products.append(wedge(terms))
    assert products == [1] * 6
    return dict(
        dimensions=Counter(k for k, _, _, _ in fields),
        linear_and_equations=rows,
        Clifford_survivors=bilinears(),
        polarizations=products,
    )


if __name__ == "__main__":
    print(json.dumps(test(), indent=2))
