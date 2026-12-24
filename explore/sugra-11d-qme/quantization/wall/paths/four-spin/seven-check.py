"""Finite signs and support ranges for the two contacts with seven vectors."""

from itertools import combinations, combinations_with_replacement, product


def reverse_sign(indices):
    n = sum(i > j for i, j in combinations(indices, 2))
    return (-1) ** n


def mul(*terms):
    scalar = 1
    od = []
    dx = []
    for a, odd, exterior in terms:
        scalar *= a
        od.extend(odd)
        dx.extend(exterior)
    if len(set(od)) != len(od) or len(set(dx)) != len(dx):
        return 0, (), ()
    return (
        scalar * reverse_sign(od) * reverse_sign(dx),
        tuple(sorted(od)),
        tuple(sorted(dx)),
    )


def interior(term, axis):
    k, odd, dx = term
    if axis not in dx:
        return 0, (), ()
    return k * (-1) ** dx.index(axis), odd, tuple(i for i in dx if i != axis)


def add_values(items):
    values = {}
    for k, odd, dx in items:
        key = odd, dx
        values[key] = values.get(key, 0) + k
    return {a: b for a, b in values.items() if b}


def formula(n, coeff, axis):
    # n=4 or 6 is the trace degree. q is the number of Q entries in Phi.
    # Demanding zero on each coefficient of the universal symmetric trace
    # polarizes the explicit first jets, one independent odd ghost per F.
    q, b, weight = coeff
    k = n - q
    p = 5 - k
    assert p >= 0
    checks = 0
    for form in combinations(range(5), p):
        for jets in combinations_with_replacement(range(5), k + 1):
            old = (1, (0,) if b else (), form)
            factors = [(1, (i + 1,), (j,)) for i, j in enumerate(jets)]
            # Polarized Y times the odd interior field, with Y even.
            # The q choices of the varied Q are divided by k+1 when
            # symmetrizing its replacement over the k+1 independent jets.
            left = []
            for j, f in enumerate(factors):
                c = mul(old, *(factors[:j] + factors[j + 1 :]), interior(f, axis))
                left.append((q * weight * c[0], c[1], c[2]))
            left = add_values(left)
            previous = {4: {1: 1, 2: -4}, 6: {1: 0, 2: 2}}[n][q]
            c = mul(interior(old, axis), *factors)
            right = add_values([(-(k + 1) * previous * c[0], c[1], c[2])])
            assert left == right
            checks += bool(left)
    return checks


def signs():
    # Scale the quintuple mark by 2, avoiding fractions.
    for n, marks in ((4, ((1, 1, -4), (2, 0, 6))), (6, ((1, 1, 2), (2, 0, -5)))):
        count = sum(formula(n, mark, t) for t in range(5) for mark in marks)
        assert count == {4: 50, 6: 5}[n]
        print("gradient", n, count)


def support():
    for r in (4, 5):
        mark = 11 - 2 * r
        e = 15 - mark - 2 * r
        rows = [
            (m, k)
            for m, k in product(range(e + 1), range(e + 1))
            if 2 * (r - m + 3 + k) <= 6
        ]
        assert rows == ([(4, 0)] if r == 4 else [])
        print("support", r, mark, e, rows)
    all_pairs = list(combinations(range(5), 2))
    detected = [dx for dx in all_pairs if any(i not in dx for i in (2, 3, 4))]
    assert detected == all_pairs
    print("three wedges", len(all_pairs), len(detected))


def paired():
    # N = 22 + 2*u + 2*excess, m = (N - used)/2, 0 <= ell <= u.
    # At fixed "used" the minimum m-ell occurs at ell=u, excess=0.
    # Every increment of excess or of u-ell increases the grade by one.
    floors = []
    for used in range(0, 11, 2):
        lower = (22 - used) // 2
        first_odd = lower if lower % 2 else lower + 1
        assert first_odd >= 7
        floors.append(first_odd)
    print("paired odd cutoff", floors)
    for i in (7, 8, 9):
        assert 0 <= 27 - 18 - i <= 2
        assert 28 - 18 - i <= 3
    hits = []
    for x, b, c, s in product(range(6), range(6), range(2), range(10)):
        q = x + 3 * b + 5 * c + 2 * s
        if q > 17:
            continue
        m = x + b + c
        for ell in range(max(0, m - 6)):
            assert m - ell >= 7
            assert 2 * s + m + ell <= 13
        if q <= 16 and (m % 2) and (2 * s + m > 13):
            assert x > 0
        if not b + c and q == 13:
            hits.append((x, s))
    assert hits == [(1, 6), (3, 5), (5, 4)]
    print("outgoing singletons", hits)


def nine():
    rows = []
    for b, c, s, r in product(range(4), range(2), range(6), range(3)):
        if 3 * b + 5 * c + 2 * s + 4 * r != 11 or not (b + c) % 2:
            continue
        a = s + r + (b + c + 5) // 2
        assert a <= 7
        if a == 7:
            assert (b, c, s, r) == (1, 0, 4, 0)
        if not r:
            assert 2 * s + 4 + b + c <= 13
        if b + c == 1:
            top = max(s + 4, s + r + 2)
        else:
            top = max(s + 5, s + (2 + (5 if c else 3) - 1 + 8) // 2)
        assert top <= 8
        rows.append((b, c, s, r, a, top))
    assert len(rows) == 7
    for row in sorted(rows):
        print("nine b c s r first direct", *row)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required.")
    signs()
    support()
    paired()
    nine()
