"""Check the quotient coefficient table and connected insertion bounds.

No computation of periods or cohomology is used here.
"""

from itertools import combinations_with_replacement, product


# Coordinates are the powers of g, lambda, hbar before normal reduction.
GENERATORS = ((5, 2, 2), (5, 0, 4), (2, 1, 4))


def normal(e, a, d):
    carry, r = divmod(a, 3)
    return (e + carry, r, d + 2 * carry), carry


def survives(e, r, d):
    assert 0 <= r < 3 and d >= 0 and e >= 0
    if d < 2:
        return True
    if d < 4:
        return r < 2 or e < 5
    if d < 6:
        return e < (2 if r else 5)
    return e < (2 if r else 3)


def test_normal():
    # Enumerate the ideal by raw multiplication. All multipliers contributing
    # to this box have powers e<=10, d<=16, a<=2+3*(16//2).
    box = set(product(range(11), range(3), range(17)))
    killed = set()
    for gen in GENERATORS:
        generated = set()
        for multiplier in product(range(11), range(27), range(17)):
            raw = tuple(x + y for x, y in zip(gen, multiplier))
            monomial, carry = normal(*raw)
            e, r, d = monomial
            assert (e - raw[0], raw[1] - r, d - raw[2]) == (
                carry, 3 * carry, 2 * carry
            )
            generated.add(monomial)
        assert all(other not in generated for other in GENERATORS if other != gen)
        killed.update(generated)
    assert killed & box == {m for m in box if not survives(*m)}
    assert normal(2, 3, 4) == ((3, 0, 6), 1)
    assert not survives(3, 0, 6)
    assert survives(2, 0, 6) and survives(4, 0, 4)
    print("normal basis tested", len(box), "killed", len(box & killed))


def physical(k, w):
    assert w > 0 and w % 2
    b, r = divmod(k, 3)
    return b + (w - 1) // 2, r, 2 * b


def counts():
    for k in range(40):
        all_counts = list(range(1, 2 * k + 4, 2))
        kept = [w for w in all_counts if survives(*physical(k, w))]
        expected = all_counts if k <= 4 else {5: [1, 3, 5, 7], 6: [1, 3, 5]}.get(k, [])
        assert kept == expected
        if k <= 7:
            print("local order", k, "allowed", kept)
    assert tuple(physical(k, w) for k, w in ((5, 9), (6, 7), (7, 1))) == GENERATORS
    four = []
    for s in range(23):
        w = 22 + 2 * s - 25
        h = 2 * (22 - s) - 25
        if min(h, w) < 0:
            continue
        assert h + w == 16 and physical(6, w) == (s, 0, 4)
        if survives(s, 0, 4):
            four.append((s, w, h))
    assert four == [(2, 1, 15), (3, 3, 13), (4, 5, 11)]
    print("four-loop local (form cubics, potentials, vectors)", four)


def graph_selection():
    # Unshifted vertices aggregated only by total powers and an excess
    # f=sum(w_i-1). This includes possibilities later killed by field counts.
    checked = 0
    degrees = set()
    loops = set()
    for v in range(1, 7):
        for ks in combinations_with_replacement(range(7), v):
            # The attainable excesses are even and fill this interval.
            maximum = sum(
                max(w - 1 for w in range(1, 2 * i + 4, 2) if survives(*physical(i, w)))
                for i in ks
            )
            K = sum(ks)
            exponent = sum(i // 3 for i in ks)
            a = sum(i % 3 for i in ks)
            for f in range(0, maximum + 1, 2):
                for ell in range(min(8, f + 1) + 1):
                    epsilon = ell % 2
                    k = K + 3 * (ell // 2)
                    b, r = divmod(k, 3)
                    # w+p+s=f+1-ell, with s external scalar potentials
                    # from D. Background vector choices add y powers of g.
                    left = f + 1 - ell
                    for y in range(6):
                        (g, lam, d), carry = normal(
                            exponent + f // 2 + y, a, 2 * exponent + ell
                        )
                        assert carry == a // 3
                        test = left + epsilon + 2 * y
                        assert test > 0 and test % 2
                        assert (g, lam, d) == (b + (test - 1) // 2, r, 2 * b + epsilon)
                        assert 2 * lam + 3 * d == 2 * k + 3 * epsilon
                        live = k < 5 or (k == 5 and test <= 7) or (k == 6 and test <= 5)
                        assert survives(g, lam, d) == live
                        if live:
                            degrees.add(2 * lam + 3 * d)
                            loops.add(ell)
                        checked += 1
    assert max(degrees) == 15 and loops == set(range(6))
    print("coefficient tests", checked, "maximum degree", max(degrees), "loops", sorted(loops))


def triangular():
    # Additional vertices after removing D. Each entry is
    # (coefficient degree, CE count, valence).
    vertices = [(0, 0, 3), (0, 0, 6), (0, 1, 2), (2, 0, 5), (2, 3, 2)]
    checked = 0
    for v in range(6):
        for extras in combinations_with_replacement(vertices, v):
            for ell, arity in product(range(6), range(1, 10)):
                edges = v + ell
                fields = arity + sum(x[2] for x in extras) - 2 * edges
                if fields < 1:
                    continue
                shift = (
                    3 * ell + sum(x[0] for x in extras),
                    sum(x[1] for x in extras),
                    fields - arity,
                )
                assert (shift > (0, 0, 0)) == (edges > 0)
                checked += 1
    print("triangular insertion tests", checked)


if __name__ == "__main__":
    test_normal()
    counts()
    graph_selection()
    triangular()

