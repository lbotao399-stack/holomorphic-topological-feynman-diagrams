"""Checks for the rooted plane filtration and contractible operator pairs."""

from itertools import product


def graph_bounds():
    counts = 0
    soft_gap = 1000
    for n in range(2, 34, 2):
        for j, d, t, extra in product(
            range(3 * n // 2, 3 * n // 2 + 5),
            range(2, n + 2),
            range(3 * (n + 1) + 1),
            range(0, 16, 2),
        ):
            if t > 3 * d:
                continue
            soft_gap = min(soft_gap, 4 * j + 1 - d)
            a = 1 + d + t + extra
            m = 2 * j + 1 + d - a
            if m < 0:
                continue
            v, edges = 5 * n + 2, 6 * n + 1
            assert extra == 2 * edges - d + a + 3 * edges - t - 6 * (v - 1)
            need = 3 * n + 2 * (j - 3 * n // 2) + extra // 2
            assert need - m == t + 3 * extra // 2
            assert (m >= need) == (t == extra == 0)
            # With a normal Taylor excess, reaching a root slot of degree
            # t or a vertex of excess two needs this many extra powers.
            assert min(t, extra // 2) <= need - m
            counts += 1
    print("rooted incidences and normal-exponent inequalities", counts)
    print("least positive-loop soft-only cost gain", soft_gap)
    assert soft_gap == 10


def homogeneous_coordinates():
    # (cost, form count, geometric plane weight)
    soft = [(0, 1, 0), (1, 0, 0), (2, 1, 2)]
    assert all(c - 1 + f - a == 0 for c, f, a in soft)
    for l in range(1, 100):
        hard = [(1, 0, l - 2), (2, 1, l), (3, 0, l), (4, 1, l + 2)]
        assert all(c - 1 + f - a == 2 - l for c, f, a in hard)
    print("coordinate checks", len(soft) + 4 * 99)
    triples = 0
    for j, step, dn in product(range(17), range(-32, 33), range(-50, 51)):
        dw = 4 * j - 2 * step
        dc = 1 + 2 * step
        assert 6 * step + 3 * dw == 12 * j
        assert 6 * step + 2 * dw - dc == 8 * j - 1
        assert (dn + (dc - dn) >= 1) == (step >= 0)
        triples += 1
    print("normal index and planar weight relations", triples)


def operator_pairs():
    # Normal-ordered symbols on one even/odd pair, with independent
    # derivative coordinates. In each of the two pairs the differential
    # replaces the first by the second, and the homotopy reverses it.
    count = 0
    for parity in (0, 1):
        # Order: a,b,partial_b,partial_a. a has parity 'parity'.
        parities = (parity, 1 - parity, 1 - parity, parity)
        costs = (1, 2, -2, -1)
        arrows = ((0, 1, 1), (2, 3, (-1) ** parity))

        def operate(
            words, homotopy=False, parities=parities, arrows=arrows, costs=costs
        ):
            out = {}
            for word, c in words.items():
                for i, j, sign in arrows:
                    if homotopy:
                        i, j = j, i
                    if not word[i] or (word[j] and parities[j]):
                        continue
                    previous = sum(word[z] * parities[z] for z in range(i))
                    new = list(word)
                    new[i] -= 1
                    reorder = parities[j] * sum(
                        new[z] * parities[z] for z in range(min(i, j), max(i, j))
                    )
                    new[j] += 1
                    new = tuple(new)
                    coeff = c * word[i] * sign * (-1) ** (previous + reorder)
                    shift = sum((new[z] - word[z]) * costs[z] for z in range(4))
                    assert shift == 1 - 2 * int(homotopy)
                    assert sum(word[2:]) == sum(new[2:])
                    out[new] = out.get(new, 0) + coeff
            return {w: c for w, c in out.items() if c}

        for w in product(*(range(2 if p else 13) for p in parities)):
            start = {w: 1}
            d = operate(start)
            h = operate(start, True)
            assert not operate(d) and not operate(h, True)
            result = operate(h)
            for z, coeff in operate(d, True).items():
                result[z] = result.get(z, 0) + coeff
            assert {z: c for z, c in result.items() if c} == (
                {w: sum(w)} if sum(w) else {}
            )
            count += 1
    print("pair homotopy anticommutators", count)
    for i, j in product(range(70), repeat=2):
        assert (1 + 2 * (i // 3)) + (1 + 2 * (j // 3)) - 1 <= 1 + 2 * ((i + j) // 3)
    print("commutator-order inequalities", 70 * 70)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    graph_bounds()
    homogeneous_coordinates()
    operator_pairs()
