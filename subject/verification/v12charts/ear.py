"""Canon 7.2 from unreduced and reduced grounded edge minors. No evaluator."""

from math import comb, factorial

from flint import fmpq as Q

from global_chart import Chart, forests
from network import bracket, kirchhoff, parity, plus, times


def test(edges, selected, zero=False):
    m = len(edges)
    n = (m + 1) // 2
    u, w = edges[selected]
    v = n + 1
    rest = [e for i, e in enumerate(edges) if i != selected]
    reduced = [(u, w), *rest]
    # The new vertex is the ground in G. The old ground is restored in G'.
    # Choose all original sources before transferring the ear source.
    lam = [(Q(j * j + 2 * j + 2, 3 + j), Q(3 * j + 1, j + 2)) for j in range(v - 1)]
    lam_v = (Q(0), Q(0)) if zero else (Q(selected + 3, 5), Q(-n - 1, 7))
    lam.append(tuple(-lam_v[i] - sum(y[i] for y in lam) for i in range(2)))
    r, z = Q(3 + selected, 7 + selected), Q(n + 2, 2 * n + 7)
    shifted = lam.copy()
    shifted[u] = plus(lam[u], times(lam_v, 1 - r))
    shifted[w] = plus(lam[w], times(lam_v, r))
    red_times = [Q(3 + j * j + selected, 5 + j) for j in range(m)]
    red_current, D = kirchhoff(reduced, red_times, shifted[:-1])
    J = red_current[0]
    T = red_times[0]
    local = [(u, v), (v, w), (u, w), *rest]
    widths = [r * T / z, (1 - r) * T / z, T / (1 - z), *red_times[1:]]
    expected = [
        plus(times(J, z), times(lam_v, r - 1)),
        plus(times(J, z), times(lam_v, r)),
        times(J, 1 - z),
        *red_current[1:],
    ]
    # Spread the three ear rows among the core edges, preserving order on the core.
    order = list(range(3, m + 2))
    for j in range(3):
        order.insert((selected + 2 * j + 1) % (len(order) + 1), j)
    eps = parity(sum(x > y for i, x in enumerate(order) for y in order[i + 1 :]))
    currents, density = kirchhoff(
        [local[i] for i in order], [widths[i] for i in order], lam, reverse=True
    )
    assert currents == [expected[i] for i in order]
    pulled = density * T**2 / (z**3 * (1 - z) ** 2)
    predicted = eps * parity(n) * (1 - z) * bracket(lam_v, J) * D
    assert pulled == predicted
    if zero:
        assert pulled == 0
    else:
        assert pulled
    return int(eps == -1), int(n % 2 == 1)


def extra_cases():
    yield [(0, 1)]
    yield [(i, j) for i in range(3) for j in range(3, 6)]
    yield [(0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5), (0, 3), (1, 4), (2, 5)]


def replay():
    count = reverse = odd = passive = 0
    for edges in extra_cases():
        for j in range(len(edges)):
            r, o = test(edges, j)
            reverse += r
            odd += o
            count += 1
            test(edges, j, True)
            passive += 1
    print(
        f"one edge, K3,3 and triangular prism: {count} sourced and {passive} passive controls"
    )
    for k in range(1, 8):
        rows = 0
        for f in sorted(forests(k), key=repr):
            edges = Chart(f).edges
            for j in range(len(edges)):
                r, o = test(edges, j)
                reverse += r
                odd += o
                rows += 1
        count += rows
        print(
            f"ear loop number={k + 1}, reduced marked graphs={len(forests(k))}, all retained edges={rows}",
            flush=True,
        )
    assert reverse and odd
    print(
        f"total nonzero identities={count}, omitting edge parity fails={reverse}, omitting loop parity fails={odd}"
    )
    for a in range(10):
        for b in range(10):
            expanded = sum(
                Q(parity(j) * comb(b + 1, j), a + j + 1) for j in range(b + 2)
            )
            assert expanded == Q(factorial(a) * factorial(b + 1), factorial(a + b + 2))
    print("split integral: 100 exact monomial tests")


if __name__ == "__main__":
    replay()
