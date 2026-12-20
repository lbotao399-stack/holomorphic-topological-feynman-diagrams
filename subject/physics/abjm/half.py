"""A unit rank difference, two positive levels, and a half-integral D2 slope.

The two integrals use independent flux sums. The source change is in page.md.
"""

from itertools import product

from unequal import energy, flux, integrate, sector, symmetric


def padded(parts, size):
    return tuple(sorted(parts + (0,) * (size - len(parts))))


def same_sign(N, A, B):
    # Ranks N+1,N and charges 1,-1. Powers relative to x^(1/2).
    cap = N + 4
    hit = {}
    count = 0
    for i in range(cap // 2):
        for j in range(cap // 2 - i):
            for u, v in product(flux(1, i, N + 1), flux(-1, j + 1, N)):
                bare = energy(u, v)
                assert bare >= 0
                if sum(m * m for m in u + v) + bare > cap:
                    continue
                count += 1
                value = integrate(u, v, 1, -1, cap - bare, A, B)
                if value:
                    hit[u, v] = {w + bare: c for w, c in value.items()}
    # The required fields of two mutually cancelling contributions have
    # colour-independent flavour Sym^(N-2)(2,2) times one forward doublet.
    mixed = A * sum(
        symmetric(A, N - 2 - 2 * r) * symmetric(B, N - 2 - 2 * r) for r in range(N // 2)
    )
    lead = symmetric(A, N - 1) * symmetric(B, N - 2)
    params = {(1,): lead, (-1, 1, 1): mixed, (-1, 2): -mixed}
    expected = {
        (padded(x, N + 1), padded((-1,), N)): {cap: c} for x, c in params.items() if c
    }
    assert hit == expected, (N, A, B, hit, expected)
    return lead, mixed, count


def test():
    tests = 0
    for N in range(2, 5):
        for A, B in ((2, 2), (3, 4), (1, -3)):
            lead, mixed, count = same_sign(N, A, B)
            # (1,-1) transforms to (-1,-3). Reverse both signs by
            # exchanging the two flavour traces in the positive-m routine.
            opposite = sector(N, N, 3, 1, 1, N + 1, B, A)
            assert opposite == (0,) * (N + 1) + (lead,), (N, A, B, opposite)
            print(
                "N",
                N,
                "traces",
                A,
                B,
                "Weyl pairs (+,+)",
                count,
                "separate",
                lead,
                mixed,
                -mixed,
                "opposite frame at offsets 0..N+1",
                opposite,
                flush=True,
            )
            tests += 1
    # Rank one is below the range. One bare pair and three gap-two scalars.
    assert sector(1, 1, 3, 1, 1, 6, 3, 4) == (0,) * 6 + (21,)
    print("Both rank frames checked", tests, "rank-one control at twice exponent 19")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    test()
