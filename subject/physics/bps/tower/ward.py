"""Transpose the classical variation on the seven monomials and check the one-loop fan."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from math import comb

from operators import N, cartan, fermions, pairs, primary_at, top


def probes(k):
    """[t^k] of the detector at x_123=t h. The scalar term carries an extra t."""
    for i, pair in enumerate(pairs):
        odd = N.lid(abs(pair), 0, 1, 1)
        for scalar_jet in (0, 1):
            radial = k + scalar_jet - 1
            if radial < 0:
                continue
            scalar = N.lid(1 << i, scalar_jet, 0, 1)
            fields = (scalar, odd) + ((N.lid(7, 1, 0, 1),) if not scalar_jet else ())
            s, m = N.ksort(fermions + fields + (cartan,) * radial)
            yield m, s * (1 if pair > 0 else -1)
    s, m = N.ksort(fermions + (N.lid(0, 0, 1, 1), N.lid(7, 1, 0, 1)) + (cartan,) * k)
    yield m, s


def classical(m):
    """Every possible merge in the transpose. Check the forward coefficient independently."""
    result = {}
    for x, y in sorted(set(combinations(m, 2))):
        if N.LJ[x] & N.LJ[y]:
            continue
        for a in range(3):
            z = N.lid(N.LJ[x] | N.LJ[y], N.LP[x] + N.LP[y], N.LQ[x] + N.LQ[y], a)
            c = N.q0_letter(z, True).get((x, y), 0)
            if not c:
                continue
            rest = list(m)
            rest.remove(x)
            rest.remove(y)
            s, u = N.ksort([z] + rest)
            if s:
                t, _ = N.ksort([x, y] + rest)
                assert z != cartan and cartan not in (x, y)
                N.padd(result, u, c * s * t * u.count(z))
    assert all(N.q0_mono(u)[m] == v for u, v in result.items())
    return result


def orbit(row):
    """Replace the one transverse f coefficient using the two gauge identities at t h."""
    out = {}
    for u, val in row.items():
        transverse = [x for x in u if abs(x - cartan) == 1]
        if not transverse:
            N.padd(out, u, val)
            continue
        (z,) = transverse
        rest = list(u)
        rest.remove(z)
        col = N.LC[z]
        assert val % 2 == 0
        for i, y in enumerate(rest):
            if y == cartan:
                continue
            for c in range(3):
                factor = N.FST[c][col][N.LC[y]]
                if factor:
                    seq = rest[:i] + [y + c - N.LC[y]] + rest[i + 1 :] + [cartan]
                    s, key = N.ksort(seq)
                    if s:
                        N.padd(out, key, (1 - col) * (val // 2) * factor * s)
    return out


def transpose_pair(m, two):
    """The two output jets have no spectators among the jets."""
    rest = tuple(x for x in m if not (N.LP[x] or N.LQ[x]))
    jets = tuple(x for x in m if N.LP[x] or N.LQ[x])
    s, r = N.ksort(jets + rest)
    assert m == r
    out = {}
    for pair, p in two.items():
        if jets in p:
            t, u = N.ksort(pair + rest)
            if t:
                c = p[jets] * s * t
                for x, a in Counter(pair).items():
                    c *= comb(u.count(x), a)
                N.padd(out, u, c)
    return out


def main():
    letters = [N.lid(j, 0, 0, a) for j, a in product(range(1, 8), range(3))]
    two = {
        pair: N.qn_mono(pair, 1)
        for pair in combinations_with_replacement(letters, 2)
        if N.ksort(pair)[0]
    }
    assert len(two) == 222
    print("undifferentiated pair inputs", len(two))
    for k in (1, 2, 4, 11):
        raw, gauged, fan = [], [], []
        for m, sign in probes(k):
            row = classical(m)
            raw.append((sign, row))
            gauged.append((sign, orbit(row)))
            fan.append((sign, transpose_pair(m, two)))
        assert not N.plin(gauged)
        target = fermions + (cartan - 1,) + (cartan,) * k + (cartan + 1,)
        assert N.plin(fan) == {target: 16}
        assert [s * p.get(target, 0) for s, p in fan] == [0, 4, 0, 4, 0, 4, 4]
        print(
            "radial exponent",
            k,
            "classical before gauge",
            len(N.plin(raw)),
            "after gauge",
            len(N.plin(gauged)),
            "fan",
            N.plin(fan)[target],
        )
    # Forward checks at the endpoint (no scalar probe) and in the interior.
    for n in (2, 3):
        p = primary_at(n)
        q = N.Qn(p, 1)
        k = 2 * n - 4
        result = sum(sign * q.get(m, 0) for m, sign in probes(k))
        expected = 16 * top[fermions] * n * (2 * n + 1) * (n - 1) * 4 ** (n - 1) / 3
        assert result == expected
        print("forward", n, "monomials", len(q), "contraction", result)
        N.clear_caches()


if __name__ == "__main__":
    main()
