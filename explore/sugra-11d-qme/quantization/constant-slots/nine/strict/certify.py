"""Check layer, cell, Euler and residual rank identities, independently per highest weight."""

from collections import Counter, defaultdict
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from preceding import F, delta, prev, prodL, transcript, root

assert __debug__


def counts(table):
    totals = Counter()
    for t, v in table.items():
        assert v >= 0, (t, v)
        if v:
            totals[sum(t)] += v
    return dict(sorted(totals.items()))


def layer(h, S, t):
    m = sum(t) + 1 - S
    if m < 0:
        return 0
    return sum(
        z[-1] * prodL(mu, m).get(t, 0) for mu, z in prev(h).items() if sum(mu) == S
    )


def check_block(h, mu, a):
    d, x, y, u, k, g = a
    assert min(a) >= 0 and g <= k and x + y + u == d
    assert u == prev(h).get(mu, (0,))[-1]
    if u:
        assert (d, x, y, u) == prev(h)[mu]


def top():
    gains = {}
    for S in (7, 8):
        b = {mu: z for mu, z in prev(4).items() if sum(mu) == S}
        cells = F["candidates"](b, 0, 9, 12)
        acts = {}
        for l in (root / "top.log").read_text().splitlines():
            tag, s, *row = l.split()
            if int(s) != S:
                continue
            a = tuple(map(int, row))
            mu = a[:3]
            if tag == "upper":
                check_block(4, mu, a[3:])
            elif tag == "action":
                n, r = a[3:]
                assert n == layer(4, S, mu) and 0 <= r <= n and mu not in acts
                acts[mu] = r
            else:
                assert tag == "total" and set(acts) == set(cells)
                assert a == (sum(layer(4, S, t) for t in acts), sum(acts.values()))
                assert a == {7: (99, 95), 8: (12, 12)}[S]
                gains[S] = acts
                print("top", S, *a)
    return gains


def support(h, file):
    # Check closure of the measured blocks under every possible strict
    # field action in a tested cell. No modular cancellation is used.
    from calc import prev as initial

    preceding = initial(h)
    c = F["candidates"](preceding, 0, 9, 12)
    blocks = defaultdict(set)
    tested = defaultdict(set)
    for line in file.read_text().splitlines():
        tag, j, S, *rest = line.split()
        assert int(j) == h
        if tag == "cell":
            tested[int(S)].add(tuple(map(int, rest[:3])))
        elif tag == "block":
            blocks[int(S)].add(tuple(map(int, rest[:3])))
    seen = set()
    for lam in c:

        def allowed(nu):
            m = sum(lam) + 1 - sum(nu)
            return (
                m >= 0
                and lam in prodL(nu, m)
                and nu[0] <= min(13, sum(nu) + 5)
                and nu[2] >= -5
            )

        possible = set()
        for S in sorted(blocks):
            if lam not in tested[S]:
                assert not any(lam in tested[u] for u in blocks if u > S)
                break
            current = {nu for nu in preceding if sum(nu) == S and allowed(nu)}
            for mu in possible:
                current.update(nu for nu in prodL(mu, S + 1 - sum(mu)) if allowed(nu))
            assert current <= blocks[S], (h, S, lam, current - blocks[S])
            possible.update(current)
            seen.update(current)
    print("reachable preceding blocks", h, len(seen))


def replay(h, file):
    first, last = (4, 7) if h == 4 else (6, 11)
    cells = sorted(F["candidates"](prev(h), 0, 9, 12))
    assert len(cells) == {4: 379, 5: 418}[h]
    values = {t: 0 for t in cells}
    incoming = {t: delta(h, t) for t in cells}
    assert (
        min(incoming.values()) >= 0 and sum(incoming.values()) == {4: 2238, 5: 2311}[h]
    )
    small = {z[:3]: z[3:] for z in transcript("prev.log", h)}
    for mu, (_, d, y, u, _) in small.items():
        if u:
            assert prev(h)[mu] == (d, d - y - u, y, u)
    print(
        "candidate types and incoming correction", h, len(cells), sum(incoming.values())
    )
    tables = defaultdict(dict)
    quotients = {}
    blocks = set()
    for line in file.read_text().splitlines():
        tag, j, s, *row = line.split()
        assert int(j) == h
        S = int(s)
        assert first <= S <= last
        a = tuple(map(int, row))
        mu = a[:3]
        if tag == "block":
            assert sum(mu) == S and mu not in blocks
            check_block(h, mu, a[3:])
            blocks.add(mu)
        elif tag == "cell":
            assert mu not in tables[S]
            tables[S][mu] = a[3:]
        elif tag == "quotient":
            assert S not in quotients
            quotients[S] = a
        else:
            assert tag == "compressed"
    assert set(prev(h)).difference(blocks) == ({(3, 3, 2)} if h == 4 else set())
    for S in range(first, last + 1):
        if S >= 10:
            assert h == 5
            values = {t: v for t, v in values.items() if v and sum(t) + 1 >= S}
        assert set(tables[S]) == set(values)
        before = 0
        for t, (n, r) in tables[S].items():
            assert n == values[t] + layer(h, S, t) and 0 <= r <= n, (
                S,
                t,
                values[t],
                n,
                r,
            )
            values[t] = r
            before += n
        assert quotients[S] == (
            before,
            sum(values.values()),
            sum(v > 0 for v in values.values()),
        )
        print("level", h, S, *quotients[S])
        if (h, S) in ((4, 7), (5, 9)):
            values = {t: n - incoming[t] for t, n in values.items()}
            if h == 4:
                gain = top()
                for t in values:
                    values[t] += layer(h, 8, t) - gain[7].get(t, 0) - gain[8].get(t, 0)
                assert counts(values) == {4: 5, 5: 16, 6: 13, 7: 1}
                assert {t: v for t, v in values.items() if v and sum(t) >= 7} == {
                    (12, -2, -3): 1
                }
            else:
                assert counts(values) == {
                    6: 2,
                    7: 27,
                    8: 25,
                    9: 11,
                    10: 44,
                    11: 5,
                    12: 2,
                }
                assert sum(n > 0 and sum(t) >= 9 for t, n in values.items()) == 35
            print("upper by weight", h, counts(values))
        if S == 10:
            assert {t: v for t, v in values.items() if v} == {
                (9, 0, 0): 1,
                (11, 1, -1): 1,
                (12, 0, -1): 1,
            }
        if S == 11:
            assert set(values) == {(11, 1, -1), (12, 0, -1)} and not any(
                values.values()
            )
    if h == 5:
        print("last possible weight above eight", 9, 0, 0, "multiplicity", 1)


if __name__ == "__main__":
    support(3, root.parent / "three/transfer/test3.log")
    for h in (4, 5):
        support(h, root / f"{h}.log")
        replay(h, root / f"{h}.log")
