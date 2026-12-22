"""Verify the small relative kernel bounds, reusing the endpoint replay."""

from collections import Counter
from pathlib import Path
import sys


def check(orbit, planar, full):
    # Keys: (planar length, planar weight, shear, normal, sheaf degree).
    expected = {
        10: Counter({(3, 12, 0, 7, 0): 1}),
        11: Counter({(4, 12, 0, 7, 0): 2}),
        12: Counter({(5, 12, 0, 7, 0): 2, (3, 9, 5, 4, 4): 1}),
        13: Counter({(6, 12, 0, 7, 0): 4, (3, 9, 6, 4, 3): 1,
                     (4, 9, 5, 4, 4): 6}),
    }
    for m, entries in expected.items():
        assert orbit(m, 0) == entries
        assert all(key[-1] == 0 for key in orbit(m, -1))
        print("m", m, "shift -1", sorted(entries.items()))
    # Exactness at every length is the planar relative rank input.
    ranks = {}
    for n in range(3, 8):
        dim = planar(n, 12)[0] - planar(n, 12)[2]
        ranks[n] = dim - ranks.get(n-1, 0)
        assert 0 <= ranks[n] <= dim
    assert ranks == {3: 1, 4: 1, 5: 1, 6: 3, 7: 0}
    print("planar outgoing ranks", ranks)
    assert sum(expected[11].values()) == ranks[3]+ranks[4] == 2
    upper = sum(expected[12].values())
    print("bounds: kernel", upper, "mod incoming", upper-ranks[4],
          "closed mod incoming", upper-ranks[4]-ranks[5])
    assert upper == 3 and upper-ranks[4]-ranks[5] == 1
    trace = {(u, c, sheaf): full(u, c, 6-sheaf)
             for u, c, sheaf in [(5, 4, 4), (5, 3, 4), (4, 4, 5),
                                 (6, 4, 3), (6, 3, 3)]}
    assert list(trace.values()) == [Counter({7: 1})] + [Counter()] * 4
    assert planar(3, 9)[7] - planar(3, 9)[9] == 1
    print("full highest-weight-seven", [(k, v[7]) for k, v in trace.items()])
    print("trace connecting scalar", (5+4)//3)
    before = {
        12: Counter({(6, 12, 0, 6, 0): 8, (3, 8, 7, 2, 5): 1,
                     (4, 8, 6, 2, 6): 2}),
        13: Counter({(7, 12, 0, 6, 0): 6, (3, 8, 8, 2, 4): 1,
                     (4, 8, 7, 2, 5): 6, (5, 8, 6, 2, 6): 3}),
    }
    for m in (12, 13):
        assert orbit(m, 1) == before[m]
        print("m", m, "shift -2", sorted(before[m].items()))
        target = 16 - m
        possible = [target-k[-1] for k in before[m] if target-k[-1] >= 2]
        assert possible == [target]
    assert 2 * ranks[6] == before[13][7, 12, 0, 6, 0]
    for survives in (0, 1):
        dimension = 2+survives
        incoming, outgoing = ranks[4], ranks[5]+survives
        assert dimension == incoming+outgoing
        print("extra survives", survives, "dimension", dimension,
              "incoming", incoming, "outgoing", outgoing, "cohomology 0")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from endpoint import orbit, planar

    from stabilizer import full

    check(orbit, planar, full)
