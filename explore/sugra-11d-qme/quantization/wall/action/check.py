"""Source multiplicities for diagonal action in the specified Schur functors."""

import sys
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "sixteen"))
from verify import label, parts, schur, schur_lie  # noqa: E402


def verify(filename, specifications):
    required = {}
    for slot_counts, lengths, row_counts in specifications:
        for slots in slot_counts:
            for length in lengths:
                for unordered in parts(slots):
                    if len(unordered) not in row_counts:
                        continue
                    shape = unordered[::-1]
                    dims = schur(
                        lambda p: schur_lie(shape, p[1:]) if p[0] == 1 else 0,
                        length,
                    )
                    for colour, m in dims.items():
                        assert m > 0
                        omit = (shape, length, colour) in [
                            ((3, 1, 1), 10, (2, 2) + (1,) * 6),
                            ((4, 1), 11, (2, 2) + (1,) * 7),
                        ]
                        required[shape, length, label(colour)] = (m, m - int(omit))
    counts = {}
    for line in (here / filename).read_text().splitlines():
        parity, a, b, c, n, name, dim, rank, *fixed = line.split()
        assert parity in ("0", "1")
        s = tuple(x for x in map(int, [a, b, c]) if x)
        n = int(n)
        assert int(rank) == len(fixed)
        assert required.pop((s, n, name)) == (int(dim), int(rank))
        key = (s, n) if sum(s) == 5 else ("six slots", n)
        d, r = counts.get(key, (0, 0))
        counts[key] = d + int(dim), r + int(rank)
    assert not required
    for key, item in counts.items():
        print(*key, *item)


if __name__ == "__main__":
    verify("small.txt", [([6], range(7, 11), [2, 3]), ([5], [10], [3])])
    verify("eleven.txt", [([5], [11], [2])])
