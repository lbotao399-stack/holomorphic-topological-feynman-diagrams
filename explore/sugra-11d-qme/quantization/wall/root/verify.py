"""Check that the stored action tests cover every multiplicity."""

from collections import Counter
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "kernel"))
import characters as c  # noqa: E402


def main():
    source = Counter()
    for q in range(5, 10):

        def polynomial(p):
            return c.schur_lie((2, 2), p[1:]) if p and p[0] == 1 else 0

        s = c.char(polynomial, q)
        print(q, len(s), sum(s.values()), c.size(s))
        source.update({(q, c.label(label)): x for label, x in s.items()})
    for line in (here / "action.txt").read_text().splitlines():
        q, r, t, name, u, v, *a = line.split()
        assert int(r) == int(t) == 2
        assert int(u) == int(v) == len(a) == source.pop((int(q), name))
    assert not source


if __name__ == "__main__":
    main()
