"""One labelled current in the two comparison rows at determinant ten."""

from collections import Counter
from pathlib import Path
import sys

assert __debug__


def test(root, prime):
    here = root / "wall" / "paths" / "four-spin"
    sys.path[:0] = [str(root / "odd" / sub) for sub in ("sextic", "quartic")]
    sys.path.append(str(here / "labelled"))
    import algebra as a

    a.P = prime
    import replay
    import marked
    import speed  # noqa: F401  Install the labelled hook factors.
    from transport import Labelled

    base = replay.quadratic(False)
    for h in range(6):
        targets = Counter()
        parts = base[0][h]
        print("quadratic", h, "maximum third row", max(v[2] for v in parts))
        if h > 3:
            continue
        for v, n in parts.items():
            assert v[-1] >= -h
            for m in range(1, 11 + h):
                for w, k in marked.product(v, m).items():
                    if w[0] > 10:
                        continue
                    if w[1] >= 2 + h or h < 2 and w[0] >= 3 + h:
                        assert sum(w) == h + m + 1
                        targets[w] += n * k
        incoming = outgoing = 0
        for w, n in sorted(targets.items()):
            m = sum(w) - h - 1
            b, c = Labelled.arrows(base, m, h, w, n)
            assert b.nrows() == n == c.ncols() and not (c * b).rank()
            i, j = b.rank(), c.rank()
            assert i + j == n, (h, m, w, n, i, j)
            incoming += i
            outgoing += j
        print("one current", h, len(targets), incoming, sum(targets.values()), outgoing)


if __name__ == "__main__":
    root = next((p for p in Path(__file__).resolve().parents if (p / "odd" / "quartic" / "algebra.py").is_file()), None)
    if len(sys.argv) > 2:
        root = Path(sys.argv[2])
    if root is None:
        raise SystemExit("Specify the quantization directory after the prime")
    test(root, int(sys.argv[1]) if len(sys.argv) > 1 else 1009)
