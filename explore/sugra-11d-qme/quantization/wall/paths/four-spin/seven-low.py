"""Gradient of the fifth two-form at determinant nine."""

import sys
from pathlib import Path


def replay_low(q, prime):
    sys.path[:0] = [str(q / "odd" / "sextic"), str(q / "odd" / "quartic")]
    import algebra
    import replay

    algebra.P = prime
    from transport import Labelled

    base = replay.quadratic(False)
    for h, p in ((3, 0), (4, 1)):
        Labelled(h, (9,) * (5 - p) + (8,) * p, 4).step(base)
        print("done", h)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    q = Path(sys.argv[2]) if len(sys.argv) == 3 else Path(__file__).resolve().parents[3]
    replay_low(q, int(sys.argv[1]))
