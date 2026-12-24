"""Support of the pure hexagon image at eight vector inputs."""

import sys
from collections import Counter
from pathlib import Path
from runpy import run_path


def check(root):
    prior = run_path(str(root / "wall" / "paths" / "spin-ten" / "endpoint.py"))
    prior["one_strip"]()
    prior["contact"]()
    shapes = set()
    for f in (1, 3, 5):
        part = prior["supports"](f, 6).get((0, 0), set())
        shapes.update(part)
        assert all(w[0] <= 7 and w[2] <= 6 for w in part)
        assert all(w[0] <= 6 for w in part if not w[4])
        print("lower width", f, sorted(Counter(w[2] for w in part).items()))
    low = sorted(w for w in shapes if not w[4])
    assert len(low) == 4
    print("fifth zero", low)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required.")
    root = (
        Path(sys.argv[1]).resolve()
        if len(sys.argv) == 2
        else Path(__file__).resolve().parents[3]
    )
    del sys.argv[1:]
    check(root)
