"""Coverage of (7,5,5) relation descendants on transport support in degree 22."""

import os
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
wall = Path(os.environ.get("WALL_ROOT", here.parent)).resolve()
sys.path[:0] = [str(wall / "kernel"), str(wall)]
from characters import char, extra, label, schur_lie

from shear8 import one, partitions, scalar
from two8 import two


def main():
    assert __debug__
    assert all(not one(s) or two(s) for s in partitions(20))
    assert all(not scalar(s) or one(s) for s in partitions(21))
    columns = {}
    for line in (here / "columns.txt").read_text().splitlines():
        q, name, actors, images, *cols = line.split()
        key = int(q), name
        assert key not in columns and len(cols) == int(actors) + int(images)
        columns[key] = int(actors), int(images)
    for q, support in [(20, two), (21, one), (22, scalar)]:
        rel = char(lambda p: extra((7, 5, 5), p), q)
        act = char(lambda p: schur_lie((8, 4, 4), p[1:]) if p[0] == 1 else 0, q)
        required = [s for s in rel if support(s)]
        for s in required:
            assert s[0] <= 12 and len(s) <= 8 and sum(s) == q
            assert columns.pop((q, label(s))) == (act[s], rel[s])
        print(
            q,
            "blocks",
            len(required),
            "target actions",
            sum(act[s] for s in required),
            "images",
            sum(rel[s] for s in required),
        )
    assert not columns


if __name__ == "__main__":
    main()
