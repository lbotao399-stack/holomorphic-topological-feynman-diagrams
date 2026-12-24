"""Fourth-row transport for seven vectors and third-row transport for six."""

import sys
from contextlib import chdir
from importlib import import_module
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

assert __debug__
p = (
    Path(sys.argv.pop()).resolve()
    if len(sys.argv) == 2
    else Path(__file__).resolve().parent
)
sys.path.insert(0, str(p.parent / "twelve"))
prepare = import_module("prepare")
tr = import_module("transport")
a = import_module("algebra")
ac = import_module("active")
sys.argv.append(str(prepare.root))
extra = run_path(str(Path(__file__).resolve().with_name("seven-three.py")))
sys.argv.pop()
assert extra["root"] == prepare.root


def seven(w):
    return w[3] >= 3 and sum(max(v, 0) for v in w) >= 15 and w[2] <= 4


def tests():
    for mode in ("K", "Q"):
        extra["products"](mode, {}, fourth=True)
    a.EXACT = False
    a.channels.cache_clear()
    a.rel = a.relations()
    kk, mm = tr.modules()
    higher = tr.rows()[5] | {(14, -1, -1, -1, -2), (14, 1, -1, -1, -1)}
    assert all(w[1] <= 2 for w in higher if sum(w) > 5)
    assert not tr.marked(kk, mm, 6, 13, lambda w: w[2] >= 3)
    kk[7] = ac.K(7)
    mm[7] = ac.load_maps(7)
    assert not tr.marked(kk, mm, 7, 12, seven)


if __name__ == "__main__":
    with TemporaryDirectory() as tmp, chdir(tmp):
        tests()
