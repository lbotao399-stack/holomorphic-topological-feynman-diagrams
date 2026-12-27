from pieri import *
from collections import Counter
import time, subprocess, resource

here = Path(__file__).parent.resolve()
data = Path("work")


@cache(None)
def prev(h):
    if h in (4, 5):
        from preceding import prev as other

        return other(h)
    assert h == 3
    out = {}
    for line in (here.parent / "adjacent.log").read_text().splitlines():
        x = list(map(int, line.split()[1:]))
        out[tuple(x[:3])] = (x[7], x[6], x[8], x[-2])
    assert len(out) == 49
    return out


def layer(h, s):
    return {mu: n[-1] for mu, n in sorted(prev(h).items()) if sum(mu) == s}


def tok(mu):
    return "_".join(map(str, mu))


def worker():
    return subprocess.Popen(
        [str(Path("column" + str(P)).resolve())],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        text=True,
    )
