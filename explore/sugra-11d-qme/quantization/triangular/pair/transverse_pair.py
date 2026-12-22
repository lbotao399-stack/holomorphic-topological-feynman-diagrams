"""Weyl multiplicities with symmetric positive-degree function marks."""

from itertools import permutations
from collections import Counter
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from transverse import profiles


def weights(s):
    for i in range(s + 1):
        for j in range(s - i + 1):
            yield i, j, s - i - j


def data():
    for p, H in profiles(10).items():
        d = sum(p)
        if len(p) not in (5, 6, 7):
            continue
        for s in range(1, (12 - d) // 2 + 1):
            t = 12 - d - s
            m = 0
            for a in weights(s):
                for b in weights(t):
                    if s == t and a > b:
                        continue
                    for w in permutations((2, 1, 0)):
                        z = tuple(-4 + a[l] + b[l] + 2 - l - w[l] for l in range(3))
                        sg = (-1) ** sum(
                            i < j for k, i in enumerate(w) for j in w[k + 1 :]
                        )
                        m += sg * H[z]
            if m:
                assert m > 0
                yield p, s, t, m


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    dims = Counter()
    for p, s, t, m in data():
        dims[len(p)] += m
        print(s, t, "".join(map(str, p)), m)
    assert dims == {5: 2689, 6: 2670, 7: 1468}
