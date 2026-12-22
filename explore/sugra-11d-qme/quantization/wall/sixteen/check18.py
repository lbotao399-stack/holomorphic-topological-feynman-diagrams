"""Transport-invariant colour shapes and the leading relation in degree 18."""

import sys
from collections import Counter
from fractions import Fraction as F
from functools import cache
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
sys.path.insert(0, str(here / "../../../../type-i/exceptional"))
import fifth
import verify as v
from verify import extra, label, metric, parts, pbw, schur, schur_lie, split, sym_octics

import fourth


# The original table stops at 15. mu(16)=0, mu(17)=-1, mu(18)=0.
@cache
def extended(p):
    if p == (17,):
        return Counter({17: F(1, 17), 1: F(-1, 17)})
    return pbw(p)


fourth.pbw = fifth.pbw = v.pbw = extended


def pass_shear(k):
    mu = tuple(sum(x > j for x in k) for j in range(k[0]))
    for i, x in enumerate(mu):
        if i + 1 < len(mu) and mu[i + 1] == x:
            continue
        nu = mu[:i] + (x - 1,) + mu[i + 1 :]
        a = (nu + (0,) * 4)[:4]
        if a[0] > 6:
            return False
        m = sum(k) - 1 - sum(a)
        if m < 1 + sum(x < 6 for x in a) + sum(x < 5 for x in a):
            return False
    return True


for n in [16, 17, 18]:
    keep = [k[::-1] for k in parts(n) if pass_shear(k[::-1])]
    assert len(keep) == {16: 4, 17: 9, 18: 20}[n]
    print(n, "allowed", " ".join(map(label, keep)))
assert not pass_shear((8, 4, 4))
expected = {}
for shape in [(6, 6), (10, 4), (5, 5, 5)]:
    d = schur(
        lambda p, shape=shape: sum(metric(x) * extra(shape, y) for x, y in split(p)), 17
    )
    assert not any(pass_shear(k) for k in d)
    d = schur(lambda p, shape=shape: schur_lie(shape, p[1:]) if p[0] == 1 else 0, 18)
    allowed = {label(k): i for k, i in d.items() if pass_shear(k)}
    print("action at 18", shape, allowed, "rank", sum(allowed.values()))
    for name, i in allowed.items():
        expected[shape, name] = i
d = schur(sym_octics, 17)
assert {k: m for k, m in d.items() if pass_shear(k)} == {
    (15, 1, 1): 1,
    (14, 2, 1): 1,
    (14, 1, 1, 1): 1,
}
assert sum(expected.values()) == 123
for row in (Path(__file__).parent / "action18.txt").read_text().splitlines():
    a, b, k, m, r, *cols = row.split()
    assert expected.pop(((int(a), int(b)), k)) == int(m) == int(r) == len(cols)
assert not expected


def row(r):
    return (r - 1 + 2 * F(r // 2 - 1, 7), r - 1 + 2 * F(r // 2, 8))


a, b = row(10)
c, d = row(6)
assert a * d - b * c == F(17, 14)
print("double octic prequotient 1511", row(10), row(6), "determinant", a * d - b * c)
