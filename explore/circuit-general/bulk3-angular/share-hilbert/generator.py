"""Certified reconstruction of the 410 bare rational polynomial spaces."""

from pathlib import Path
from functools import lru_cache
from math import lcm, prod
from random import Random
import sys, json, subprocess
from flint import nmod_mat, fmpz
import numpy as np

HERE = Path(__file__).resolve().parent
BULK = HERE.parent
sys.path.insert(0, str(BULK))
from share_rank import graph_data, ROWS

table = json.loads((BULK / "share_complete.json").read_text())
ranks = table["ranks"]
primes = (2147483647, 2147483629, 2147483587, 2147483579, 2147483563, 2147483549)
assert len(set(primes)) == 6 and all(fmpz(p).is_prime() for p in primes)


def exp(i):
    a = tuple((i // 5**j) % 5 for j in range(4))
    return (*a, 11 - sum(a))


order = sorted([i for i in range(625) if exp(i)[-1] >= 0], key=lambda i: exp(i)[::-1])
high = [i for i in range(625) if exp(i)[-1] < 0]
assert (len(order), len(high)) == (555, 70)
assert 135**11 * 5**3 * 15 * (2475000**10) < 2**302
mons = [exp(i) for i in order]


@lru_cache(maxsize=16384)
def lift(a):
    """Small rational candidate, verified later by integer relations."""
    u, v = primes[0], a
    x, y = 0, 1
    while v > 32767:
        q, r = divmod(u, v)
        x, y = y, x - q * y
        u, v = v, r
    assert abs(y) <= 32767 and (a * y - v) % primes[0] == 0 and y
    return (v, y) if y > 0 else (-v, -y)


def recover(t, expected):
    """Generate primitive rows and the integer relations among columns."""
    p = primes[0]
    t, rank = nmod_mat(t.tolist(), p).rref()
    if rank < expected:
        return None, None
    assert rank == expected
    rows = t.tolist()[:rank]
    piv = [next(j for j, v in enumerate(row) if v) for row in rows]
    assert piv == sorted(set(piv))
    basis = [{piv[i]: (1, 1)} for i in range(rank)]
    rel = []
    for j, col in enumerate(zip(*rows)):
        if j in piv:
            continue
        d = 1
        col = {i: lift(int(v)) for i, v in enumerate(col) if v}
        for i, pair in col.items():
            basis[i][j] = pair
            d = lcm(d, pair[1])
        rel.append([(j, d)] + [(piv[i], -a * (d // b)) for i, (a, b) in col.items()])
    ans = []
    for row in basis:
        d = lcm(*(b for a, b in row.values()))
        ans.append([(j, a * (d // b)) for j, (a, b) in sorted(row.items())])
    return ans, rel


def generate(i, exe, extra=8):
    assert extra <= 512
    samples = ranks[i] + extra
    rng = Random(i + 20261213)
    # The chosen sample length vectors are tested for full rank.
    lengths = [rng.randrange(1, 6) for _ in range(12 * samples)]
    data = " ".join(
        map(str, sum(graph_data(ROWS[i]), []) + [samples] + lengths)
    ).encode()

    def read(k):
        a = subprocess.run(
            [exe],
            input=str(k).encode() + b" " + data,
            stdout=subprocess.PIPE,
            check=True,
        )
        t = np.frombuffer(a.stdout, dtype=np.uint32).reshape(samples, 625)
        assert not t[:, high].any()
        return t[:, order].astype(np.int64)

    t = read(0)
    basis, rel = recover(t, ranks[i])
    if basis is None:
        return generate(i, exe, extra * 2)
    assert len(basis) == ranks[i], (i, len(basis), ranks[i])
    assert len(rel) == 555 - ranks[i]
    # The determinant coefficient bound is 2^151 after clearing U^5.
    norm = max((sum(abs(a) for j, a in eq) for eq in rel), default=0)
    assert norm * primes[0] < 2**63 and norm * (1 << 151) < prod(primes)
    if rel:
        for k, p in enumerate(primes):
            if k:
                t = read(k)
            # Signed int64 is safe by the checked l1 bound.
            for eq in rel:
                v = sum(a * t[:, j] for j, a in eq)
                assert not (v % p).any(), (i, k, eq)
    return dict(index=i, norm=norm, rows=basis, samples=samples)
