"""Three exterior triples and three two-form currents. See spin-three.md."""

import importlib.util
import tempfile
from functools import lru_cache
from itertools import combinations, pairwise, product
from pathlib import Path

here = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("spin", here / "spin-rank.py")
spin = importlib.util.module_from_spec(spec)
spec.loader.exec_module(spin)
pairrank = spin.pairrank


def weights():
    shapes = {(3, 2, 2, 2), (3, 3, 1, 1, 1)}
    for _ in range(3):
        shapes = {
            mu
            for seed in shapes
            for u in range(11)
            for mu in pairrank.hook(seed, u)
            if len(mu) <= 5 and sum(mu) <= 37 and sum(max(i - 8, 0) for i in mu) <= 3
        }
    assert all(mu[3] <= 6 for mu in shapes)
    return {
        tuple(8 - i for i in reversed(mu + (0,) * (5 - len(mu))))
        for mu in shapes
        if mu[2] >= 8
    }


@lru_cache(None)
def tableaux(shape, n):
    if len(shape) > n:
        return ()
    cols = [
        combinations(range(n), sum(i > j for i in shape))
        for j in range(shape[0] if shape else 0)
    ]
    return tuple(
        t
        for t in product(*cols)
        if all(all(i <= j for i, j in zip(a, b)) for a, b in pairwise(t))
    )


def columns(lam, n):
    pos = tuple(i for i in lam if i > 0)
    neg = tuple(-i for i in reversed(lam) if i < 0)
    for y in tableaux(neg, n):
        free = tuple(i for col in y for i in col)
        if len(set(free)) != len(free):
            continue
        targets = [
            (None,) if i in free else tuple(j for j in range(n) if j != i)
            for i in range(n)
        ]
        for f in product(*targets):
            for z in tableaux(pos, n):
                orders = tuple(
                    sum(i in col for col in z) + f.count(i) for i in range(n)
                )
                if min(orders) < 2:
                    continue
                # Bit masks 1..7 and 9..15 give momentum and vector minors.
                # Codes 16+3i+j give contractions of vector i with momentum j.
                codes = [8 + sum(1 << i for i in c) for c in y]
                codes.extend(sum(1 << i for i in c) for c in z)
                codes.extend(16 + 3 * i + j for i, j in enumerate(f) if j is not None)
                yield " ".join(map(str, (*orders, len(codes), *codes)))


def main():
    ss = pairrank.shifts(3)
    dims = {lam: pairrank.size(lam, ss, 3) for lam in sorted(weights())}
    data = []
    for lam, d in dims.items():
        for n in (2, 3):
            cols = list(columns(lam, n))
            data.append(f"{n} {len(cols)} {d}")
            data.extend(cols)
    with tempfile.TemporaryDirectory() as tmp:
        (out,) = spin.run(
            Path(tmp), here / "spin-three.cpp", [([], "\n".join(data) + "\n")]
        )
    assert len(out) == 2 * len(dims)
    print("C3 prime 1009 weight dimension rank2 rank3")
    total = incoming = outgoing = 0
    for j, (lam, d) in enumerate(dims.items()):
        n2, c2, a = map(int, out[2 * j].split())
        n3, c3, b = map(int, out[2 * j + 1].split())
        assert (n2, n3) == (2, 3)
        assert a <= c2 and b <= c3 and a + b == d
        print(*lam, d, a, b)
        total += d
        incoming += a
        outgoing += b
    print("sectors dimension rank2 rank3", len(dims), total, incoming, outgoing)


if __name__ == "__main__":
    main()
