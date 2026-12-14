"""Independent matrix and invariant-ring tests for quantum-class.md."""

from itertools import product

from fractions import Fraction as F
import json
import numpy as np
from flint import fmpz_mat, fmpz_mpoly_ctx


def blocks(n):
    # Both outer colors are matrix units. Internal lines sum over
    # E_ij paired with E_ji. Each fan vertex commutes neighboring units.
    d = n * n
    unit = np.eye(d, dtype=np.int64).reshape(d, n, n)
    X = unit.transpose(0, 2, 1)[:, None]
    Y = unit[None]
    edge = X @ Y - Y @ X

    # Reverse the left external label to restore E_ij there.
    def restore(x):
        return x.reshape(n, n, d).swapaxes(0, 1).reshape(d, d)

    diagonal = [np.roll(np.array([1, -1] + [0] * (n - 2)), k) for k in range(n)]
    count = active = 0
    for offset in range(n):
        matrices = []
        for i in range(6):
            k = (i + offset) % n
            right = diagonal[k] ** ((i + offset) % 5)
            M = edge * right
            matrices.append(M.transpose(0, 2, 1, 3).reshape(d * n, d * n))
        for m in range(2, 7):
            # Every consecutive multi-trace cut, including a single trace.
            for cuts in product([0, 1], repeat=m - 1):
                answer = np.eye(d, dtype=np.int64)
                block = np.eye(d * n, dtype=np.int64)
                for v, cut in zip(matrices, cuts + (1,)):
                    block = block @ v
                    if cut:
                        value = np.trace(block.reshape(d, n, d, n), axis1=1, axis2=3)
                        answer = answer @ value
                        block = np.eye(d * n, dtype=np.int64)
                tensor = restore(answer)
                for h in diagonal:
                    # [E_ij,H]=(h_j-h_i)E_ij. Vary one endpoint or
                    # the other as in Q0 acting on the endpoint pair.
                    delta = (h[None] - h[:, None]).ravel()
                    left = tensor * delta[:, None]
                    right = tensor * delta[None]
                    assert np.all(left + right == 0)
                    count += d * d
                    active += int(np.count_nonzero(left))
    assert active
    return dict(colors=n, endpoint_channels=count, nonzero_left_variations=active)


def basis(n, traceless, limit):
    C = fmpz_mpoly_ctx.get(tuple("x%d" % i for i in range(n)))
    x = list(C.gens())
    if traceless:
        x[-1] = -sum(x[:-1])
    p = [sum(t**k for t in x) for k in range(n + 1)]

    def multiset(d, j):
        if d == 0:
            yield ()
            return
        for k in range(j, min(d, n) + 1):
            for sub in multiset(d - k, k):
                yield (k,) + sub

    from math import prod

    def rank(vals):
        rows = [f.to_dict() for f in vals]
        columns = sorted(set().union(*rows))
        return (
            fmpz_mat([[row.get(k, 0) for k in columns] for row in rows]).rank()
            if vals
            else 0
        )

    left = []
    right = []
    for d in range(1, limit + 1):
        f = []
        g = []
        for part in multiset(d, 2 if traceless else 1):
            if not any(k >= 2 for k in part):
                continue
            f.append(
                sum(
                    k
                    * (x[0] ** (k - 1) - x[1] ** (k - 1))
                    * prod(p[r] for j, r in enumerate(part) if j != i)
                    for i, k in enumerate(part)
                    if k >= 2
                )
            )
        for j in range(1, min(d, n - 1) + 1):
            for part in multiset(d - j, 2 if traceless else 1):
                g.append((x[0] ** j - x[1] ** j) * prod(p[k] for k in part))
        assert rank(f) == len(f)
        assert rank(g) == len(g)
        left.append(len(f))
        right.append(len(g))
    return dict(
        colors=n,
        traceless=traceless,
        scalar_ranks=left,
        covariant_ranks=right,
        pairs=sum(left) * sum(right),
    )


def coefficient(d):
    # Integrate the two ordered endpoint placements on their common square.
    # Expand the ordered affine pairs one at a time before differentiating.
    h = {(0, 0): 1}
    for _ in range(d + 1):
        out = {}
        for (i, j), c in h.items():
            out[i + 1, j] = out.get((i + 1, j), 0) - c
            out[i, j + 1] = out.get((i, j + 1), 0) + c
        h = out
    # Half for path reversal, two equal spinor contributions.
    value = -sum(F(i * c, i * (j + 1)) for (i, j), c in h.items() if i)
    assert value == (F(2, d + 2) if d % 2 == 0 else 0)
    return str(value)


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                ward=[blocks(i) for i in range(2, 5)],
                sectors=[basis(i, t, 10) for i in range(2, 6) for t in (False, True)],
                variation_over_common_factor=[coefficient(d) for d in range(25)],
            ),
            indent=2,
        )
    )
