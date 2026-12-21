"""Check the common ordered form against grounded Gaussian fibers and the folded kernel."""

import sys
from functools import cache
from itertools import combinations, permutations
from math import comb
from pathlib import Path
from random import Random

from flint import fmpq as Q
from flint import fmpq_mat as Mat

sys.path.insert(0, str(Path(__file__).resolve().parent))
from interval_four import diag, frame, geom, graphset, sign, stencil, take


def wick(ind, means, pairs):
    """Return one component per number of pairs, retaining the real-row signs."""
    if not ind:
        return [Q(1)]
    x = ind[0]
    row = [means[x] * v for v in wick(ind[1:], means, pairs)]
    if len(ind) % 2 == 0:
        row.append(Q(0))
    for j in range(1, len(ind)):
        for k, v in enumerate(wick(ind[1:j] + ind[j + 1 :], means, pairs)):
            row[k + 1] += pairs[x, ind[j]] * v
    return row


def moment(weights, means, pairs):
    expected = None
    for ind, c in weights:
        z = wick(ind, means, pairs)
        if expected is None:
            expected = [Q() for v in z]
        for k, v in enumerate(z):
            expected[k] += c * v
    return expected


def fiber(edges, probes, times):
    # Compute the independent current differentials from the *vertex* inverse.
    D, C, flags, _ = frame(edges, probes)
    E, N = D.nrows(), D.ncols()
    L = len(probes)
    h = E - N
    j = L - 1
    ell = h - j
    inv = diag([Q(1, t) for t in times])
    ground = inv * D * (D.transpose() * inv * D).inv()
    Y = take(ground, range(E), range(2))
    covariance = ground * D.transpose() * inv / 2
    derivative = 2 * covariance - inv
    # C R = 1. Use any right inverse, here the orthogonal one.
    chords = (C * C.transpose()).inv() * C
    dy = Mat(
        [
            row
            for mu in range(2)
            for row in (
                chords * derivative * diag([Y[i, mu] for i in range(E)])
            ).tolist()
        ]
    )
    choices = []
    for J in combinations(range(1, E), ell):
        H = tuple(a for a in range(1, E) if a not in J)
        d = sign(J + H) * take(dy, range(2 * h), H).det()
        if not d:
            continue
        cols = [[int(i == a) for a in J] for i in range(E)]
        choices.append((J, d, cols))

    def evaluate(order):
        # Probe list already decreasing. Each gap moves all preceding probe heads.
        gaps = Mat(E, j)
        for k in range(j):
            for v in order[: k + 1]:
                gaps[E - L + v, k] = -1
        delta = Mat([[i + 1] for i in range(j)])
        offset = gaps * delta
        means = -((inv - 2 * covariance) * offset) / 2
        P = sign(
            [2 * (E - L + v) + 1 for v in order] + [k for group in flags for k in group]
        )
        scalar = P * (-1) ** (comb(h, 2) + h * j)

        def weights():
            for J, d, cols in choices:
                m = Mat([x + y + z for x, y, z in zip(D.tolist(), cols, gaps.tolist())])
                yield J, d * scalar * m.det()

        return moment(weights(), [means[i, 0] for i in range(E)], covariance)

    return evaluate


def closed(h):
    """Directional exterior derivative of the full Gaussian form at rational data."""
    rng = Random(57 + h)

    def vec(n):
        return Mat([[rng.randrange(-7, 8) for _ in range(n)] for _ in range(h)])

    def symmetric():
        R = vec(h)
        return R + R.transpose()

    V = vec(h)
    M = V * V.transpose() + diag([1] * h)
    inv = M.inv()
    b = vec(1)
    z = inv * b
    I = range(h + 1)
    dt = [symmetric() for i in I]
    db = [vec(1) for i in I]
    B = [u - v * z / 2 for u, v in zip(db, dt)]
    P = [[(-a * inv * c) / 2 for c in dt] for a in dt]
    total = wrong = Q(0)
    for i in I:
        dinv = -(inv * dt[i] * inv)
        dz = dinv * b + inv * db[i]
        scalar = -(db[i].transpose() * z + b.transpose() * dz)[0, 0] / 4
        scalar -= sum((inv * dt[i])[r, r] for r in range(h)) / 2
        dB = [-v * dz / 2 for v in dt]
        dP = [[(-a * dinv * c) / 2 for c in dt] for a in dt]

        @cache
        def eval_rows(indices, flip, dB=dB, dP=dP):
            if not indices:
                return Q(1), Q(0)
            r, x = indices[0]
            a, c = eval_rows(indices[1:], flip)
            val = a * B[x][r, 0]
            derivative = c * B[x][r, 0] + a * dB[x][r, 0]
            for j, (s, y) in enumerate(indices[1:], 1):
                a, c = eval_rows(indices[1:j] + indices[j + 1 :], flip)
                val += flip * a * P[x][y][r, s]
                derivative += flip * (c * P[x][y][r, s] + a * dP[x][y][r, s])
            return val, derivative

        for order in permutations([k for k in I if k != i]):
            pairs = tuple(enumerate(order))
            for flip in (1, -1):
                a, c = eval_rows(pairs, flip)
                differential = sign((i,) + order) * (c + scalar * a)
                if flip == 1:
                    total += differential
                else:
                    wrong += differential
        eval_rows.cache_clear()
    assert not total and bool(wrong) == (h > 1)
    print("real rows", h, "d rho", total, "reversing Wick sign detected", bool(wrong))


def compare():
    total = 0
    for h in range(1, 5):
        for L in range(2, h + 2):
            n = 0
            live = [0] * ((h - L + 1) // 2 + 1)
            for edges, probes, _ in graphset(h, L):
                times = [(i + 5) ** 3 + 3 * i for i in range(len(edges) + L)]
                sigma, _, C0, K, V, _, cov, _, U, _ = geom(edges, probes, times)
                points = list(stencil(C0, K))
                f = fiber(edges, probes, times)
                for order in permutations(range(L)):
                    n += 1
                    y = f(order)
                    tau = [-comb(order.index(k) + 1, 2) for k in range(L)]
                    b = Mat([[x - tau[-1]] for x in tau[:-1]])
                    v = V * b / 2
                    x = moment(points, [v[i, 0] for i in range(v.nrows())], cov)
                    if x is None:
                        x = [0] * len(live)
                    if y is None:
                        y = [0] * len(live)
                    assert len(x) == len(y) == len(live)
                    assert [sigma * a for a in x] == [U**2 * a for a in y], (
                        h,
                        L,
                        edges,
                        probes,
                        order,
                        x,
                        y,
                    )
                    for k, a in enumerate(x):
                        live[k] += bool(a)
            total += n
            assert all(live)
            print(
                "h L",
                h,
                L,
                "ordered",
                n,
                "nonzero by number of pairs",
                *live,
                flush=True,
            )
    assert total == 962


def signs():
    line = bulk = 0
    for n in range(9):
        for m in range(9 - n):
            for s in range(2 * m + 2):
                # An outer line site has two flags after substitution.
                No = 2 * m + 1 - s
                Eo = No + m
                for k in range(2 * n + 2):
                    Ni = 2 * n + 1 - k
                    Ei = Ni + n
                    j = k + s
                    h = n + m
                    for t in range(s + 1):
                        # Explicit permutation of Schwinger variables, gaps and flags.
                        a = list(range(Ei))
                        b = list(range(Ei, Ei + Eo))
                        gaps = list(range(Ei + Eo, Ei + Eo + j))
                        move = sign(a + gaps[t : t + k] + b + gaps[:t] + gaps[t + k :])
                        flag = sign(
                            list(range(t + k + 1))
                            + list(range(j + 1, j + 1 + 3 * Ni))
                            + list(range(t + k + 1, j + 1))
                        )
                        inner = list(range(Ni))
                        outer = list(range(Ni, Ni + No))
                        basis = sign(inner + list(range(Ni + No, Ni + No + n)) + outer)
                        old = (
                            (-1) ** (comb(h, 2) + h * j + j + n + n * m)
                            * move
                            * flag
                            * basis
                        )
                        new = (-1) ** (comb(n, 2) + n * k + comb(m, 2) + m * s + t)
                        assert old == new
                        line += 1
                if n % 2 == 0:
                    h = n + m
                    assert (-1) ** (comb(h, 2) + h * s + s + n + n * m) == (-1) ** (
                        comb(m, 2) + m * s + s + n // 2
                    )
                    bulk += 1
    print("face signs through eight cycles", line, "line", bulk, "bulk")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    signs()
    for n in range(1, 6):
        closed(n)
    compare()
