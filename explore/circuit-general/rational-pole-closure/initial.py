"""Exact K4 test of the initialized cotree equation, including index-two cells."""

from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations
import json
from flint import fmpz_mat, fmpq_mat, fmpq as Q, fmpq_mpoly_ctx

E = 6
D = 2
ORDER = 6
EDGES = list(combinations(range(4), 2))
TREES = [
    T
    for T in combinations(range(E), 3)
    if len(set().union(*(EDGES[i] for i in T))) == 4
]
U = [(1,) + tuple(int(i not in T) for i in range(E - 1)) for T in TREES]
W = (2, 2, 5, 8, 9, 3, 3, 11, 5, 9, 7, 2, 7, 11, 5, 4)
DISPLACE = (9, 12, 3, 12, 1, 4, 4, 8, 9, 2, 5, 3, 8, 8, 3, 1)
DELTA = tuple(-sum(a * b for a, b in zip(DISPLACE, r)) for r in zip(*U))


def dot(a, b):
    return sum(i * j for i, j in zip(a, b, strict=True))


def mul(M, x):
    return tuple(dot(row, x) for row in M)


def add(x, y, scale=1):
    return tuple(a + scale * b for a, b in zip(x, y, strict=True))


def classify():
    cells = []
    for S in combinations(range(len(U)), E):
        M = fmpz_mat([U[i] for i in S]).transpose()
        d = abs(int(M.det()))
        if not d:
            continue
        # The inverted matrix is used exactly, including for higher index
        # candidate bases which need not belong to the lower subdivision.
        dual = fmpq_mat([[W[i] for i in S]]) * M.inv()
        gap = [D * (W[j] - dot(dual.tolist()[0], u)) for j, u in enumerate(U)]
        if min(gap) < 0:
            continue
        assert gap.count(0) == E and d in (1, 2)
        B = tuple(tuple(int(y) for y in r) for r in (D * M.inv()).tolist())
        assert fmpz_mat(B) * M == fmpz_mat(
            [[D * int(i == j) for j in range(E)] for i in range(E)]
        )
        f = tuple(int(y) for y in (D * dual).tolist()[0])
        assert all(dot(f, u) + g == D * w for u, g, w in zip(U, gap, W))
        eta = mul(B, DELTA)
        assert all(eta)
        cells.append((f, B, eta, tuple(map(int, gap)), d, S))
    return sorted(cells, key=lambda row: -dot(row[0], DELTA))


CELLS = classify()
HGT = [c[0] for c in CELLS]


@cache
def h(x):
    return max(map(lambda f: dot(f, x), HGT))


@cache
def assigned(x):
    i = next(i for i, f in enumerate(HGT) if dot(f, x) == h(x))
    _, B, eta, *_ = CELLS[i]
    lam = mul(B, x)
    assert min(lam) >= 0 and all(y or sign > 0 for y, sign in zip(lam, eta))
    return i, lam


def boxes():
    rows = []
    for i, (_, B, eta, g, d, S) in enumerate(CELLS):
        classes = {tuple(0 for j in range(E))}
        # Index two requires only the column classes and zero.
        classes.update(tuple(z % D for z in col) for col in zip(*B))
        assert len(classes) == d
        for residue in sorted(classes):
            coeff = [D if k == 0 and sign < 0 else k for k, sign in zip(residue, eta)]
            x = mul(tuple(zip(*(U[j] for j in S))), coeff)
            assert all(t % D == 0 for t in x)
            x = tuple(t // D for t in x)
            assert assigned(x) == (i, tuple(coeff))
            rows.append(x)
    assert len(rows) == len(set(rows))
    return rows


BOX = boxes()
INDEX = {x: j for j, x in enumerate(BOX)}
SIZE = len(BOX)
IDENTITY = [fmpq_mat([[int(i == j) for j in range(SIZE)]]) for i in range(SIZE)]
ZERO = fmpq_mat(1, SIZE)


def shift(y, j, k):
    x = add(y, U[j])
    gap = h(y) + D * W[j] - h(x)
    assert gap >= 0
    if gap > k:
        return ZERO
    return row(x, k - gap)


@cache
def row(x, k):
    if x in INDEX:
        return IDENTITY[INDEX[x]] if k == 0 else ZERO
    i, lam = assigned(x)
    f, B, eta, g, d, S = CELLS[i]
    a = next(j for j, z in enumerate(lam) if z > D or (z == D and eta[j] > 0))
    y = add(x, U[S[a]], -1)
    assert assigned(y)[0] == i and y[0] > 0
    ans = row(y, k) * Q(lam[a] - D, D * y[0])
    for j, u in enumerate(U):
        if g[j]:
            coeff = dot(B[a], u)
            if coeff:
                ans = ans - shift(y, j, k) * Q(coeff, D)
    return ans


def system():
    entries = []
    for k in range(ORDER + 1):
        A = []
        for ix, x in enumerate(BOX):
            cols = [shift(x, j, k) for j in range(len(U))]
            # Test every original total derivative, also those not used in lowering.
            for p in range(E):
                assert x[0] * sum((v for v, u in zip(cols, U) if u[p]), ZERO) == x[
                    p
                ] * row(x, k)
            r = h(x) * row(x, k) - D * x[0] * sum(
                (w * v for w, v in zip(W, cols)), ZERO
            )
            if not k:
                assert not any(r.tolist()[0][: ix + 1])
            A.append(r.tolist()[0])
        entries.append(fmpq_mat(A))
    return entries


CTX = fmpq_mpoly_ctx.get(("Pi", "L2", "Z3", "Z5", "T"))
PI, L2, Z3, Z5, T = CTX.gens()
ONE = PI**0
ZETA = [None, None, PI**2 / 6, Z3, PI**4 / 90, Z5]


def gamma_piece(lam, eta, Q0, log_multiplier, det):
    # lam and eta use the same denominator D=2.
    poles = sum(a % 2 == 0 and a <= 0 for a in lam)
    assert poles < E
    coeff = Q(1, det)
    log = [ONE * 0 for _ in range(E)]
    log[1] = -log_multiplier * T
    half = 0
    for a, s, sign in list(zip(lam, eta, [1] * E)) + [(2 * Q0, 2 * DELTA[0], -1)]:
        t = Q(s, 2)
        if a % 2:
            half += 1
            log[1] -= 2 * t * L2
        for j in range(2, poles + 1):
            log[j] += sign * ((2**j - 1) if a % 2 else 1) * (-t) ** j * ZETA[j] / j
        # Remove integer shifts from Gamma(1+x) or Gamma(1/2+x).
        start = 1 if a % 2 else 2
        direction = 1 if a >= start else -1
        for p in range(min(a, start), max(a, start), 2):
            sign0 = sign * direction
            if not p:
                coeff /= t
                continue
            coeff *= Q(p, 2) ** sign0
            for j in range(1, poles + 1):
                log[j] -= sign0 * Q(-s, p) ** j * ONE / j
    assert half % 2 == 0
    result = [coeff * PI ** (half // 2)]
    for i in range(1, poles + 1):
        result.append(
            sum((j * log[j] * result[i - j] for j in range(1, i + 1)), ONE * 0) / i
        )
    return result


def expansions(x):
    laurent = [[0 * ONE for j in range(E)] for k in range(ORDER + 1)]
    count = 0
    for f, B, eta, g, d, S in CELLS:
        n = h(x) - dot(f, x)
        if n > ORDER:
            continue
        slots = [(w, mul(B, U[j])) for j, w in enumerate(g) if 0 < w <= ORDER - n]

        def visit(begin, lam, k, mult, prev):
            nonlocal count
            count += 1
            result = gamma_piece(lam, eta, x[0], dot(f, DELTA), d)
            for a, c in enumerate(reversed(result)):
                laurent[k][a] += mult * c
            for j in range(begin, len(slots)):
                w, v = slots[j]
                if k + w <= ORDER:
                    num = prev + 1 if j == begin else 1
                    visit(j, add(lam, v), k + w, -mult / num, num)

        visit(0, mul(B, x), n, Q(1), 0)
    assert all(not any(r[1:]) for r in laurent)
    return [r[0] for r in laurent], count


def info(system):
    exp = []
    num = 0
    for x in BOX:
        polys, terms = expansions(x)
        exp.append(polys)
        num += terms
        _, lam = assigned(x)
        assert polys[0].degrees()[-1] == lam.count(0)
    for k in range(ORDER + 1):
        for i in range(SIZE):
            left = exp[i][k].derivative(4) + k * exp[i][k]
            rhs = ONE * 0
            for j in range(k + 1):
                for a, c in enumerate(system[j].tolist()[i]):
                    if c:
                        rhs += c * exp[a][k - j]
            assert left == rhs
    x = (2, 1, 1, 1, 1, 1)
    i = INDEX[x]
    J = system[0]
    ranks = []
    while True:
        ranks.append(J.rank())
        if not ranks[-1]:
            break
        J = J * system[0]
    receipt = dict(
        heights=W,
        trees=TREES,
        delta=DELTA,
        cells=sorted(Counter(c[4] for c in CELLS).items()),
        boxes=SIZE,
        box_levels=sorted(Counter(x[0] for x in BOX).items()),
        series_order=ORDER,
        system_ranks=[M.rank() for M in system],
        residue_power_ranks=ranks,
        lowered_coefficients=row.cache_info().currsize,
        gamma_products=num,
        total_derivatives=(ORDER + 1) * SIZE * E,
        differential_rows=(ORDER + 1) * SIZE,
        log_degrees=sorted(Counter(int(r[0].degrees()[-1]) for r in exp).items()),
        centre=dict(x=x, box=i, height_times_two=h(x), series=[str(v) for v in exp[i]]),
        system_hash=sha256(repr([m.tolist() for m in system]).encode()).hexdigest(),
        series_hash=sha256(repr(exp).encode()).hexdigest(),
    )
    return receipt


if __name__ == "__main__":
    print(json.dumps(info(system()), indent=2))
