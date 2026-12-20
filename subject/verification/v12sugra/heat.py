"""Evaluate the ordered heat orientation and challenge the cancellation coefficient."""

from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial, lcm, prod

from cycles import EX, EY, ORDINARY
from ledger import SHAPES, determinant, supported


def exact_det(rows):
    scales = [lcm(*(x.denominator for x in row)) for row in rows]
    return F(
        determinant([[int(x * d) for x in row] for row, d in zip(rows, scales)]),
        prod(scales),
    )


def oriented(shape, weights):
    w = tuple(F(v, sum(weights)) for v in weights)
    sa, sb, sc = (1 / v for v in w)
    u = sa * sb + sa * sc + sb * sc
    assert u == 1 / prod(w)
    inv = [[(sb + sc) / u, sb / u], [sb / u, (sa + sb) / u]]
    db = [[sa**2 - sb**2, sb**2], [sb**2, -(sb**2)]]
    dc = [[sa**2, 0], [0, -(sc**2)]]
    real = (
        -sum(
            inv[i][j] * (db[0][i] * dc[j][1] - dc[0][i] * db[j][1])
            for i in (0, 1)
            for j in (0, 1)
        )
        / 2
    )
    assert real == u / 2
    columns = (EX, EY, EX, *((0, 0, *p) for p in ORDINARY), tuple(-x for x in EY))
    label, vol = next(iter(supported(shape).items()))
    vol *= (-1) ** sum(i > j for i, j in combinations(label, 2))
    cycle = ((1, 0), (-1, 1), (0, -1))
    path = iter(label)
    jac = []
    holo = []
    offset = 0
    for i, n in enumerate(shape):
        prefix = [0] * 5
        for j in range(n):
            x = F(2 * (j + 1), n * (n + 1))
            dt = [x / w[i]]
            dt += [F(int(k == j) - int(j == 0), w[i]) for k in range(1, n)]
            dt[1:1] = [0] * offset
            dt.extend([0] * (11 - len(dt)))
            dt.extend(x * (int(i == 0) - int(i == k)) / w[i] ** 2 for k in (1, 2))
            jac.append(dt)
            if j:
                p = columns[int(next(path))]
                prefix = [x + y for x, y in zip(prefix, p)]
                holo.append([x * c / w[i] for x in prefix for c in cycle[i]])
        offset += n - 1
    orient = exact_det(jac)
    det = exact_det(holo)
    assert orient == (-1) ** (shape[1] - 1) * prod(
        v ** (-n - 1) for v, n in zip(w, shape)
    )
    assert det == (-1) ** shape[1] * vol * prod(v ** (1 - n) for v, n in zip(w, shape))
    # The common irrational power U^(-11/2) is omitted on both sides.
    assert (-1 if orient < 0 else 1) * real * det == -F(vol, 2) * prod(
        v ** (-n) for v, n in zip(w, shape)
    )


def negative_controls():
    heat = F((-1) ** comb(5, 2), (2**6) ** 2)
    odd_edges = comb(13, 2)
    assert all((-1) ** (odd_edges - j) * (-1) ** j == 1 for j in range(13))
    graph = -1008 * heat
    bracket = 252 * 24**3
    ratio = -graph / bracket
    assert ratio == F(1, 1024 * 24**3)
    print("Graph in units g/pi^10", graph, "cancellation ratio in units pi^-10", ratio)
    for sigma2, roots in [(-1, 1), (1, 1), (-1, 12)]:
        calibrated = F(-sigma2, 4 * 256 * 24**3)
        residual = graph * roots + bracket * calibrated
        assert residual == graph * (roots + sigma2)
        print(
            "sigma^2",
            sigma2,
            "root count",
            roots,
            "residual in units g hbar^2/pi^10",
            residual,
        )
    # Restriction formula (2) of planar-nine. The two transverse groups
    # give trace(M^2) = -2uv and det(alpha_1,alpha_2,alpha_3) = 1.
    for x, y in [(2, 3), (1, 4)]:
        t = (-x, -y, 1, 0)
        d = [v - w for v, w in combinations(t, 2)]
        r = prod(d) * sum(z * z for z in d)
        pairing = -F(3, 80) * r * (-2) ** 3 * factorial(3) ** 2
        assert pairing and (x != 2 or pairing == 31104)
        print(
            "Planar third label",
            (x, y),
            "rank-four momentum span, graph zero, mixed bracket in units g^4",
            pairing,
        )


if __name__ == "__main__":
    for shape in SHAPES:
        for weights in [(1, 1, 1), (1, 2, 3), (7, 3, 5)]:
            oriented(shape, weights)
    print("15 Pfaffian, radial and cycle orientation checks")
    negative_controls()
