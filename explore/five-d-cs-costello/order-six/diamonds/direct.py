"""Original 418 metric on the holomorphic kernel, with quadratic roots left formal."""

from pathlib import Path
from runpy import run_path
import json
from flint import fmpq as Q, fmpq_mat as Matrix

ROOT = Path(__file__).resolve().parents[4]
audit = run_path(str(ROOT / "notes/reviews/2026-12-13-single-arm.py"))
check, density, orientation = (audit[name] for name in ("check", "density", "orientation"))
EDGES, B, _, TREES = orientation(418)
P = ((1, 0), (0, 1), (1, 1), (-2, -2))
POINT = (2, 9, 3, 14, 9, 4, 2, 13, 11, 11, 2, 6, 5, 11, 11, 8, 6, 1, 14)


def cross(x, y):
    return x[0] * y[1] - x[1] * y[0]


def unit(n, i):
    return Matrix([[int(j == i) for j in range(n)]])


def metric(C, t):
    return Matrix([[x * y for x, y in zip(row, t)] for row in C.tolist()]) * C.transpose()


def pencil(t, p):
    d, l, r, s, v, Y = [unit(6, i) for i in range(6)]
    currents = (
        -l,
        d,
        l - d,
        l - d,
        l - d,
        Y - r,
        l - Y + r,
        -l,
        Y,
        -r,
        -Y,
        l + r,
        s,
        s,
        s,
        -s - v,
        v,
        s + Y + v,
        -Y - v,
    )
    C = Matrix([x.tolist()[0] for x in currents]).transpose()
    basis = Matrix(B.transpose().tolist() + C.tolist()).det()
    check(C * B == Matrix(6, 13) and abs(basis) == TREES, "Cycle basis")
    W = Matrix([[x / Q(y) for x in row] for row, y in zip(B.tolist(), t)])
    flow = W * (B.transpose() * W).inv() * Matrix([[0, 0]] * 10 + [list(x) for x in p[:3]])
    y = flow.tolist()
    H = Matrix([[x * flow[j, k] for j, x in enumerate(row)] for k in range(2) for row in C.tolist()])
    path = (2, 3, 4)
    left = (9, 11, 5, 6)
    right = (16, 15, 18, 17)
    slots = [(1,), path, (13,), left, left[2:], right, right[2:]]
    chart = Matrix(H.tolist() + [[int(i in choice) for i in range(19)] for choice in slots])
    directions = [metric(C, row) for row in chart.inv().transpose().tolist()[12:]]
    terminal = [sum(a) for a in zip(*p[:2])]
    delta = cross(p[0], p[1])
    epsilon = cross(p[2], p[3])
    beta = cross(y[8], terminal)
    alpha = cross(y[0], terminal) * (-1)
    other = cross(y[12], terminal) * (-1)
    k = cross(y[1], terminal) / alpha
    check(beta * alpha * other * (1 - k) * delta * epsilon, "Nonzero divisors")
    check(abs(chart.det()) == abs(alpha**2 * other**2 * beta * delta), "Restricted coordinates")

    def square(a):
        return a.transpose() * a

    check(directions[1] == square(d - l), "Central first direction")
    check((1 - k) * directions[0] + k * directions[1] == square(d - k * l), "Central second direction")
    check((-other / epsilon) * directions[2] == square(s), "Opposite chain")
    negative = lambda row: [-x for x in row]
    determinants = []
    for j, (a, b, pair, through, central, u, sgn) in enumerate(
        (
            (negative(y[0]), negative(y[9]), terminal, y[8], l, r, 1),
            (y[12], y[16], negative(terminal), negative(y[8]), s, v, -1),
        )
    ):
        # Eliminate z^2 in the rank-one assertion using beta*z^2+c1*z+c0=0.
        c1 = -cross(b, pair) - cross(a, through)
        c0 = cross(a, b)
        disc = c1**2 - 4 * beta * c0
        A = cross(a, pair)
        check(disc and A == (alpha if not j else other), "Quadratic roots")
        m = u - (cross(b, pair) / A) * central
        n = (beta / A) * central - sgn * Y
        check(
            directions[3 + 2 * j] == square(m) - (c0 / beta) * square(n), "Constant pencil coefficient"
        )
        check(
            directions[4 + 2 * j] == m.transpose() * n + n.transpose() * m - (c1 / beta) * square(n),
            "Linear pencil coefficient",
        )
        determinants.append(str(disc))
    return dict(
        cycle_determinant=int(basis),
        chart_determinant=str(chart.det()),
        alpha=list(map(str, (alpha, other))),
        beta=str(beta),
        k=str(k),
        discriminants=determinants,
        U=str(metric(C, t).det()),
    )


def test(t, p, omit):
    value, U = density(418, t, p, omit)
    product = t[1] * t[3] * t[13] * (t[5] * t[11] - t[6] * t[9]) * (t[15] * t[18] - t[16] * t[17])
    delta = cross(p[0], p[1]) * cross(p[2], p[3])
    check(value * 8 * U**5 == 15 * delta**3 * product**2, "Original time density")
    return dict(facet=omit, density=str(value), U=str(U), source_factor=delta**3, time_product=product)


def verify():
    p = [P[i] for i in (0, 2, 1, 3)]
    result = pencil(POINT, p)
    frames = (p, [(3, 1), (-1, 2), (-2, -4), (0, 1)], [(1, 2), (-2, 1), (1, 1), (0, -4)])
    checks = [test(POINT[i:] + POINT[:i], v, 7 * i) for i, v in enumerate(frames)]
    check(checks[0]["U"] == result["U"] and all(Q(c["density"]) for c in checks), "Calibration")
    checks.append(test((1,) * 19, p, 18))
    checks.append(test(POINT, P, 16))
    return dict(point=list(POINT), frame=p, pencil=result, checks=checks)


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
