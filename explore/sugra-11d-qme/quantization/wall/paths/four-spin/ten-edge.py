"""Upper middle weight in the combined one-tail calculation at determinant ten."""

import sys
from collections import Counter
from functools import cache
from itertools import product
from pathlib import Path
from runpy import run_path

W = Path(sys.argv.pop()) if len(sys.argv) > 1 else Path(__file__).resolve().parent
sys.path.insert(0, str(W.parent / "twelve"))
import prepare  # noqa: E402, F401
import transport as tr  # noqa: E402

assert __debug__

tr.dual = lambda v: tuple(10 - x for x in v[::-1])
baseline = tr.rows()
TT = run_path(str(W / "tail.py"))
vector = run_path(str(W / "vector.py"))
K = vector["K"]()
cost = TT["cost"]
nU = TT["nU"]
M = TT["marks"]


@cache
def marks(b, start=0):
    if not b:
        return ((),)
    return tuple(
        (x,) + z
        for i, x in enumerate(M[start:], start)
        if cost(x) <= b
        for z in marks(b - cost(x), i)
    )


@cache
def targets(h, qc):
    return tr.targets(baseline, h, (2,) * (qc // 2))


@cache
def covers(h, qc, axes, w):
    return any(
        all(x <= y for x, y in zip(w, v)) and all(x >= y for x, y in zip(w, v[axes:]))
        for v in targets(h, qc)
    )


@cache
def covered(h, qc, axes, a, c, y, v, marks):
    N = 10 + h
    for r in range(max(0, y - 5), y // 2 + 1):
        for z in TT["transform"](
            a,
            tuple(sorted(x for x in (c, r, y - r) + marks if x)),
            (v,) if v else (),
            N,
        ):
            if covers(h, qc, axes, z):
                return True
    return False


def scan(h, cc):
    """The extra chain r resolves R1 -> R2. cc is total line degree minus one."""
    counts = Counter()
    axes = 2
    for f, k2, k3, r, j, j1, qc in product(
        range(4), range(2), range(2), range(2), range(4), range(4), (0, 2)
    ):
        if j1 > j:
            continue
        beta = 2 - h - f - qc - j - j1 + k2 - cc
        if beta < 0:
            continue
        assert beta <= 3
        for H in range(beta + 1):
            for c in range(6):
                for V in range(beta - H - (5 - c) + 1):
                    for ws in marks(beta - H - (5 - c) - V):
                        E = sum(x[0] - 1 for x in ws)
                        C = sum(x[2] for x in ws) + V
                        for y in range(11):
                            m2 = C + y + 17 + f - (j - j1) + k3 + r
                            if m2 % 2:
                                continue
                            m = m2 // 2
                            d = 14 - h - m - cc - j + k2 + k3 - E - qc + r
                            if d < 0:
                                continue
                            counts["counts"] += 1
                            G = 19 + f + j1 - k2 + r + H - 5 - 2 * c - d
                            L = y + sum(nU(x) for x in ws)
                            for z, rows, a, g in K[H, d]:
                                if not g[1] <= G <= g[0] + L or a[0] > 10 + h:
                                    continue
                                delta = 2 * G - sum(g) - L
                                if (
                                    k2 == 0 and delta > 0 or k2 == 1 and delta < 0
                                ) or abs(delta) < g[0] - g[1] - L:
                                    continue
                                counts["colour"] += 1
                                if covered(
                                    h, qc, axes, a, c, y, V, tuple(x[0] for x in ws)
                                ):
                                    raise AssertionError(
                                        (
                                            h,
                                            cc,
                                            f,
                                            m,
                                            k2,
                                            k3,
                                            r,
                                            j,
                                            j1,
                                            qc,
                                            H,
                                            c,
                                            V,
                                            ws,
                                            y,
                                            d,
                                            G,
                                            z,
                                            rows,
                                            a,
                                            g,
                                        )
                                    )

    print(h, cc + 1, len(targets(h, 0)), counts["counts"], counts["colour"], 0)


if __name__ == "__main__":
    print("vectors sheaf-degree passive-types counts colour survivors")
    for h in range(4):
        for degree in (1, 2):
            scan(h, degree - 1)
