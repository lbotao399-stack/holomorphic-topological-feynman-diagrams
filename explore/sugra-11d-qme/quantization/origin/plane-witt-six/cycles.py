"""Select positive Witt cycles for the marked differential."""

import sys
from pathlib import Path
from runpy import run_path

base = run_path(str(Path(__file__).resolve().parent.parent / "plane-witt-mark.py"))
base["mark"].__globals__["slots"] = 3
base["action"].cache_clear()
g = base["base"]
A, insert, sub, p, poly = map(base.get, ["A", "insert", "sub", "p", "poly"])


def terms(q, D):
    return [
        (w, x)
        for k in range(D + 1)
        for w in g["words"](q, k)
        for x in poly(5, 1, D - k)
    ]


def echelon(rows):
    piv = {}
    relations = []
    for a, y in rows:
        v = {a: 1}
        while y:
            k = min(y)
            if k not in piv:
                u = pow(y[k], -1, p)
                piv[k] = (
                    {b: c * u % p for b, c in y.items()},
                    {b: c * u % p for b, c in v.items()},
                )
                break
            m, n = piv[k]
            f = -y[k]
            sub(y, m, f)
            sub(v, n, f)
        if not y:
            relations.append(v)
    return piv, relations


def boundary(a):
    w, x = a
    y = A({a: 1}, 1)
    for b, k in g["bracket"](w).items():
        insert(y, (b, x), k)
    return y


def choose(D):
    items = terms(1, D)
    items.sort(key=lambda a: (-a[0][0], -a[1][0]))
    piv, relations = echelon((i, boundary(i)) for i in items)
    print("D", D, "shape", len(items), len(piv), len(relations))
    col, _ = echelon((i, boundary(i)) for i in terms(2, D))
    out = []
    for x in sorted(relations, key=len):
        y = x.copy()
        while y:
            k = min(y)
            if k not in col:
                u = pow(y[k], -1, p)
                col[k] = ({b: c * u % p for b, c in y.items()}, {})
                out.append(x)
                break
            sub(y, col[k][0], -y[k])
    print("reps", list(map(len, out)))
    return out


def solve(D):
    items = terms(1, D)
    items.sort(key=lambda a: (-a[0][0], -a[1][0]))
    piv, _ = echelon((i, boundary(i)) for i in items)

    def inv(z):
        g = {}
        while z:
            k = min(z)
            m, n = piv[k]
            f = -z[k]
            sub(z, m, f)
            sub(g, n, f)
        return g

    return inv


def run():
    out = []
    cob = solve(19)
    for order in [1, 0]:
        for x in choose(20 - order):
            for c in [2, 4, 6, 8, 10] if order else [1, 3, 5, 7, 9]:
                # x2^order with u1 degree c
                h = {(w, y, order, c): d for (w, y), d in x.items()}
                if not order:
                    # W1 sends into x1*(1-2c) + x2*(1-2(32-c)).
                    # x1 u1^c u2^d = -d/(c+1) x2 u1^(c+1) u2^(d-1)
                    # x2 u1^0=0
                    z = {((), y): d for (w, y), d in x.items() if w == (1,)}
                    # For higher fields keep the term of order one from every tail divided difference.
                    cross = {}
                    for (w, y), d in x.items():
                        if w == (1,):
                            continue
                        for i in range(1, len(y)):
                            u, sg = base["ins"](y[i] + w[0] - 1, y[1:i] + y[i + 1 :])
                            if sg:
                                insert(
                                    cross, ((), (y[0],) + u), sg * (-1) ** (i - 1) * d
                                )
                    for (w, y), f in cob(cross).items():
                        if c:
                            insert(h, (w, y, 1, c), f)
                        if c < 32:
                            insert(
                                h, (w, y, 1, c + 1), -f * (32 - c) * pow(c + 1, -1, p)
                            )
                    correction = cob(z)
                    for (w, y), f in correction.items():
                        if c:
                            insert(h, (w, y, 1, c), f * (1 - 2 * (32 - c)))
                        if c < 32:
                            insert(
                                h,
                                (w, y, 1, c + 1),
                                -f * (1 - 2 * c) * (32 - c) * pow(c + 1, -1, p),
                            )
                out.append(h)
    with open(sys.argv[1], "w") as f:
        for h in out[:20] + out[25:31]:
            print(len(h), file=f)
            for (w, y, order, c), v in h.items():
                print(*w, *y, order, c, v, file=f)


if __name__ == "__main__":
    run()
