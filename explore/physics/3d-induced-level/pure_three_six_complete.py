"""Full double curl through order six on the A0 c3 string."""

import json
from pathlib import Path
import importlib.util


def load(name):
    spec = importlib.util.spec_from_file_location(
        name,
        Path(__file__).resolve().parents[3]
        / "notes"
        / "reviews"
        / ("2026-12-13-pure-three-" + name + ".py"),
    )
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


P = load("rank")
from special_fourth import fourth


from math import comb, factorial


def polecurl(w, h, op):
    """Apply the indicated raw fan on all B letters, then alternate both marked curls."""
    if any(v[0] == "c" for v in w):
        return {}
    r = h - 1 - sum(v[0] == "B" for v in w)
    scalar = tuple(v for v in w if v[0].startswith("p"))
    odd = tuple(v for v in w if not v[0].startswith("p"))
    m = (P.B(),) * r + odd
    out = {}
    for v, c in op(m).items():
        if any(k[0] == "c" for k in v):
            continue
        factor = P.Q(factorial(v.count(P.B())), factorial(r))
        marks = [(int(t[1]), j) for t, _, j in v if t[0] == "s"]
        pos = tuple(s for s in v if s[0] == "B" and s[2])
        sl = scalar + tuple(k for k in v if k[0][0] == "p")
        extra = [x - 1 for x in P.poles(sl + tuple(P.Y(i, j) for i, j in marks))]
        for (u, d), (l, e), sign in [(*marks, 1), (*marks[::-1], -1)]:
            weight = sign * factor * (2 * u - 1) * (2 * l - 1)
            for i in range(d + 1):
                for j in range(e + 1):
                    a = list(extra)
                    ss = list(sl)
                    if i:
                        ss.append(P.X(1 - u, i))
                    else:
                        a[1 - u] -= 1
                    if j:
                        ss.append(P.X(1 - l, j))
                    else:
                        a[1 - l] -= 1
                    if min(a) < 0:
                        continue
                    key = (2, d - i, e - j, tuple(a), pos, tuple(sorted(ss)))
                    # multiply all double-curl constraints by b^2
                    P.add(
                        out,
                        key,
                        weight * c * P.t ** (2 - u - l) * comb(d, i) * comb(e, j),
                    )
    return out


def test():
    # Use actual count ten, so the first and second corrections have counts eight and six.
    A, D, T = P.matrices(7, 8)
    w = (P.G(3), P.X(0, 1), P.X(1, 1))
    v = {(1, k): c for k, c in P.act(w, 10, True).items()}
    for mult, s in [(0, 2), (1, -1)]:
        for out, c in fourth(
            tuple(sorted((P.B(),) * 10 + (P.X(0), P.X(1)) * mult + w))
        ).items():
            u = tuple(x for x in out if not (x[0] in ("B", "p0", "p1") and x[2] == 0))
            if min(P.poles(u)) > 0:
                P.add(
                    v,
                    (0, u),
                    c * P.Q(s * P.factorial(out.count(P.B())), P.factorial(10)),
                )
    data = []
    V = [x | polecurl(w, 6, P.q2) for w, x in zip(P.basis(9, True), A)] + [
        d | t | polecurl(w, 8, fourth) for w, d, t in zip(P.basis(7, False), D, T)
    ]
    for q in [P.Q(2), P.Q(1, 2), P.Q(-2), P.Q(-1, 2), P.Q(3)]:
        left = P.rank(V, q)[0]
        right = P.rank(V + [v], q)[0]
        assert (left, right) == (
            (398, 399) if q in (P.Q(-2), P.Q(-1, 2)) else (399, 400)
        )
        data.append(dict(b=str(q), before=left, after=right))
    return dict(Y=len(D), Z=len(A), tests=data)


if __name__ == "__main__":
    print(json.dumps(test(), indent=1))
