"""Two marked slots with all fan and cycle terms before taking curls."""

from pathlib import Path
from math import factorial, comb
import sys, json
import sympy as s

sys.path.insert(
    0,
    str(
        Path(__file__).resolve().parents[2] / "explore" / "physics" / "3d-induced-level"
    ),
)
from derivatives import X, Y, B, q2
from special_fourth import fourth

b, l, r, m, n, d, e, x, y, z, u, t = s.symbols("b l r m n d e x y z u t")
jet = ((l, m, d), (r, n, e))
poles = x, y
charge = (s.Integer(1), b)


def action(i, a):
    source = tuple(sorted((B(),) * (a - 1) + (Y(i, 1),)))
    k = charge[1 - i] ** 2 / 6
    terms = [
        (fourth, source, 1, s.Integer(1)),
        (q2, tuple(sorted((B(),) * (a - 4) + (Y(i, 1), B(2)))), 1, -k),
    ]
    for j in range(2):
        terms.append(
            (q2, tuple(sorted((B(),) * (a - 3) + (Y(i, 1),))), poles[j] * jet[j][1], k)
        )
    result = 0
    for op, word, p, c in terms:
        for out, f in op(word).items():
            if any(label == "c" for label, _, _ in out):
                continue
            coeff = sum(s.Rational(str(a)) * b**i for i, a in enumerate(f.coeffs()))
            coeff *= s.Rational(factorial(out.count(B())), factorial(word.count(B())))
            marks = []
            for label, _, j in out:
                if label[0] == "p":
                    coeff *= jet[int(label[1])][j - 1]
                elif label[0] == "s":
                    marks.append((int(label[1]), j))
                elif j:
                    assert label == "B" and j == 2
                    coeff *= t

            def mark(g, pair, slot):
                a, h = pair
                diff = s.diff(g, poles[1 - a]) * slot**h
                diff += sum(
                    comb(h, j) * jet[1 - a][j - 1] * slot ** (h - j) * g
                    for j in range(1, h + 1)
                )
                return (2 * a - 1) * diff / charge[a]

            assert len(marks) == 2
            term = mark(mark(p, marks[0], z), marks[1], u)
            result += coeff * c * (term - term.xreplace({z: u, u: z}))
    result = s.expand(result)
    assert not (result.free_symbols & {t, x, y, d, e})
    return result


def verify():
    A, E = s.symbols("A E")
    full = 0
    for i, F in enumerate((A, E)):
        L = action(i, 8)
        assert L == action(i, 9)
        full += F * L
    L = s.expand(full).coeff(z, 1)
    M = s.expand(full).coeff(z, 2)
    assert s.expand(full - (z - u) * (L + (z + u) * M)) == 0
    C = -r * A + l * E / b
    assert (
        s.expand((L - (b * b - 1) * (4 * b * b - 1) * m * r * C / 90).subs(l, 0)) == 0
    )
    assert s.expand((L + (b * b - 1) * (b * b - 4) * n * l * C / 90).subs(r, 0)) == 0
    assert s.expand(M + l * r * (b * b - 1) * (A * b**3 * r - E * l) / (10 * b)) == 0
    return dict(
        linear=str(s.factor(L)),
        quadratic=str(s.factor(M)),
        residues=[str(s.factor(L.subs(q, 0))) for q in (l, r)],
    )


def gauge():
    X1, X2, Y1, Y2 = s.symbols("X1 X2 Y1 Y2")
    p = X1 * X2
    q = Y1 * Y2
    w = Y1 + Y2
    h = [X1**j + X2**j + b * (Y1**j + Y2**j) for j in range(1, 13)]
    R = s.groebner(h[:2], X1, X2, Y1, Y2, domain=s.QQ.frac_field(b))
    T = s.groebner(h[:3] + [p * q], X1, X2, Y1, Y2, domain=s.QQ.frac_field(b))
    assert R.reduce(h[3] + (b - 1) * w * h[2] + 2 * (b + 1) * p * q)[1] == 0
    assert R.reduce(2 * p - b * (b + 1) * w * w + 2 * b * q)[1] == 0
    assert T.reduce(6 * p * w - b * (2 * b + 1) * w**3)[1] == 0
    assert T.reduce(6 * q * w - (b + 2) * w**3)[1] == 0
    assert T.reduce(w**3)[1] != 0
    assert all(T.reduce(hj)[1] == 0 for hj in h[3:])
    return dict(quartic_relation=True, indices=list(range(4, 13)))


import importlib.util


def extra_columns():
    spec = importlib.util.spec_from_file_location(
        "pole", Path(__file__).with_name("2026-12-13-pure-three-rank.py")
    )
    pole = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pole)

    def vector(w, h):
        two = {(1, key): v for key, v in pole.act(w, h, True).items()}
        # At both simple poles, linear continuation needs only (0,0) and (1,1).
        for multiplicity, c in [(0, 2), (1, -1)]:
            source = tuple(sorted((B(),) * h + w + (X(0), X(1)) * multiplicity))
            for v, f in fourth(source).items():
                key = tuple(
                    x for x in v if not (x[0] in ("B", "p0", "p1") and not x[2])
                )
                if min(pole.poles(key)) <= 0:
                    continue
                adjust = pole.Q(c * factorial(v.count(B())), factorial(h))
                pole.add(two, (0, key), adjust * f)
        return two

    def ghosts(n, h):
        g = vector((pole.G(n - 2), X(0, 1), X(1, 1)), h)
        if n == 5:
            return [g]
        p = vector((pole.G(n - 3), X(0, 2), X(1, 1)), h)
        q = vector((pole.G(n - 3), X(0, 1), X(1, 2)), h)
        col = {k: v * pole.t for k, v in p.items()}
        for k, v in q.items():
            pole.add(col, k, -v)
        return [g, col]

    out = []
    for n in [5, 6]:
        extra = ghosts(n, 8)
        assert extra == ghosts(n, 9)
        A, D, T = pole.matrices(n + 2, 6)
        joined = A + [d | t for d, t in zip(D, T)] + extra
        for b in (None, pole.Q(2), pole.Q(1, 2), pole.Q(-2), pole.Q(-1, 2)):
            rank, fac = pole.rank(joined, b)
            base = 394 if n == 5 else (618 if b in (pole.Q(-2), pole.Q(-1, 2)) else 619)
            assert rank - base == (0 if n == 5 else 2), (n, b, rank, base)
            out.append(
                dict(
                    n=n,
                    b=str(b) if b is not None else "real nonresonant",
                    rank=rank,
                    gain=rank - base,
                    factors=fac,
                )
            )
    return out


if __name__ == "__main__":
    print(
        json.dumps(
            dict(fourth=verify(), gauge=gauge(), ghosts=extra_columns()), indent=1
        )
    )
