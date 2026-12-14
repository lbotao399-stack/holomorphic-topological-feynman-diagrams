"""Odd Taylor path integrations, checked as identities in five independent variables."""

from itertools import combinations, product
import json
import sympy as S

P, R, h, u, w = S.symbols("P R h u w")
d = u + w
C = 1 - u * w
J = P + R + d
D = 1 + (P + u) ** 2
x, y, v = P / J, R / J, d / J
t, s, z = d * (u * h - P) / J**2, d * (w * h - R) / J**2, (C * h - P * R) / J**2
W = s + t + v
Z = W - v**2
G = Z * (t + x + z) - (t**2 + 2 * v * t * x + W * x**2)
Y = W * (t + x + z) - t**2
S1 = (t + z + x) - x**2
T = (s + z + x + v) - (x + v) ** 2


def identities():
    for a, b in zip(
        (
            x + y + v,
            G,
            Y,
            S1,
            T,
            Z,
            d * u * h / J**2,
            d * w * h / J**2,
            C * h / J**2,
            W,
        ),
        (
            1,
            h**2 * d**2 / J**4,
            h * d**2 * (D + h) / J**4,
            h * (1 + u**2) / J**2,
            h * (1 + w**2) / J**2,
            h * d**2 / J**2,
            t + v * x,
            s + v * y,
            z + x * y,
            d**2 * (1 + h) / J**2,
        ),
    ):
        assert S.factor(a - b) == 0
    # H,L,M evaluated holding x,y (therefore v) fixed.
    a = S.Matrix([u * h / d, w * h / d, C * h / d**2]).jacobian([h, u, w]).det()
    b = S.Matrix([x, y]).jacobian([P, R]).det()
    assert S.factor(a * v**6 * b - 2 * h**2 * d**3 / J**9) == 0
    assert S.factor((z + x * y) * J**2 / (d * h) - C / d) == 0
    assert S.factor(C / d - (1 - u * w) / (u + w)) == 0
    # Lower endpoints, including each branch on the first line.
    for p, r, a, b in product(range(1, 6), repeat=4):
        U = S.Rational(a, 5)
        V = S.Rational(b, 5)
        if U * V == 1:
            continue
        cp = 1 - U * V
        if p * V < cp:
            lo = p / U if r * U < V * p else r / V
        else:
            lo = p / U if r * U < cp else p * r / cp
        assert lo == max(p / U, r / V, p * r / cp)


def factors(f):
    n, a = S.fraction(S.cancel(f))
    for q in (n, a):
        if not q:
            continue
        unit, fac = S.factor_list(q, extension=S.I)
        assert unit in (1, -1, S.I, -S.I, 2, -2, 2 * S.I, -2 * S.I), unit
        for l, _ in fac:
            yield l


def record(coefs, letters, k):
    marks = list(letters)
    polys = {
        f
        for c in list(coefs) + [i - j for i, j in combinations(marks, 2)]
        for f in factors(c)
    }
    assert all(S.degree(f, k) <= 1 for f in polys)
    new = {S.cancel(-f.subs(k, 0) / f.diff(k)) for f in polys if f.has(k)}
    next_coefs = [a for f in polys for a in ([f.diff(k)] if f.has(k) else [f])]
    return new, next_coefs


def check(extra):
    B = S.Symbol("B")
    # Upper and lower intervals split separately to avoid every
    # artificial cross-difference between mutually exclusive letters.
    starts = [d, J, u, w, C, S.I + u, S.I - u, S.I + w, S.I - w, P, R]
    initials = []
    for branch in (0, 1):
        boundary = w * P / u if not branch else C / u
        high = R / w if not branch else P * R / C
        # First integrate h at the displayed lower endpoint and infinity.
        for low in (P / u, high):
            hletters, hcoeff = record(starts, [0, -D, low] + ([-1] if extra else []), h)
            assert hletters == set()
            rletters, rcoeff = record(hcoeff, [0, boundary], R)
            rnew, rest = record(rcoeff, rletters | {0, boundary}, R)
            assert not rnew
            if extra:
                rest = [z.subs(u, w + B - 1 / B) for z in rest]
                endpoint = (C / w).subs(u, w + B - 1 / B)
            else:
                endpoint = C / w
            pletters, pc = record(rest, [0, endpoint], P)
            pnew, reduced = record(pc, pletters | {0, endpoint}, P)
            assert not pnew
            if extra:
                wend = {0, 1 / B, 1 / B - B}
                wletters, wc = record(reduced, wend, w)
                wnew, left = record(wc, wletters | wend, w)
                assert not wnew
                for g in left:
                    for f in factors(g):
                        assert S.rem(B * (B**12 - 1), f, B) == 0
                initials.append(
                    [
                        rletters | {0, boundary},
                        pletters | {0, endpoint},
                        wletters | wend,
                    ]
                )
            else:
                uletters, uc = record(reduced, [0, 1 / w], u)
                unew, left = record(uc, uletters | {0, 1 / w}, u)
                assert not unew
                wletters, _ = record(left, [0], w)
                initials.append(
                    [
                        rletters | {0, boundary},
                        pletters | {0, endpoint},
                        uletters | {0, 1 / w},
                        wletters | {0},
                    ]
                )
    alphabet = [{S.cancel(c) for c in set().union(*z)} for z in zip(*initials)]
    ps = {S.S(0), -u, -u - 1 / u, 1 / w - u, -u + S.I, -u - S.I, -u - w}
    if extra:
        ps = {S.cancel(t.subs(u, w + B - 1 / B)) for t in ps} | {1 / B - w, -B - w}
        ws = {
            0,
            1 / B,
            1 / B - B,
            (1 / B - B) / 2,
            -B,
            S.I,
            -S.I,
            1 / B - B + S.I,
            1 / B - B - S.I,
        }
        assert {S.cancel(t) for t in ws} == alphabet[2], alphabet[2]
    else:
        assert alphabet[2] == {0, S.I, -S.I, -w, 1 / w}
        assert alphabet[3] == {0, S.I, -S.I}
    assert alphabet[1] == {S.cancel(t) for t in ps}, alphabet[1]
    return {
        str(k): sorted(map(str, z))
        for k, z in zip((R, P, w) if extra else (R, P, u, w), alphabet)
    }


if __name__ == "__main__":
    identities()
    print(json.dumps(dict(ordinary=check(False), extra=check(True)), indent=2))
