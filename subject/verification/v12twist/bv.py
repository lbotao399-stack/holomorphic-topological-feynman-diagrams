"""Canonical supercommutative polynomial and jet calculation. No project imports."""

from collections import defaultdict
from itertools import product

from sympy import I, Integer, Rational, expand, sqrt

rt = sqrt(2)
half = Rational(1, 2)
odd = {
    "t",
    "u",
    "p",
    "q",
    "l",
    "h",
    "F*",
    "r*",
    "x*",
    "y*",
    "P",
    "L",
    "h1",
    "h2",
    "cv",
    "cw",
    "Bv",
    "Bw",
}


def parity(variable):
    return int(variable[0] in odd)


def collect(items):
    out = defaultdict(int)
    for word, coefficient in items:
        inversions = 0
        for i, x in enumerate(word):
            if parity(x):
                if x in word[:i]:
                    break
                inversions += sum(parity(y) for y in word[:i] if y > x)
        else:
            out[tuple(sorted(word))] += (-1) ** inversions * coefficient
    return {w: expand(c) for w, c in out.items() if expand(c) != 0}


def var(name, derivatives=""):
    return {((name, derivatives),): Integer(1)}


def add(*polys):
    return collect(item for p in polys for item in p.items())


def mul(*factors):
    answer = {(): Integer(1)}
    for p in factors:
        if not isinstance(p, dict):
            p = {(): p}
        answer = collect(
            (w + z, c * d) for w, c in answer.items() for z, d in p.items()
        )
    return answer


def partial(poly, variable, right=False):
    def terms():
        for word, c in poly.items():
            for i, x in enumerate(word):
                if x == variable:
                    passed = word[i + 1 :] if right else word[:i]
                    sign = (-1) ** (parity(x) * sum(map(parity, passed)))
                    yield word[:i] + word[i + 1 :], sign * c

    return collect(terms())


def spacetime(poly, direction):
    def terms():
        for word, c in poly.items():
            for i, (name, jets) in enumerate(word):
                if name not in ("t", "u"):
                    jet = "".join(sorted(jets + direction))
                    yield word[:i] + ((name, jet),) + word[i + 1 :], c

    return collect(terms())


def euler(poly, name):
    derivatives = {jets for word in poly for x, jets in word if x == name}
    out = {}
    for jets in derivatives:
        term = partial(poly, (name, jets), right=True)
        for direction in jets:
            term = mul(-1, spacetime(term, direction))
        out = add(out, term)
    return out


def bracket(action, polynomial):
    terms = []
    for name in ["h", "x", "y", "l", "r", "p", "q", "F"]:
        for source, target, sign in ((name + "*", name, 1), (name, name + "*", -1)):
            derivatives = {
                jets for word in polynomial for x, jets in word if x == target
            }
            for jets in derivatives:
                image = euler(action, source)
                for direction in jets:
                    image = spacetime(image, direction)
                terms.append(mul(sign, image, partial(polynomial, (target, jets))))
    return add(*terms)


def degree(poly, k):
    return {w: c for w, c in poly.items() if sum(x in ("t", "u") for x, _ in w) == k}


def top(poly):
    return partial(partial(degree(poly, 2), ("t", "")), ("u", ""))


def integral(poly):
    return mul(-half, top(poly))  # A56: Omega t u = - d^4 x_E / 2.


def dbar(poly):
    return mul(-2, add(mul(t, spacetime(poly, "+")), mul(u, spacetime(poly, "-"))))


def fmt(poly):
    return "  ".join(
        f"{c} * " + " ".join(d + x for x, d in w) for w, c in sorted(poly.items())
    )


# A55. Compare the independent gauge coefficient in each shift, then test the
# field and antifield right derivatives of a v u^ddagger and the doublet homotopy.
a = []
for brst, shift, up in [(1, -half, 0), (-1, 1, 1), (I, -1 / rt, 0), (I, 1 / rt, 1)]:
    ratio = Integer(1) * brst / shift
    a.append(ratio)
    v, dual = ("l", "r*") if not up else ("F", "p*")
    trivial = mul(ratio, var(v), var(dual))
    assert euler(trivial, dual) == mul(ratio, var(v))
    assert mul(-1, euler(trivial, v)) == mul((-1) ** up * ratio, var(dual))
    for d in [ratio, (-1) ** up * ratio]:
        assert expand(d * (1 / d)) == 1
assert a == [-2, -1, -I * rt, I * rt]
print("A55 gauge coefficients / primed shifts =", a, "and both doublet signs agree")

# A57. t,u = bar_theta^+,bar_theta^-; x,y = V_{-+},V_{--};
# h,l = c_gh,lambda_-; r,p,q,F = bar_phi,bar_psi^+,bar_psi^-,bar_F.
# Starred variables are precisely the canonical duals in this order.
t, u, x, y, h, l, r, p, q, F = map(
    var, ["t", "u", "x", "y", "h", "l", "r", "p", "q", "F"]
)
xx, yy, hh, ll, rr, pp, qq, FF = map(
    var, ["x*", "y*", "h*", "l*", "r*", "p*", "q*", "F*"]
)
lower = [mul(-1, u), t]


def upper(low):
    return [low[1], mul(-1, low[0])]


def pairing(low, up):
    return add(*(mul(z, v) for z, v in zip(low, up)))


theta2 = pairing(lower, [t, u])
assert theta2 == mul(2, t, u)
c = add(h, mul(-2, pairing(lower, upper([x, y]))), mul(2 * I, theta2, l))
b = add(mul(-I * half, ll), pairing(lower, [xx, yy]), mul(theta2, hh))
gamma = add(r, mul(-rt, pairing(lower, [p, q])), mul(theta2, F))
beta = add(FF, mul(rt, pairing(lower, upper([pp, qq]))), mul(theta2, rr))
S = integral(add(mul(b, dbar(c)), mul(dbar(gamma), beta)))
print("A57 canonical free density, variables as in bv.py")
print(fmt(S))
assert bracket(S, spacetime(x, "-")) == spacetime(spacetime(h, "+"), "-") != {}
for name, field in zip(("c", "b", "gamma", "beta"), (c, b, gamma, beta)):
    result = bracket(S, field)
    expected = dbar(field)
    assert degree(result, 0) == {}
    assert degree(expected, 1) and degree(expected, 2)
    assert degree(result, 1) == degree(expected, 1)
    assert degree(result, 2) == mul(-1, degree(expected, 2))
    assert not dbar(expected)
    assert not bracket(S, result)  # variation commutes with every spacetime jet
    print("A57", name, "degree 1/2 ratios to dbar = +1, -1")
for antifield, field, component, monomial in [
    ("h*", h, b, mul(var("h1"), var("h2"))),
    ("r*", r, beta, mul(h, r)),
]:
    test = integral(mul(monomial, component))
    assert euler(test, antifield) == mul(-1, monomial)
    assert bracket(test, field) == mul(-1, monomial)
print("A57 gauge monomials with c_gh* and bar_phi* give minus their input coefficients")

# A58. The only two terms of B-12 involving these fields.
P, f = var("P"), var("f")
generator = add(mul(-I / rt, F, P), mul(I * half, f, l))
assert partial(generator, ("F", "")) == mul(-I / rt, P)
assert mul(-I * half, partial(generator, ("l", ""))) == mul(half**2, f)
print("A58 canonical translations =", -I / rt, half**2)
for field, want in zip(
    (c, gamma, beta, b), (I / 4, Rational(1, 8), Rational(1, 8), Rational(1, 8))
):
    assert list(mul(Rational(1, 16), top(field)).values()) == [want]
assert [k / Integer(4) for k in [-2, -rt, rt, 1]] == [
    -half,
    -1 / (2 * rt),
    1 / (2 * rt),
    half**2,
]
print(
    "A59 degree one = (-1/2,-sqrt(2)/4,+sqrt(2)/4,1/4), degree two = (i/4,1/8,1/8,1/8)"
)

# A67. Apply the two labelled left derivatives of A-20 rightmost first.
for i, j in product("cbGB", repeat=2):
    observable = mul(var(i + "v"), var(j + "w"))
    result = add(
        *(
            mul(sign, partial(partial(observable, (y + "w", "")), (x + "v", "")))
            for x, y, sign in [
                ("b", "c", 1),
                ("c", "b", 1),
                ("B", "G", -1),
                ("G", "B", -1),
            ]
        )
    )
    expected = {"cb": 1, "bc": 1, "GB": -1, "BG": -1}.get(i + j, 0)
    assert result == mul(expected)
print("A67 16 ordered pairs: cb=bc=+1, gamma beta=beta gamma=-1, all others zero")
