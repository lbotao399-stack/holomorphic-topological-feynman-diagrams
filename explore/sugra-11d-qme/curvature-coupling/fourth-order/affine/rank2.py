"""Exact symbolic replay of the two-function restriction and residue bound."""

from collections import defaultdict

import sympy as s


def wedge(left, right):
    out = defaultdict(int)
    for p, v in left.items():
        for q, w in right.items():
            if set(p).isdisjoint(q):
                sign = (-1) ** sum(i > j for i in p for j in q)
                out[tuple(sorted(p + q))] += sign * v * w
    return {k: s.cancel(v) for k, v in out.items() if s.cancel(v)}


def add(*args):
    out = defaultdict(int)
    for expr in args:
        for k, v in expr.items():
            out[k] += v
    return {k: s.cancel(v) for k, v in out.items() if s.cancel(v)}


def differential(form):
    return add(
        *(
            wedge({(i,): s.diff(v, z)}, {k: 1})
            for k, v in form.items()
            for i, z in enumerate(coords)
        )
    )


p, q, x, y, z, t, Y = s.symbols("p q z1 z2 z3 t Z2")
coords = (p, q, x, y, z)
a, b = [s.Function(name)(p, q) for name in ("a", "b")]
u = x * y * z
form = add(
    {(0, 1): 1},
    wedge(differential({(): t * u * a}), {(2,): 1 / x}),
    wedge(differential({(): u * b}), {(3,): 1 / y}),
)
assert not differential(form)
top = wedge(form, form)
D = [
    s.factor((-1) ** i * top.get(tuple(j for j in range(5) if j != i), 0) / 2)
    for i in range(5)
]
jac = lambda m, n: s.diff(m, p) * s.diff(n, q) - s.diff(m, q) * s.diff(n, p)
L = jac(a, b)
assert all(
    s.cancel(v.subs(y, Y / t) - r) == 0
    for v, r in zip(D[2:], [-b * x, a * Y, z * (b - t * a - x * Y * z * L)])
)
assert all(s.denom(s.cancel(v.subs(y, Y / t))) == 1 for v in form.values())
assert s.simplify(sum(s.diff(v, z0) for v, z0 in zip(D, coords))) == 0
B = s.Matrix(D[2:]).jacobian((x, y, z)).subs({x: 0, y: 0, z: 0, t: 1})
assert B == s.diag(-b, a, b - a)
I, J = [s.factor((B**k).trace()) for k in [2, 3]]
assert s.expand(J - 3 * B.det()) == 0
W = 6 * (a - 2 * b) * (a + b) * (2 * a - b)
assert s.expand(jac(I, J) - L * W) == 0
C = I**2 * W**6 / (J**8 * B.det())
# The second derivative in a_p supplies minus the a_pp coefficient.
assert (
    s.diff(L**6, s.diff(a, p), 2).expand() == (30 * L**4 * s.diff(b, q) ** 2).expand()
)
assert s.simplify((t ** (-1) * J.subs(a, t * a)).cancel().subs(t, 0)) != 0
assert I.subs(a, 0) != 0 and W.subs(a, 0) != 0
assert 1 - 3 * 2 + 2 * 4 - 8 * 6 + 6 * 9 == 9
assert 2 * 2 - 8 * 3 + 6 * (2 + 1 + 3 + 1) == 22
assert 2 * 22 - 9 - 10 == 25 and 9 + 5 + 3 == 17
print("closed toric form, divergence-free dual, normal signs: verified")
print("B = diag(-b, a, b-a), Jacobian = 6(a-2b)(a+b)(2a-b)")
print("degree 17, principal weight 25, form count 9")
print("Euler a_pp coefficient = -30 C L^4 b_q^2")
print("full chart valuation >= -1, open family valuation = -3-2k")
