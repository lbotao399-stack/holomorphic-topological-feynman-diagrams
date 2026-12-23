"""Check the two raw binary variations and the determinant as polynomial identities."""

from sympy import Symbol, diff, expand, symbols

z, y, t, R = symbols("z y t R")
Z = z*y + t**3
l = Symbol("l", integer=True, positive=True)
fall = l*(l-1)*(l-2)
rows = []
for G, W, n in ((z**2*R, -3*z*y*t - 11*t**4/4, l), (z**3, -3*z*t, l+1)):
    assert expand(diff(G.subs(R, Z), z) + z*diff(W, t) - 3*t**2*diff(W, y)) == 0
    assert diff(G, R, 2) == diff(W, y, 3) == 0
    K = y**n
    raw = diff(diff(G, R).subs(R, Z)*K, z) + diff(K, y)*diff(W, t)
    first = 2*diff(K, y, 3)*diff(W, t, 3)
    A = expand(raw.expand().coeff(z)/y**l)
    B = expand(raw.subs(z, 0)*y/y**l/t**3)
    C = expand(first*y**3/y**l/t)
    rows.append((-3*l*A-B, -12*fall*A-C))
(a, b), (c, d) = rows
assert expand(a - l*(9*l+5)) == expand(c - 9*l*(l+1)) == 0
assert expand(b - 36*fall*(l+3)) == expand(d - 36*fall*(l+1)) == 0
assert expand(a*d-b*c+792*l**2*(l-1)*(l-2)*(l+1)) == 0
print("l=5", [[int(x.subs(l, 5)) for x in row] for row in rows])
print("determinant", (a*d-b*c).subs(l, 5))
