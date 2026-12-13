"""Tree and box with two transverse closed inputs and two gauge inputs."""

from itertools import permutations
from math import factorial, prod

from sympy import Matrix, Poly, expand, symbols


def sign(word):
    return (-1)**sum(i > j for t, i in enumerate(word) for j in word[t+1:])


def expect(polynomial, fractions):
    """Integrate a homogeneous quadratic against the uniform four-edge simplex."""
    terms = Poly(polynomial, *fractions).terms()
    assert all(sum(exponents) == 2 for exponents, _ in terms)
    return sum(c * prod(factorial(i) for i in powers) / 20 for powers, c in terms)


def run():
    a, b, c, d = symbols('a b c d')
    # k,p,q form the reference covector basis. l is the balancing covector.
    k, p, q = [Matrix.eye(3).col(j) for j in range(3)]
    l = -k-p-q
    u, v = Matrix([0, a, b]), Matrix([-c-d, c, d])
    assert not u.dot(k) and not v.dot(l)
    H, B, T, rho, N, index = symbols('H B T rho N C_A')
    tree = 0
    for i, j in permutations((2, 3)):
        r, s = (p, q) if i == 2 else (q, p)
        tree += sign([0, i, 4, 1, j, 5])*H**2*u.dot(-k-2*r)*v.dot(-l-2*s)
    flow = k+l
    end = (q-p).cross(flow)
    sphere = sign([0, 1, 4, 5, 2, 3])*rho*B*H*u.cross(v).dot(end)
    corrected = sign([0, 1, 4, 5, 2, 3])*rho*T*H*u.dot(l)*v.dot(-flow)*k.dot(end)
    assert expand(tree + sphere - 2*H*(rho*B-2*H)*(a*d-b*c)) == 0
    assert expand(corrected + 2*rho*T*H*(a+b)*(c+d)) == 0
    print("ordinary and corrected trees", expand(tree), expand(sphere), expand(corrected))
    x = symbols('x:4')
    weights = []
    for order in permutations(range(4)):
        momenta = [(k, l, p, q)[i] for i in order]
        external = [slot for i, t in enumerate(order) for slot in
                    (t, 5+2*((i-1) % 4), 4+2*i)]
        determinant = Matrix.hstack(*momenta[:3]).det()
        assert sign(external)*(-determinant) == 1
        # Flow before the first site from the cycle law. Homogenize all differences.
        partial = []
        total = Matrix.zeros(3, 1)
        for r in momenta:
            total += r
            partial.append(total)
        assert total.is_zero_matrix
        before = -sum((f*t for f, t in zip(x, partial)), Matrix.zeros(3, 1))
        disks = []
        for i, t in enumerate(order):
            if t < 2:
                incoming = before + sum(x)*partial[i-1]
                outgoing = before + sum(x)*partial[i]
                disks.append((u, v)[t].dot(-outgoing-incoming))
        weight = expect(prod(disks), x)
        weights.append(weight)
        if order[0] == 0:
            print(order, expand(5*weight))
    box = N*index*H**2*sum(weights)/(8*6)
    assert expand(box + N*index*H**2*(a+b)*(c+d)/6) == 0
    assert expand(tree+sphere.subs(B, 2*H/rho)) == 0
    assert expand(box+corrected.subs(T, -N*H*index/(12*rho))) == 0
    print("both mixed identities verified")


if __name__ == "__main__":
    run()
