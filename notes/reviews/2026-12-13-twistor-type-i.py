"""Independent checks on the regular twistor cubic and the mixed contact.

Use formal adjoints in z on a fixed physical chart. No descent or contact
code is imported. Only SymPy and the Python standard library are needed.
"""
from itertools import permutations, product
from fractions import Fraction
from sympy import Matrix, symbols, Poly, diff, expand, eye, zeros, simplify

a, b, c, z, C, D, A = symbols("a b c z C D A")
e = Matrix([a, b, c])
k, l, p = eye(3).columnspace()
T = k + l


def det(x, y, w):
    return x.dot(y.cross(w))


def adjoint_box():
    # Matrix entry (i,j) is the coefficient of u_i v_j, in units of N H^2 C_A.
    waves = (k, l, p, -T - p)
    total = zeros(3)
    for order in permutations(range(4)):
        partial = zeros(3, 1)
        corners = []
        for i in order:
            partial += waves[i]
            corners.append(partial)
        legs = []
        for label in range(2):
            j = order.index(label)
            legs.append(Matrix.hstack(*(2*x - corners[j-1] - corners[j] for x in corners)))
        total += legs[0]*(eye(4)+Matrix.ones(4))*legs[1].T/20
    total /= 8*6
    assert total == -l*k.T/6
    return total


def box(u, v):
    # The four vertices carry z^2, z^2, z, z. The last one is undifferentiated.
    # Derivatives from det and from the two current factors act by the product rule.
    d1 = k*z**2 + 2*z*e
    d2 = l*z**2 + 2*z*e
    d3 = p*z + e
    # d_i d_j of the vector vertex coefficient, contracted at j with the other vector
    h1 = k*d1.dot(v) + (2*z*k.dot(v) + 2*e.dot(v))*e
    h2 = l*d2.dot(u) + (2*z*l.dot(u) + 2*e.dot(u))*e
    return -z*det(h1, h2, d3)/2


def sphere_current(u, v, d):
    # Gradients for the third vector letter. Every derivative of the third
    # vector moves to the two remaining waves and the coefficient z^(4-d).
    vectors = (u, v, None)
    momenta = (k, l, -T)
    covector = zeros(3, 1)
    for cycle, sign in (((1,2,0),1), ((2,0,1),-1)):
        for mask in product((0,1), repeat=3):
            if sum(mask) != d:
                continue
            factor = sign*z**(4-d)/2
            for j in range(2):
                if mask[j]:
                    factor *= vectors[j].dot(e)
                elif cycle[j] == 2:
                    factor = -vectors[j].dot(T*factor+e*diff(factor,z))
                else:
                    factor *= vectors[j].dot(momenta[cycle[j]])
            covector += factor*(e if mask[2] else momenta[cycle[2]])
    return T.cross(covector) + e.cross(covector.diff(z))


def sphere_tree(u, v, d):
    # Last gauge derivative in (q-p) integrated onto everything else.
    outgoing = z**2*sphere_current(u,v,d)
    return ((T+2*p).dot(outgoing) + e.dot(outgoing.diff(z)))/4


def corrected_disk_trees(u, v):
    # Closed edge, then the two open orientations. In every term take the
    # first functional derivative at the end carrying the gauge wave p.
    current = T.cross(z**2*u.cross(v)) + e.cross(2*z*u.cross(v))
    value = z**2*e.dot(current)*det(e,T,p)
    for first, second, i, j, sign in ((u,v,k,l,-1), (v,u,l,k,1)):
        ordinary = -first.dot(z**2*(i+2*p) + 2*z*e)
        corrected = z**2*first.dot(e)*det(e,i,p)
        # The q derivative of the correction gives no derivative of z,
        # because det(e,j,e)=0.
        left = z**2*second.dot(e)*det(e,j,-T-p)*ordinary
        right = z**2*second.dot((i+p)*corrected+e*diff(corrected,z))
        right += second.dot((T+p)*z**2*corrected + e*diff(z**2*corrected,z))
        value += sign*(left+right)/2
    return value


def mixed():
    rows = []
    for u, v in product((l,p), (k,p)):
        cols = [expand(x) for x in (box(u,v), *(sphere_tree(u,v,d) for d in range(3)),
                                    corrected_disk_trees(u,v))]
        assert cols[2]+3*cols[3] == 0
        assert expand(2*cols[0]+2*cols[1]-4*cols[3]+cols[4]) == 0
        out = Poly(expand(cols[0]+cols[1]+C*cols[2]+D*cols[3]+A*cols[4]), a,b,c,z)
        for powers, value in out.terms():
            assert sum(powers) == 6
            rows.append([value.coeff(t) for t in (C,D,A)] + [value.subs({C:0,D:0,A:0})])
    reduced, pivots = Matrix(rows).rref()
    assert pivots == (0,2)
    print("mixed system",len(rows),"nonzero coefficient rows, reduced augmented matrix",reduced[:2,:])


def change_of_chart():
    v1,v2 = symbols('v1 v2')
    J = Matrix([-1/z, v1/z, v2/z]).jacobian([z,v1,v2])
    assert J.det() == z**-4
    inv = J.inv()
    assert inv == Matrix([[z**2,0,0],[z*v1,z,0],[z*v2,0,z]])
    u = Matrix(symbols('u0:3'))
    M = Matrix(3,3,symbols('m0:9'))
    pushed = z**4*J*u
    actual = (pushed.jacobian([z,v1,v2]) + z**4*J*M)*inv
    expected = z**4*J*(M+(3*u*k.T-u.dot(k)*eye(3))/z)*inv
    assert simplify(actual-expected) == zeros(3)
    assert simplify(actual.trace()-z**4*M.trace()) == 0
    # z^(4-d) times the dth coefficient of the alternating triple of matrices
    # transforms by the affine substitution t -> 3-t in its generating function.
    transport = Matrix([[1,0,0],[3,-1,0],[9,-6,1]])
    assert transport**2 == eye(3)
    errors = transport*Matrix([1,C,D])-Matrix([1,C,D])
    assert errors.subs(C, Fraction(3,2)) == zeros(3,1)
    assert errors[1] == 3-2*C
    print("density transport", transport.tolist())


def trace_check():
    xs = symbols('x0:4')
    defining = sum(2*x**2 for x in xs)
    adjoint = sum((sx*x+sy*y)**4 for i,x in enumerate(xs) for y in xs[i+1:]
                  for sx,sy in product((-1,1),repeat=2))
    assert expand(adjoint - 3*defining**2) == 0
    probe = dict.fromkeys(xs,1)
    print("adjoint quartic, squared defining trace",adjoint.subs(probe),defining.subs(probe)**2)


if __name__ == '__main__':
    trace_check()
    change_of_chart()
    print("off-shell box matrix",adjoint_box().tolist())
    mixed()
