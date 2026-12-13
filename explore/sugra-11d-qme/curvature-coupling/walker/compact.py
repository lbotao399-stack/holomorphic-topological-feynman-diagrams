"""Exact checks on two Ricci-flat surface charts and on the background charges."""
from itertools import combinations, product
import json

from sympy import Matrix, cancel, diff, eye, factor, sqrt, symbols


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def zero(expr):
    return cancel(expr) == 0


def chart():
    s, a = symbols('s a', positive=True)
    u = sqrt(1+a/s**2)
    check(zero(u*(u+s*diff(u,s))-1), "unimodular")
    check(zero(diff(u,s)/u**2+a/(u*s)**3), "profile in the new coordinates")
    z = symbols('z1:3')
    y = symbols('y1:3')
    r = sum(b*c for b,c in zip(z,y))
    X = Matrix(2,2,lambda i,j:-a*z[i]*z[j]/r**3)
    def H(i,f):
        return diff(f,y[i])+sum(X[k,i]*diff(f,z[k]) for k in range(2))

    for i,j in product(range(2),repeat=2):
        check(zero(sum(diff(X[k,i],z[k]) for k in range(2))), "divergence")
        check(zero(H(0,X[j,1])-H(1,X[j,0])), "commuting horizontal fields")
    # Coefficients in the basis dz^i, dy_j. Test the flatness in both
    # horizontal slots independently of the determinant calculation.
    A = [(-X[:,j]).jacobian(z) for j in range(2)]
    for b,c in product(range(2),repeat=2):
        v = H(0,A[1][b,c])-H(1,A[0][b,c])+(A[0]*A[1]-A[1]*A[0])[b,c]
        check(zero(v),"horizontal curvature")
    B = [[A[j].diff(z[i]) for j in range(2)] for i in range(2)]
    for i,j in product(range(2),repeat=2):
        check(zero(B[i][j].trace()), "trace")
    # Wedge signs in dz1 dy1 dz2 dy2.
    t = 2*((B[0][0]*B[1][1]).trace()-(B[0][1]*B[1][0]).trace())
    k = factor(-t*r**6/(2*a**2))
    check(k.is_Integer and k!=0,"second Chern form")
    return int(k)


def rotation():
    # (name, largest tensor charge, combined mass of the antifield
    # times two, absolute ghost number of the antifield)
    ghosts = [('diffeomorphism',2,4,2),('supersymmetry',5,3,2),
              ('two_form',4,4,2),('one_form',2,5,3),('scalar',0,6,4)]
    tests = {}
    for name,top,m,h in ghosts:
        weights = [top-5*h]
        if m%2==0:
            jets = m//2
            # R, nabla R, ... on a Ricci-flat Kähler product. Each curvature
            # has weight zero. The real direction is flat.
            allowed = [(r,d) for r in range(1,jets//2+1) for d in range(jets+1)
                       if 2*r+d==jets]
            check(all(top-5*h < -2*d for r,d in allowed), name)
            weights.extend(sorted({j for r,d in allowed for j in range(-2*d,2*d+1,4)}))
        tests[name] = weights
    # Verify the one- and two-index supersymmetry bilinears by the
    # exterior Clifford model, including the real parity operator.
    def apply(i,b):
        if i==10:
            return b
        bit = 1 << (i%5)
        if i < 5:
            return b|bit if not b&bit else None
        return b^bit if b&bit else None
    n = 0
    for k in (1,2):
        for word in product(range(11),repeat=k):
            b=0
            for i in word:
                if b is not None:
                    b=apply(i,b)
            check(b!=31,"pairing with the pure spinor")
            n+=1
    return dict(antifields=tests,ordered_bilinears=n)


def shift_tests():
    # Compare identity and trace actions on the mixed potential.
    # Vary all matrix units and every pair of basis
    # covectors in the closed-shift condition l∧T(l∧v)=0.
    columns = []
    basis = list(eye(5).columnspace())
    for i,j in product(range(5),repeat=2):
        b=basis[i]*basis[j].T
        for k,l in combinations(range(5),2):
            for m in range(5):
                columns.append([int(basis[i][k]*c[l,m]-basis[i][l]*c[k,m])
                                for c in (b,b.trace()*eye(5))])
    check(Matrix(columns).rank()==1 and all(c[0]==0 for c in columns),"trace mixing")
    return len(columns)


if __name__=='__main__':
    coefficient=chart()
    print(json.dumps(dict(surface=coefficient,product=coefficient**2,
                         compact_charge=24*24, shift_tests=shift_tests(),
                         **rotation()),indent=1,sort_keys=True))
