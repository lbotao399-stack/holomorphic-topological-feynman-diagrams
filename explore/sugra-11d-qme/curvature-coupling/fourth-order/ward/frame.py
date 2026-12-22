"""Ward reduction on four fixed positions. Python 3 with SymPy."""
from itertools import combinations, product
from math import comb
from sympy import Matrix, eye, zeros

axes = range(5)
pairs = list(combinations(axes,2))
generators = [{(0,2):-1,(1,4):1,(2,4):-1}] + [
    {p:1} for p in pairs if p != (2,4)
]


def eps(z):
    if len(set(z)) < len(z):
        return 0
    return (-1)**sum(i>j for i,j in combinations(z,2))


def action(p,f):
    """Test action at momentum e^p. Coordinates vector, then potential mod e^p."""
    indices = [i for i in axes if i != p]
    out = zeros(8)
    for (a,b),coef in f.items():
        for j,x in enumerate(indices):
            for l,y in enumerate(indices):
                out[j,4+l] += coef*eps([x,a,b,p,y])
                out[4+j,l] += coef*((x==a and y==b)-(x==b and y==a))
    return out


def local():
    assert abs(Matrix([[g.get(pair,0) for pair in pairs] for g in generators]).det()) == 1
    vac = [eye(8)[:,0]+eye(8)[:,1],eye(8)[:,0]+eye(8)[:,3],eye(8)[:,7]]
    A = [[action(p,f) for f in generators] for p in range(4)]
    for p,i,j in product(range(4),range(10),range(10)):
        s = sum(x*y*eps([p,a,b,c,d]) for (a,b),x in generators[i].items()
                for (c,d),y in generators[j].items())
        assert A[p][i]*A[p][j]+A[p][j]*A[p][i] == s*eye(8)
    print("Local Clifford matrix identities",4*10*10)
    for p in range(3):
        assert A[p][0]*vac[p] == zeros(8,1)
    # Use three free coordinates per position.
    pick = [[4,6,7],[4,5,6],[0,1,2]]
    H = Matrix([[ (A[p][i]*vac[p])[r] for i in range(1,10)]
                for p in range(3) for r in pick[p]])
    assert abs(H.det())==1
    print("First three response determinant",H.det())
    D = H.inv()
    for p in range(3):
        frame = [vac[p]]
        for j in range(9):
            f = sum((A[p][i+1]*D[i,j] for i in range(9)),zeros(8))
            assert (f*vac[p] != zeros(8,1)) == (j//3==p)
            if j//3==p:
                frame += [f*x for x in frame]
        delta = Matrix.hstack(*frame).det()
        assert abs(delta)==1
        print("Local word determinant",p,delta)
    toggle = A[3][0][:4,4:].det()
    assert abs(toggle)==1
    print("Fourth form to vector determinant",toggle)
    print("Four-position dimensions by length",[8*comb(9,i) for i in range(10)])


def counts():
    for m in range(5,13):
        k = 12-m
        raw = 0
        row = []
        for v in range(m-4,0,-1):
            if v%2==0:
                continue
            b = m-4-v
            w = b+2+k
            assert w == 10-v
            raw += 4*comb(m-4,v)*4**(m-4)
            ns = 4*comb(v+3,3)*comb(b+3,3)
            degree = (59+w)//2-2*k-8+v
            row.append((w,ns,degree))
        assert raw == 2**(3*m-11)
        print("hard",m,"per list",raw,"(forms, templates, degree)",row)
    print("All checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    local()
    counts()
