"""Exact exterior contraction for three nested loops or two loops plus one.

Run python -B local.py. The comparison uses symbolic Gram entries, all
intermediate path fractions, and independent core forms. See local.md.
"""
from collections import defaultdict
from functools import cache, reduce
from itertools import combinations
from math import prod
import sympy as sp


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


# A coefficient with integer key m multiplies the increasing exterior
# product of the one-forms in the corresponding bit positions.
def one(i, value=1):
    return {1 << i: sp.sympify(value)}


def scale(c, a):
    return {m: c*x for m,x in a.items() if c*x != 0}


def add(*forms):
    result = defaultdict(int)
    for a in forms:
        for m,x in a.items():
            result[m] += x
    return {m:x for m,x in result.items() if x != 0}


def pair(a, b):
    result = defaultdict(int)
    for m,x in a.items():
        for n,y in b.items():
            if m & n:
                continue
            swaps = sum((m >> (i+1)).bit_count() for i in range(n.bit_length()) if (n >> i) & 1)
            result[m | n] += (-1)**swaps*x*y
    return {m:x for m,x in result.items() if x != 0}


def wedge(*forms):
    return reduce(pair, forms, {0:sp.Integer(1)})


def cancel(a):
    return {m:x for m,v in a.items() if (x := sp.cancel(v)) != 0}


def equal(a, b, label):
    residue = cancel(add(a, scale(-1,b)))
    if residue:
        raise ArithmeticError((label, residue))


def pfaffian(matrix):
    @cache
    def entry(rows):
        if not rows:
            return {0:sp.Integer(1)}
        return add(*(scale((-1)**(j-1), pair(matrix[rows[0],rows[j]],
                        entry(rows[1:j]+rows[j+1:]))) for j in range(1,len(rows))))
    return entry(tuple(range(6)))


def jacobians(k):
    """Change all series coordinates and isolate the terminal tail wedge."""
    x = sp.symbols(f'x1:{k+1}')
    s = sp.symbols(f's1:{k+1}')
    total, offset = sp.Integer(1), sp.Integer(0)
    old, new = [], []
    jac = 1
    for a,b in reversed(list(zip(x,s))):
        jac *= total
        total, offset = a*total, b+a*offset
        new[:0], old[:0] = (total,offset), (a,b)
    actual = sp.Matrix(new).jacobian(old).det()
    check(sp.expand(actual-jac)==0, 'Series Jacobian')
    p,q = sp.Matrix(sp.symbols('p1:3')), sp.Matrix(sp.symbols('q1:3'))
    m,n,u = sp.symbols('m n u')
    for split in (False,True):
        value = u*(m*p+n*q)-int(split)*m*p
        ratio = -u*(1-u) if split else u**2
        check(sp.expand(value.jacobian((m,n)).det()-ratio*p.row_join(q).det())==0,
              'Terminal holomorphic pair')
    return sp.factor(actual)


def contraction(k):
    """k loops on e, with one remaining on f when k=2. Indices start at zero."""
    check(k in (2,3), 'Wrong arm count')
    u = sp.symbols('u1:4')
    X2,X3,L,Lf,H,J,K,S = sp.symbols('X2 X3 L Lf H J K S')
    g = [X2, X3 if k==3 else sp.Integer(1), sp.Integer(1)]
    du = [one(j) for j in range(3)]
    dg = [one(j+3) if j<k-1 else {} for j in range(3)]
    A = [one(5+j) for j in range(3)]
    B = [one(8+j) for j in range(3)]
    tau = [one(11),one(12)]
    vectors = [sp.symbols('e1:4'),sp.symbols('f1:4')]
    arm = [int(i>=k) for i in range(3)]
    before = [[j for j in range(i) if arm[i]==arm[j]] for i in range(3)]
    b = [prod((1-u[j] for j in js), start=sp.Integer(1)) for js in before]
    h = [1/((L,Lf)[arm[i]]*g[i]*b[i]*u[i]*(1-u[i])) for i in range(3)]
    norm = [h[i]*b[i] for i in range(3)]

    # Raw differential in the sheared frame. D[i,j] is a one-form,
    # and mixed[i] is the common coefficient of the core row e or f.
    D = {}
    mixed = [scale(-norm[i],du[i]) for i in range(3)]
    for i in range(3):
        D[i,i] = scale(h[i],add(tau[arm[i]],scale(-1/g[i],dg[i]),
                    scale(1/(1-u[i])-1/u[i],du[i]),
                    *(scale(1/(1-u[j]),du[j]) for j in before[i])))
        for j in range(i):
            D[j,i] = D[i,j] = scale(norm[i]/b[j+1],du[i]) if j in before[i] else {}

    # Contract the diagonal inverse factors directly. The remaining core
    # contractions are e G^-1 e^t=H, e G^-1 f^t=J and e G^-1 dG=e tau-A.
    forms = {}
    for i,j in combinations(range(3),2):
        component = H if arm[i]==arm[j] else J
        numerator = add(scale(component, pair(mixed[i],mixed[j])),
                        *(scale(1/h[r], pair(D[i,r],D[j,r])) for r in range(3)))
        forms[i,j] = cancel(scale(1/(norm[i]*norm[j]), numerator))
        if arm[i]!=arm[j]:
            target = scale(J,pair(du[i],du[j]))
        else:
            shift = H + L*(sum(u[r]*g[r]/b[r+1] for r in before[i])-g[i]/b[i])
            gap = add(scale(1/g[j],dg[j]), scale(-1/g[i],dg[i]))
            target = pair(add(scale(shift,du[i]),scale(L*u[i]*g[i]/b[i],gap)), du[j])
        equal(forms[i,j],target,'Two arm rows')
    for i in range(3):
        a = arm[i]
        for j in range(3):
            entry = (A,B)[a][j]
            connection = add(scale(vectors[a][j],tau[a]),scale(-1,entry))
            numerator = add(pair(mixed[i],connection),
                *(scale(vectors[arm[r]][j]/h[r],pair(D[i,r],mixed[r])) for r in range(3)))
            forms[i,3+j] = cancel(scale(1/norm[i],numerator))
            target = pair(du[i],add(entry,scale(-vectors[a][j]/g[i],dg[i])))
            equal(forms[i,3+j],target,'Arm and core')
    # Each formal Omega occurs at most linearly. A separate pair of
    # one-forms suffices to distinguish every core two-form coefficient.
    cyc = ((0,1,2),(1,2,0),(2,0,1))
    omega = [pair(one(13+2*i),one(14+2*i)) for i in range(3)]
    for i,j,r in cyc:
        forms[3+min(j,r),3+max(j,r)] = scale(1 if j<r else -1,omega[i])
    for inner in (k-1,2):
        for key,value in forms.items():
            if inner in key:
                check(all(m & (1 << inner) for m in value), 'Missing inner share differential')

    # Solve the through-current recurrence with [Y_1,P]=S and [M,P]=K.
    through = S
    intermediate = []
    for i in range(k-1):
        c = through+K*g[i]
        closed = b[i]*S+K*(g[i]-b[i]*sum(u[j]*g[j]/b[j+1] for j in before[i]))
        check(sp.cancel(c-closed)==0, 'Through-current determinant')
        intermediate.append(add(scale(c,du[i]),scale(K*u[i],dg[i])))
        through = through-u[i]*c
    result = cancel(wedge(*intermediate,pfaffian(forms)))
    volume = wedge(*du,*dg[:k-1])
    if k==3:
        expected = add(scale(6*K**2,wedge(*A)),
                       *(scale(3*K*(H*K+L*S),pair(A[i],omega[i])) for i in range(3)))
    else:
        expected = add(*(scale(-2*K,wedge(A[j],A[r],B[i])) for i,j,r in cyc),
                       *(pair(add(scale(-H*K-L*S,B[i]),scale(-2*J*K,A[i])),omega[i])
                         for i in range(3)))
    equal(result,scale(prod(u[:k-1]),pair(volume,expected)), 'Full Pfaffian contraction')
    return len(result)


def orientation(k):
    # Rows of the first component precede those of the second.
    def swaps(slots):
        check(sorted(slots)==list(range(len(slots))), 'Missing orientation slot')
        return sum(a>b for a,b in combinations(slots,2))

    initial = swaps([0,6,1,7,2,8,3,4,5,9,10,11])
    # Move dS_2 to the right of w_2 exactly in the three-layer case.
    through = int(k==3)
    # Read the local volume, the core nine-form, the intermediate
    # longitudinal forms and the terminal tail forms in that order.
    local = [7,10,13,8]+([11] if k==3 else [])
    core = list(range(7))+([16,17] if k==3 else [11,12])
    longitudinal = [9,12] if k==3 else [9]
    tails = [14,15] if k==3 else [14,15,16,17]
    final = swaps(local+core+longitudinal+tails)
    check(initial==12 and final=={2:36,3:50}[k], 'Orientation inversions')
    return (-1)**(initial+through+final)*sp.Rational(-1,8)


if __name__ == '__main__':
    for k in (2,3):
        print(f'k={k}, Jacobian={jacobians(k)}, oriented factor={orientation(k)}, '
              f'{contraction(k)} signed coefficients verified')
