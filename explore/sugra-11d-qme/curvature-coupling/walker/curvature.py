"""Compare the full 11-dimensional Levi-Civita symbol with the strict vertex."""
from itertools import combinations
from math import prod
from random import Random
import json

from flint import fmpz_mat as M


axes = range(11)
z = range(5)
y = range(5, 10)


def check(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def dot(a, b):
    return sum(i*j for i, j in zip(a, b, strict=True))


def det(rows):
    return int(M(rows).det())


def frame(i):
    return [int(i==j) for j in z]


def jets(n, seed):
    random = Random(seed)
    def vector():
        return [random.randint(-3, 3) for _ in z]

    for i in range(n):
        j = i % 5
        p = vector()
        p[j] = 1
        u = vector()
        u[j] -= dot(p,u)
        # Independent antiholomorphic and real jets. The holomorphic
        # Hessian is u u^t times p p^t in the scalar derivative slots.
        yield u, p + vector() + [random.randint(-4,4)], random.randint(-3,3), random.randint(-2,2)


def metric(waves):
    """Return g and both derivatives without using Christoffel simplifications."""
    def entry(a,b,orders):
        if a in y and b in y:
            v = 0
            for u, momentum, constant, slope in waves:
                check(dot(u,momentum[:5])==0, 'Trace')
                v += (u[a-5]*u[b-5]*(constant,slope,1)[len(orders)]
                      *prod(momentum[i] for i in orders))
            return 2*v
        if orders:
            return 0
        return int(a==b==10 or (max(a,b)<10 and abs(a-b)==5))
    def value(*orders):
        return M([[entry(a,b,orders) for b in axes] for a in axes])
    return value(), [value(a) for a in axes], [[value(a,b) for b in axes] for a in axes]


def curvature(waves):
    g, d, e = metric(waves)
    check(g.det()==-1, 'Metric')
    inv = M([[int(v) for v in row] for row in g.inv().tolist()])
    check((inv*g).is_one(), 'Inverse')

    def lowered(i,derivatives):
        return M([[(derivatives[i][j,k]+derivatives[j][i,k]-derivatives[k][i,j])//2
                   for j in axes] for k in axes])
    gamma = [inv * lowered(i,d) for i in axes]
    for i in axes:
        check(g*gamma[i]+gamma[i].transpose()*g==d[i], 'Metric compatibility')
        check(all(gamma[i][k,j]==gamma[j][k,i] for j in axes for k in axes), 'Torsion')
    def partial(i,j):
        return inv*(lowered(j,e[i])-d[i]*gamma[j])
    result = {}
    for a,b in combinations(axes,2):
        v = partial(a,b)-partial(b,a)+gamma[a]*gamma[b]-gamma[b]*gamma[a]
        check(g*v+v.transpose()*g==M(11,11), 'Skew curvature')
        result[a,b] = v
    return result


def partitions(letters, size):
    for a in combinations(letters,size):
        b = tuple(i for i in letters if i not in a)
        yield a,b,(-1)**sum(i>j for i in a for j in b)


def trace(a):
    return sum(a[i,i] for i in axes)


def component_test(waves):
    R = curvature(waves)
    squares = {}
    for four in combinations(range(10),4):
        squares[four] = sum((s*(R[a]*R[b]) for a,b,s in partitions(four,2)), M(11,11))
    def physical(i,j):
        # 24 (2 pi)^4 times minus X8, with C in front.
        complement = tuple(a for a in range(10) if a not in (i,j+5))
        p,q = 0,0
        for a,b,s in partitions(complement,4):
            p += s*trace(squares[a]*squares[b])
            q += s*trace(squares[a])*trace(squares[b])
        sign = (-1)**(i+j+4)
        check((q-4*p)%32==0, 'Pontryagin normalization')
        return sign*int((q-4*p)//32), sign*int(p), sign*int(q)

    expected = [[0]*5 for _ in z]
    minors = 0
    for group in combinations(waves,4):
        u = [r[0] for r in group]
        p = [r[1][:5] for r in group]
        value = det([[dot(a,b) for b in u] for a in p])
        if not value:
            continue
        minors += 1
        left = [det([frame(i)]+p) for i in z]
        right = [det([frame(i)]+u) for i in z]
        for i in z:
            for j in z:
                expected[i][j] += left[i]*right[j]*value
    actual = [[physical(i,j) for j in z] for i in z]
    check([[a for a,_,_ in line] for line in actual]==expected, 'Four-curvature coefficient')
    return dict(inputs=len(waves),minors=minors,values=expected,
                fourth_traces=[[a for _,a,_ in line] for line in actual],
                squared_traces=[[a for _,_,a in line] for line in actual])


def main():
    checks = []
    for permutation in ((1,0,3,2),(1,2,3,0)):
        waves = [(frame(k),frame(i)+[0]*6,1,1) for i,k in enumerate(permutation)]
        answer = component_test(waves)
        check(answer['values'][4][4]==1, 'Normalization')
        checks.append(answer)
    generic = []
    for seed in (17,37,101):
        waves = list(jets(12,seed))
        result = component_test(waves)
        reduced = [(u,p[:5]+[0]*6,0,0) for u,p,_,_ in waves]
        check(result==component_test(reduced), 'Longitudinal jets')
        generic.append(result)
    print(json.dumps(dict(unit=checks, general=generic, comparisons=25*(2+2*len(generic))),
                     sort_keys=True, indent=1))


if __name__=='__main__':
    main()
