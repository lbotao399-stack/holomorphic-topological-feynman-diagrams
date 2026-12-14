"""Exact letter bookkeeping and a complete one-exchange integration."""
from itertools import permutations, product
from collections import Counter
import json
from sympy import symbols,cancel,expand
from quadrant import quadrant


def schedules(order):
    """Signs read by increasing absolute value. Labelled order is prescribed."""
    n = len(order)
    for signs in product((-1,1),repeat=n):
        h = signs.count(-1)
        negative = iter(order[:h][::-1])
        positive = iter(order[h:])
        indices = tuple(next(negative if s<0 else positive) for s in signs)
        assert tuple(i for _,i in sorted((s*(k+1),i)
                     for k,(s,i) in enumerate(zip(signs,indices))))==order
        yield indices,signs


def sectors(n):
    yorders = tuple(permutations(range(n)))
    x = list(schedules(tuple(range(n))))
    count = 0
    types = set()
    for order in yorders:
        y = list(schedules(order))
        for (a,u),(b,v) in product(x,y):
            lookup = dict(zip(a,u))
            types.add((tuple(a.index(i) for i in b),
                       tuple(lookup[i]*v[k] for k,i in enumerate(b))))
            count += 1
    assert count==len(yorders)*4**n and len(types)==len(yorders)*2**n
    return count,len(types)


def roots():
    q,x,y,t = symbols('q x y t')
    i = symbols('i')
    c = (q+1/q)/2
    s2 = 1-c*c
    def L(A):
        return A-1/A
    for sign in (-1,1):
        den = t*t-2*c*sign*(1/x-x)*t+(1/x-x)**2+4*s2
        assert not expand(den-(t-L(sign*q/x))*(t-L(sign/(q*x))))
    for s,p,r,w in product((-1,1),repeat=4):
        A,B = s*q**p/x,r*q**w/y
        K = s*r*q**(p-w)
        M = -s*r*q**(p+w)
        factor = (A-B)*(1+1/(A*B))
        assert not cancel(L(A)-L(B)-factor)
        assert not cancel((L(A)-L(B)).subs(x,K*y))
        assert not cancel((L(A)-L(B)).subs(x,M/y))
    return 16


def subtract(B,A,e=1):
    # Tag (i-power, q-power) encodes a unit phase.
    return ((B[0]-A[0])*e%4,(B[1]-A[1])*e)


def multiply(B,A):
    return ((B[0]+A[0])%4,B[1]+A[1])


def propagated(steps):
    moving = set(product((0,2),(-2,0,2)))
    fixed = {(1,0),(3,0),(0,0)} | set(product((0,2),(-1,1)))
    rows = []
    for step in range(steps):
        assert all(not a%2 and not b%2 for a,b in moving)
        assert max(abs(b) for a,b in moving)<=2**(step+1)
        assert max(abs(b) for a,b in fixed)<=2**(step+1)-1
        assert all((a+b)%4 in (0,2) for a,b in moving)
        rows.append(dict(step=step,moving=len(moving),fixed=len(fixed),
                    max_power=max(abs(b) for a,b in fixed|moving)))
        f,g = fixed.copy(),moving.copy()
        for A,B,e in product(moving,moving,(-1,1)):
            C = subtract(B,A,e)
            assert multiply(A,(C[0]*e,C[1]*e))==B
            g.add(C)
            for sign in (0,2):
                D = ((C[0]//2+sign)%4,C[1]//2)
                assert multiply(D,D)==C
                f.add(D)
        for A,B,e in product(moving,fixed,(-1,1)):
            C = subtract(B,A,e)
            assert multiply(A,(C[0]*e,C[1]*e))==B
            f.add(C)
        fixed,moving = f,g
    return rows


if __name__=='__main__':
    print(json.dumps(dict(initial_symbolic_factoring=roots(),
       schedules_by_edge_count={n:sectors(n) for n in range(1,6)},
       overestimate=propagated(7),
       quadrant_terms={k:quadrant(k) for k in range(1,9)}),indent=2))
