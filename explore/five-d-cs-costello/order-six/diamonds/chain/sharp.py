"""Opposite terminal powers and the sharp fixed-coordinate span for all marked arms."""
from fractions import Fraction as F
from functools import cache
from math import comb, factorial, prod
import json

from flint import fmpq, fmpq_mat

import arms
import chain


def half(k):
    """Gamma(k + 1/2) divided by sqrt(pi), for k >= 0."""
    return F(factorial(2*k),4**k*factorial(k))


def top(h,i):
    """Closed coefficient of pi^3 for the determinant power 2h."""
    assert 1<=i<=2*h
    r = i-h
    if r>=2:
        return F(0)
    scale = 4*half(2*h+3-i)*factorial(i+2)/half(2*h+3)
    a = prod(F(2*j-2*h-1,2) for j in range(1,i))
    b = prod(j-h for j in range(h-r,2*h+3) if j!=h)
    if r in (0,1):
        return -scale*F(2*a,b)/(8*(16-4*r))
    beta = half(1-r)**2/factorial(2-2*r)
    return scale*F(a,4*b)*comb(-2*r-2,-r-1)*beta


def parameters(s,m,l):
    H = arms.order(s,m,l)
    u,v = (m//2,l//2) if m%2 else (l//2,m//2)
    K = s+abs(u-v-2)
    assert H==s+u+v and (K-H)%2==0
    return H,u,v,K


@cache
def local(h,i):
    q = F(4*h+7,2)
    a,b = chain.square(q,2*h,q-i,i+3,(0,)*4)
    assert b==top(h,i) and (bool(b)==(i<=h+1)) and (b or a>0)
    return a,b


@cache
def transmitted(s,m,l,side,j):
    """j powers of the response to the opposite antisymmetric input."""
    H,u,v,K = parameters(s,m,l)
    e = H+j
    if e%2:
        return (F(0),)*(s+1)
    q = e+F(7,2)
    odd_receiver = int((side==0)==bool(m%2))
    A,B = j*odd_receiver,j*(1-odd_receiver)
    g,a = arms.fold(2*u+1,q,e-A)
    f,b = arms.fold(2*v,q,e-B)
    answer = ((-1)**(H*(s+1)+s*j)*chain.prefactor(H)*a*b,)
    for i in range(u+A+1,u+A+s+1):
        assert q-i==g
        answer = chain.convolution(answer,local(e//2,i))
        if i==u+A+s:
            assert i+3==f
        else:
            g=q-i-1
            answer=chain.multiple(chain.seam(q,i+3,g,1,1),answer)
    degree = max(k for k,x in enumerate(answer) if x)
    assert degree==max(0,min(s,(s-u+v+B-A)//2+1))
    if j<=1:
        assert answer==arms.scalar(s,m,l,("left" if side==0 else "right") if j else "bare")
    return answer


def terminal(s,m,l,side,k,flags=(0,0)):
    """Terminal power at zero pair total and two unit antisymmetric inputs."""
    H = arms.order(s,m,l)
    row = (F(0),)*(s+1)
    if flags[side] and k%2:
        return row
    for j in range(H%2,k+1,2):
        if flags[side]:
            beta = half(2)*half(j)/factorial(j+2)
            a = (-1)**(H+1)*F((H+1)*(H+2),4*(H+k-j+1)*(H+k-j+2))/beta
            a *= prod(F(2*(H+t)+1,2*(H+j+t)+7) for t in range(k-j))
        else:
            a = (-1)**(k-j)*prod(F(2*(H+1+t),2*(H+j+t)+7) for t in range(k-j))
        if flags[1-side]:
            a *= F(-2,3)
        term = chain.multiple(comb(k,j)*a,transmitted(s,m,l,side,j))
        row = chain.plus(row,term)
    return row


def rank(s,m,l,flags=(0,0)):
    H,u,v,K = parameters(s,m,l)
    candidates = []
    witness = {}
    for side in range(2):
        for j in range(H%2,K+1,2):
            row = transmitted(s,m,l,side,j)
            degree = max(i for i,x in enumerate(row) if x)
            k = j + flags[side]*(H%2)
            witness.setdefault(degree,(side,k))
            candidates.append(terminal(s,m,l,side,k,flags))
    assert sorted(witness)==list(range(s+1))
    rows = fmpq_mat([[fmpq(x.numerator,x.denominator) for x in row] for row in candidates])
    assert rows.rank()==s+1
    return dict(squares=s,depths=[m,l],split=flags,loops=2*H+2,
                length=K+(H%2)*max(flags),rank=s+1,
                side_and_power_by_opposite_degree=[witness[i] for i in range(s+1)])


def verify():
    cases = [rank(s,m,n-m,(a,b))
             for s in range(1,6) for n in (1,3,5) for m in range(n+1)
             for a in range(1+int(m>0)) for b in range(1+int(n>m))]
    checks = []
    for s in (2,3):
        for side,e in enumerate((2,6)):
            expected = terminal(s,1,0,side,2)
            assert chain.word(s,[(e,(1,-1,1))]*2)==expected
            checks.append(dict(squares=s,edge=e,coefficients=list(map(str,expected))))
    return dict(oriented_cases=len(cases),square_powers=local.cache_info().currsize,
                transfer_cross_checks=checks,examples=[w for w in cases
                    if w['depths'] in ([1,0],[2,3],[5,0]) and
                    w['split']==tuple(int(x>0) for x in w['depths'])])


if __name__=="__main__":
    print(json.dumps(verify(),indent=2))
