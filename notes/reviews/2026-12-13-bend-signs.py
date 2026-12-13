"""Rigid-frame limits, varying slots and both ordered return products."""
from math import comb
import json

import sympy as S


def same(a,b):
    assert S.cancel(a-b)==0


def wedge(p,q):
    out = {}
    for a,u in p.items():
        for b,v in q.items():
            if a&b:
                continue
            s = sum((b&((1<<i)-1)).bit_count() for i in range(6) if a>>i&1)
            out[a|b] = out.get(a|b,0)+(-1)**s*u*v
    return {k:y for k,x in out.items() if (y:=S.expand(x))}


def tangent():
    # Basis dt ds dx dy dbarz dz, relative link scale fixed.
    a,b,x,y,z = S.symbols('theta_t theta_s x y barz')
    mu,nu = S.symbols('mu nu')
    def leg(r):
        X = x-r
        dx = {1:-y*a,2:-y*b,4:1}
        dy = {1:X*a,2:X*b,8:1}
        db = {16:1}
        out = {}
        for val,u,v in ((X,dy,db),(y,db,dx),(2*z,dx,dy)):
            for k,f in wedge(u,v).items():
                out[k] = out.get(k,0)+val*f
        return out
    pair = wedge(wedge(leg(0),leg(1)),{32:1})
    assert pair == {61:2*z*a,62:2*z*b}
    total = wedge(pair,{2:mu,1:nu})
    same(total[63],2*z*(a*mu-b*nu))
    for j in range(12):
        e = S.eye(13)
        dtheta = a*e[0,:]+b*e[j+1,:]
        M = e.copy()
        M[0,:] = dtheta
        M[j+1,:] = mu*e[j+1,:]+nu*e[0,:]
        same(M.det(),a*mu-b*nu)
    return str(S.factor(total[63]))


def jets():
    q,t = S.symbols('q t')
    gamma = {0:S.S.One}
    gamma.update({n:S.Symbol('e'+str(n)) for n in range(2,15,2)})
    coeff = [sum(w*(-q*t)**(n-j)/S.factorial(n-j) for j,w in gamma.items() if j<=n)
             for n in range(15)]
    for j in range(1,15):
        same(coeff[j].diff(t),-q*coeff[j-1])
    return len(coeff)-1


def crossing_arguments():
    z,k,theta = S.symbols('z k theta')
    pos = (z+k*theta)-k*theta
    neg = -(z-k*theta)-k*theta
    # Reversing B. The local negative angle is -(pi-theta) modulo 2*pi.
    neg_loop = -(z+k*(S.pi+theta))-k*(S.pi-theta)
    pos_loop = (z+k*(S.pi-theta))-k*(S.pi-theta)
    assert [S.expand(r) for r in [neg,pos,pos_loop,neg_loop]] == [-z,z,z,-z-2*S.pi*k]
    return [str(S.expand(r)) for r in [neg,pos,pos_loop,neg_loop]]


def products(n):
    e = [(i,j) for i in range(n) for j in range(n)]
    def unit(i,j):
        a = S.zeros(n)
        a[i,j]=1
        return a
    def tensor(a,b):
        return S.kronecker_product(a,b)
    eye = S.eye(n*n)
    P,Q,forward,reverse = (S.zeros(n*n) for _ in range(4))
    for i,j in e:
        P += tensor(unit(i,j),unit(j,i))
        Q += tensor(unit(i,j),unit(i,j))
        for k,l in e:
            if j!=k:
                continue
            if i==l:
                forward += tensor(unit(i,l),unit(j,k))
            reverse += tensor(unit(i,l),unit(l,i))
    assert forward == P*P == eye
    assert reverse == n*P
    assert Q*Q == n*Q
    return n**4


def recurrence(depth):
    N = S.symbols('N')
    log = [S.S.Zero]
    A = [S.S.One]
    for j in range(1,depth+1):
        rhs = S.Rational(2,j+1) if j%2 else 0
        lower = sum(comb(j,i-1)*N**(j+1-i)*log[i] for i in range(1,j))
        log.append(S.expand((-rhs-lower)/(j*N)))
        A.append(S.expand(sum(i*log[i]*A[j-i] for i in range(1,j+1))/j))
    # Multiply both scalar identities as Laurent series.
    minus = [(-1)**i*a for i,a in enumerate(A)]
    shifted = [S.S.One]+[S.expand((-1)**k*sum(comb(k-1,i-1)*N**(k-i)*A[i]
                                               for i in range(1,k+1)))
                         for k in range(1,depth+1)]
    product = []
    for k in range(depth+1):
        product.append(sum(A[i]*minus[k-i] for i in range(k+1)))
        same(product[k]-(product[k-2] if k>=2 else 0),int(k==0))
        same(sum(A[i]*shifted[k-i] for i in range(k+1)),int(k==0))
    # Swapped product coefficients including a negative shift control.
    x = S.symbols('x')
    same(1/x-1/(x+N)-N/(x*(x+N)),0)
    same(1/x-1/(x-N)-N/(x*(x-N)),-2*N/(x*(x-N)))
    return [str(S.factor(a)) for a in A]


if __name__ == '__main__':
    print(json.dumps(dict(rotating=tangent(),jet_orders=jets(),arguments=crossing_arguments(),
                          matrix_units={n:products(n) for n in (2,3,4)},
                          identity_coefficients=recurrence(12)),indent=2))
