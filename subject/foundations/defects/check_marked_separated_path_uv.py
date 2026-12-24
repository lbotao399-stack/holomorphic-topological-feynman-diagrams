"""Independent replay of the open-path cutoff formula."""
import itertools
import math

import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss


def exponential_dd(nodes):
    """Confluent exponential divided difference."""
    z = sorted((mp.mpc(x) for x in nodes), key=lambda x: (x.real, x.imag))
    u = [mp.exp(x) for x in z]
    for k in range(1, len(z)):
        u = [
            (u[i + 1] - u[i]) / (z[i + k] - z[i])
            if z[i + k] != z[i] else mp.exp(z[i]) / math.factorial(k)
            for i in range(len(z) - k)
        ]
    return u[0]


def sgn(n):
    h = n-1
    return (-1)**(math.comb(n, 2) * math.comb(h, 2) + h * math.comb(h, 2))


def exact_cube(a, b, lam, eps, cutoff, shifts=()):
    h = len(a)
    n = h+1
    alpha = eps/cutoff
    delta = [x-y for x, y in zip(a, b)]
    original_bar = [mp.conj(x) for x in delta]
    shifts=dict(shifts)
    delta=[d+sum(shifts.get((e,c),0) for e in range(n)) for c,d in enumerate(delta)]
    rho = sum(x*y for x,y in zip(delta,original_bar))
    nu = [sum(lam[j][i]*delta[j] for j in range(h)) for i in range(h)]
    constant = sum(lam[j][i]*(a[j]+sum(shifts.get((e,j),0) for e in range(i+1)))
                   for j in range(h) for i in range(h))
    uniform = [mp.mpf(1)/n]*n
    frac = [k*(1-alpha)/(k*(1-alpha)+n*alpha) for k in range(1,n)]
    result = 0
    for perm in itertools.permutations(range(n)):
        j = perm[-1]
        grad = [int(i==j)-int(i+1==j) for i in range(h)]
        A = mp.matrix([[lam[k][i] + original_bar[k]*grad[i]/cutoff
                        for i in range(h)] for k in range(h)])
        def exponent(q):
            return (constant - sum(nu[i]*sum(q[:i+1]) for i in range(h))
                    - rho*q[j]/cutoff)
        z = [exponent(uniform)]
        for k, tau in enumerate(frac,1):
            q = [(1-tau)/n + (tau/k if i in perm[-k:] else 0) for i in range(n)]
            z.append(exponent(q))
        det = 0 if all(x==0 for x in A) else mp.det(A)
        result += det * exponential_dd(z)
    return sgn(n)*result * mp.fprod(frac)/math.factorial(n)


def literal_lower_faces(a, b, lam, eps, cutoff, order, word=()):
    """Dense Gaussian elimination + incidence cofactors, no path formula."""
    a, b, lam = (np.asarray(x, dtype=complex) for x in (a,b,lam))
    h, n = len(a), len(a)+1
    zf = np.stack([a,b])
    B = np.zeros((n,n+1))
    for i in range(n):
        B[i,i] = 1
        B[i,i+1] = -1
    V, F = B[:, 1:n], B[:, [0,n]]
    nodes, weights = leggauss(order)
    nodes = eps + (1+nodes)*(cutoff-eps)/2
    weights *= (cutoff-eps)/2
    result = 0j
    for missing in range(n):
        inds = [e for e in range(n) if e != missing]
        for idx in itertools.product(range(order), repeat=h):
            t = np.full(n,eps)
            t[inds] = nodes[list(idx)]
            Lbb = V.T @ (V/t[:,None])
            Lbf = V.T @ (F/t[:,None])
            Lff = F.T @ (F/t[:,None])
            mean = -np.linalg.solve(Lbb,Lbf)
            schur = Lff + Lbf.T @ mean
            Lbi = np.linalg.solve(Lbb,lam.T)
            curr = (V @ (mean @ zf.conj() + Lbi) + F @ zf.conj())/t[:,None]
            phi = (np.sum((mean @ zf)*lam.T)
                   - np.sum(zf.conj()*(schur @ zf)))
            edge_coeff = np.empty((h,h),complex)
            for k in range(h):
                for ix,e in enumerate(inds):
                    x = np.zeros(n,complex)
                    x[e] = -curr[e,k]
                    edge_coeff[k,ix] = np.linalg.det(np.column_stack([V,x]))
            pref = np.exp(phi)/(np.linalg.det(Lbb)*math.prod(t))**h
            factor = math.prod(curr[e,k]**power for e,k,power in word)
            result += ((-1)**missing*sgn(n)*pref*np.linalg.det(edge_coeff)*factor
                       *math.prod(weights[i] for i in idx))
    return result


def m(x):
    if isinstance(x,complex):
        return mp.mpc(str(x.real),str(x.imag))
    return mp.mpf(x)


def exact(a,b,L,ep,up):
    return complex(exact_cube(list(map(m,a)),list(map(m,b)),
                              [list(map(m,row)) for row in L],m(ep),m(up)))



def mark_exact(a,b,L,ep,up,word):
    a,b=list(map(m,a)),list(map(m,b))
    lam=[list(map(m,row)) for row in L]
    eps,cutoff=m(ep),m(up)
    h=len(a);n=h+1;alpha=eps/cutoff
    delta=[x-y for x,y in zip(a,b)]
    rho=sum(abs(x)**2 for x in delta)
    nu=[sum(lam[j][i]*delta[j] for j in range(h)) for i in range(h)]
    constant=sum(lam[j][i]*a[j] for j in range(h) for i in range(h))
    uniform=[mp.mpf(1)/n]*n
    frac=[k*(1-alpha)/(k*(1-alpha)+n*alpha) for k in range(1,n)]
    result=0
    for perm in itertools.permutations(range(n)):
        j=perm[-1]
        grad=[int(i==j)-int(i+1==j) for i in range(h)]
        A=mp.matrix([[lam[k][i]+mp.conj(delta[k])*grad[i]/cutoff
                      for i in range(h)] for k in range(h)])
        det=mp.det(A)
        if not det:
            continue
        vertices=[uniform]+[
            [(1-tau)/n+(tau/k if i in perm[-k:] else 0) for i in range(n)]
            for k,tau in enumerate(frac,1)]
        p=[[sum(q[:i+1]) for i in range(h)] for q in vertices]
        z=[constant-sum(nu[i]*p[k][i] for i in range(h))-rho*q[j]/cutoff
           for k,q in enumerate(vertices)]
        poly={(0,)*n:1}
        for e,c,power in word:
            group=[sum(lam[c][i]*(p[k][i]-int(e<=i)) for i in range(h))
                   +mp.conj(delta[c])*vertices[k][j]/cutoff for k in range(n)]
            for _ in range(power):
                nxt={}
                for ks,coef in poly.items():
                    for i,g in enumerate(group):
                        ls=list(ks);ls[i]+=1;ls=tuple(ls)
                        nxt[ls]=nxt.get(ls,0)+coef*g
                poly=nxt
        moment=0
        for ks,coef in poly.items():
            if not coef:continue
            nodes=[z[i] for i in range(n) for _ in range(ks[i]+1)]
            moment+=coef*math.prod(math.factorial(k) for k in ks)*exponential_dd(nodes)
        result+=det*moment
    return sgn(n)*result*mp.fprod(frac)/math.factorial(n)


if __name__=="__main__":
    mp.mp.dps=45
    cases=[
        ([1+1j],[-1j],[[0.75-0.5j]],"0.15","1",[(0,0,2),(1,0,1)],50),
        ([0.3], [0.3], [[1.]],"0.2","1.4",[(0,0,3),(1,0,2)],40),
        ([1.,1.], [0.,1.], [[0.25,0.5],[0.75,-0.25]],"0.25","1.5",[(0,1,1),(2,0,1)],24),
        ([0.,0.], [0.,0.], [[1.,0.],[0.,1.]],"0.3","1.1",[(1,0,1),(1,1,2)],24)
    ]
    for i,(a,b,lam,ep,L,word,o) in enumerate(cases):
        actual=literal_lower_faces(a,b,lam,float(ep),float(L),o,word)
        formula=complex(mark_exact(a,b,lam,ep,L,word))
        print(i+1,"direct finite-box marked",actual,"confluent shifted moment",formula,
              "absolute error",abs(actual-formula))
        assert abs(actual-formula)<1e-10
    for r,s in [(0,0),(3,2),(1,2),(0,4)]:
        formula=mark_exact([0],[0],[[1.]],"0","1",[(0,0,r),(1,0,s)])
        expected=(-1)**r*mp.mpf(math.factorial(r)*math.factorial(s))/math.factorial(r+s+1)
        assert abs(formula-expected)<mp.mpf("1e-30")
    value=mark_exact([0.,0.],[0.,0.],[[1.,0.],[0.,1.]],"0","1.1",[(1,0,1),(1,1,2)])
    assert abs(value+mp.mpf(1)/60)<mp.mpf("1e-30")
    print("Five coincident-point exact UV moment values passed.")
