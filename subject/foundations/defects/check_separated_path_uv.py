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


def exact_cube(a, b, lam, eps, cutoff):
    h = len(a)
    n = h+1
    alpha = eps/cutoff
    delta = [x-y for x, y in zip(a, b)]
    rho = sum(abs(x)**2 for x in delta)
    nu = [sum(lam[j][i]*delta[j] for j in range(h)) for i in range(h)]
    constant = sum(lam[j][i]*a[j] for j in range(h) for i in range(h))
    uniform = [mp.mpf(1)/n]*n
    frac = [k*(1-alpha)/(k*(1-alpha)+n*alpha) for k in range(1,n)]
    result = 0
    for perm in itertools.permutations(range(n)):
        j = perm[-1]
        grad = [int(i==j)-int(i+1==j) for i in range(h)]
        A = mp.matrix([[lam[k][i] + mp.conj(delta[k])*grad[i]/cutoff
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


if __name__ == "__main__":
    mp.mp.dps = 60
    cases = [
        ([1+1j],[-1j],[[0.75-0.5j]],0.15,1,60),
        ([0.], [0.], [[0.]],0.2,3,20),
        ([0.], [1.], [[0.]],0.17,1.7,28),
        ([1.,1.], [0.,1.], [[0.25,0.5],[0.75,-0.25]],0.25,1.5,28),
        ([1.,0.], [0.,1.], [[0.5,0.5],[0.25,0.25]],0.24,1.8,32),
        ([1.,1.,0.],[0.,0.,0.],[[0.5,-0.25,0.5],[-0.25,0.5,-0.25],
                                   [0.25,-0.5,0.75]],0.3,1.1,14),
        ([0.25,0.25],[0.25,0.25],[[1.,0.5],[0.25,0.75]],0.24,1.5,32)
    ]
    for ix,(a,b,lam,ep,up,o) in enumerate(cases):
        actual = literal_lower_faces(a,b,lam,ep,up,o)
        predicted = exact(a,b,lam,str(ep),str(up))
        en = abs(actual-predicted)
        print(ix+1,'literal',actual,'finite chamber',predicted,'error',en)
        assert en < 1e-10
    # N=2 endpoint primitive including the unweighted coincident limit.
    for a,b,l,ep,up in [(1,0,2,0.2,1.4),(1,1,2,0.2,1.4),(0,1,0,0.2,1.4)]:
        a,b,l,ep,up = map(m,(a,b,l,str(ep),str(up)))
        D = a-b
        S = up+ep
        if D:
            trunk = (mp.exp(l*(a-ep*D/S))-mp.exp(l*(a-up*D/S)))/D
        else:
            trunk = l*mp.exp(l*a)*(up-ep)/S
        predicted = mp.exp(-abs(D)**2/S)*trunk
        value = exact_cube([a],[b],[[l]],ep,up)
        assert abs(predicted-value) < mp.mpf("1e-50")
    print("Three endpoint primitive controls passed.")


    # Independent weighted two-edge oracle. Expand face currents as polynomials in 1/s.
    a, b, source, cutoff = map(m,("1.2","0.3","0.75","1.7"))
    delta = a-b
    rho = abs(delta)**2
    for counts in ((2,1),(1,3),(0,2)):
        totals = []
        for p in (0,1):
            coefficients = [mp.mpf(1)]
            for e,count in enumerate(counts):
                shift = source*(p-int(e==0))
                for _ in range(count):
                    upd = [mp.mpf(0)]*(len(coefficients)+1)
                    for j,c in enumerate(coefficients):
                        upd[j] += shift*c
                        upd[j+1] += mp.conj(delta)*c
                    coefficients = upd
            totals.append(mp.exp(source*(a-delta*p))*sum(
                c*mp.gammainc(j+1,rho/cutoff,mp.inf)/rho**(j+1)
                for j,c in enumerate(coefficients)))
        expected = complex(mp.conj(delta)*(totals[0]-totals[1]))
        word = [(e,0,c) for e,c in enumerate(counts)]
        seq = [literal_lower_faces([a],[b],[[source]],eps,float(cutoff),96,word=word)
               for eps in (1e-3,1e-5,1e-7)]
        errs = [abs(x-expected) for x in seq]
        print("weighted", counts, "UV value", expected, "errors", errs)
        assert errs[2] < 1e-5 and errs[2] < errs[1] < errs[0]
