"""Power crossings by occupation matrices and subset differences."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement, combinations, product, permutations
from math import comb, factorial, prod
import json


def linear(*terms):
    out = Counter()
    for c,x in terms:
        for i,v in x.items():
            out[i] += c*v
    return {i:v for i,v in out.items() if v}


def matmul(A,B):
    a = defaultdict(list)
    for (i,j),x in A.items():
        a[j].append((i,x))
    out = Counter()
    for (j,k),y in B.items():
        for i,x in a[j]:
            out[i,k] += x*y
    return {i:v for i,v in out.items() if v}


def kron(A,B):
    return {((i,k),(j,l)):x*y for (i,j),x in A.items() for (k,l),y in B.items()}


def transpose(M):
    return {((i,l),(j,k)):x for ((i,k),(j,l)),x in M.items()}


def bracket(a,b):
    i,j = a
    k,l = b
    if j==k:
        yield (i,l),1
    if i==l:
        yield (k,j),-1


@cache
def occupy(N,m,e):
    choices = combinations_with_replacement if e==1 else combinations
    basis = {tuple(w.count(i) for i in range(N)):k for k,w in enumerate(choices(range(N),m))}
    units = {}
    for i,j in product(range(N),repeat=2):
        M = {}
        for w,index in basis.items():
            if not w[j] or (e<0 and i!=j and w[i]):
                continue
            u = list(w)
            u[j] -= 1
            u[i] += 1
            v = w[j] if e>0 else (-1)**sum(w[min(i,j)+1:max(i,j)])
            M[basis[tuple(u)],index] = v
        units[i,j] = M
    return {(i,i):1 for i in basis.values()},units


def ward(N,m,e):
    """First perform the e-trace exactly, leaving three nested brackets."""
    I,M = occupy(N,m,e)
    @cache
    def products(c,d,E):
        return matmul(matmul(M[c],M[d]),M[E])
    checked = 0
    for a,b in product(M,repeat=2):
        target = linear(*[(v,M[p]) for p,v in bracket(a,b)])
        total = Counter()
        finite = Counter()
        for c in M:
            for ac,w in bracket(a,c):
                for d in M:
                    for acd,x in bracket(ac,d):
                        for E,y in bracket(acd,b):
                            inputs = c[::-1],d[::-1],E
                            for l,r,t in permutations(range(3)):
                                h = w*x*y
                                for k,z in products(inputs[l],inputs[r],inputs[t]).items():
                                    total[k] += h*z
                                    finite[k] += (2 if r==1 else -1)*h*z
        assert total==Counter(linear((N*N+6*(m*m+e*N*(m-1)),target)))
        assert finite==Counter(linear((2*N*N,target)))
        checked += len(I)**2
    return dict(rank=N,degree=m,sign=e,dimension=len(I),entries=2*checked)


def dimensions(N,m,n,e,f):
    def size(k,sign):
        return comb(N+k-1,k) if sign==1 else comb(N,k)
    D = size(m,e)*size(n,f)
    if e!=f:
        u,rem = divmod(D*n*(N+e*m),N*(m+n))
        assert rem==0
        return {e*m:u,-e*n:D-u}
    dims = {}
    total = 0
    for q in range(min(m,n)+1):
        count = size(q,e)*size(m+n-q,e)
        assert (count>total)==(e==1 or m+n-q<=N)
        dims[e*((m-q)*(n-q)-q)] = count-total
        total = count
    assert total==D
    return dims


def casimir(N,m,n,e,f):
    I,A = occupy(N,m,e)
    J,B = occupy(N,n,f)
    identity = kron(I,J)
    X = linear(*[(1,kron(A[i,j],B[j,i])) for i,j in A])
    dimensions_X = dimensions(N,m,n,e,f)
    power = identity
    for k in range(len(dimensions_X)+1):
        assert sum(power.get(z,0) for z in identity)==sum(x**k*v for x,v in dimensions_X.items())
        power = matmul(power,X)
    # Compute the matching polynomials recursively in the first exchange X.
    S = [identity,X]
    d = e*(m-1)+f*(n-1)
    for r in range(1,(min(m,n) if e==f else 1)+1):
        Y = S[r]
        adj = linear(*[(2,matmul(kron(A[i,j],J),matmul(Y,kron(A[j,i],J))))
                       for i,j in A],(-2*m*(N+e*(m-1)),Y))
        lower = (m-r+1)*(n-r+1)
        assert adj==linear((-2*r*(N+e*(r-1)),Y),(2*r*lower,S[r-1]))
        next_term = linear((1,matmul(X,Y)),(-r*(e*(m-r)+f*(n-r)),Y),(-r*lower,S[r-1]))
        assert all(v%(r+1)==0 for v in next_term.values())
        S.append({k:v//(r+1) for k,v in next_term.items()})
    assert not S.pop()
    shifts = [e*(2*i+1-m)-f*(2*j+1-n) for i,j in product(range(m),range(n))]
    def poly(t):
        factor = prod(t+s for s in shifts)
        terms = []
        for r,Y in enumerate(S):
            if r:
                factor *= 2
                factor,rem = divmod(factor,t-d+2*e*(r-1))
                assert not rem
            terms.append((factor,Y))
        return linear(*terms)
    for t in range(1+m+n,2+m+n+2*m*n):
        P = poly(t)
        assert matmul(P,poly(-t))==linear((prod(4-(t+s)**2 for s in shifts),identity))
        reverse = matmul(transpose(P),transpose(poly(-t-2*N)))
        assert reverse==linear((prod((t+s)*(-t-s-2*N) for s in shifts),identity))
        if (e==-1 and m==N) or (f==-1 and n==N):
            other = n if (e==-1 and m==N) else m
            assert linear((t+N-other,P))==linear((
                (t+N+other)*prod(t+s for s in shifts),identity))
    return dict(rank=N,degrees=[m,n],signs=[e,f],dimension=len(identity),
                matching_orders=len(S)-1,points=2*m*n+1,multiplicities=dimensions_X)


def rising(y,r):
    return prod(y+i for i in range(r))


def spectrum():
    cases = 0
    eigenvalues = 0
    for m,n in product(range(1,10),repeat=2):
        for q in range(min(m,n)+1):
            s = [factorial(r)*sum((-1)**j*comb(q,j)*comb(m-q,r-j)*comb(n-q,r-j)
                                  for j in range(min(q,r)+1))
                 for r in range(min(m,n)+1)]
            assert s[1]==(m-q)*(n-q)-q
            for y in range(2,m+3):
                value = sum(Q(k,rising(y,r)) for r,k in enumerate(s))
                assert value==Q(rising(y-1,q)*rising(y+n,m-q),rising(y,m))
                cases += 1
            eigenvalues += 1
    return dict(degree_pairs=81,eigenvalues=eigenvalues,point_tests=cases)


def main():
    words = [ward(N,m,e) for N in (2,3,4) for m in range(1,5)
             for e in (1,-1) if e==1 or m<=N]
    rows = [casimir(N,m,n,e,f) for N,m,n in [
        (2,3,3),(2,2,4),(3,3,2),(3,2,3),(3,3,3),(4,2,2),(4,4,2)]
        for e,f in product((1,-1),repeat=2) if (e==1 or m<=N) and (f==1 or n<=N)]
    out = dict(ward=words,ward_entries=sum(w['entries'] for w in words),
               matrices=rows,return_entries=sum(2*r['points']*r['dimension']**2 for r in rows),
               subset_spectrum=spectrum())
    print(json.dumps(out,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
