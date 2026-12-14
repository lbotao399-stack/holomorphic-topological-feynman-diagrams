"""Original Schwinger determinants and the pinned-chain Gaussian contractions."""
from fractions import Fraction as F
from math import comb, factorial, prod
from random import Random
from flint import fmpq as Q, fmpq_mat as Matrix
import json


def check(n,seed):
    rng=Random(seed)
    r=n//2
    edges=[(0,1),(0,n)]
    for i in range(1,n):
        edges.extend(((i,i+1),(i,n+1)))
    edges.append((n,n+1))
    t=[Q(rng.randrange(1,100),rng.randrange(1,30)) for e in edges]
    last=n+1
    B=Matrix([[int(i==k)-int(j==k) for k in range(last)] for i,j in edges])
    L=B.transpose()*Matrix([[B[i,j]/t[i] for j in range(last)] for i in range(len(t))])
    G=L.inv()
    phi=[G[i,0] for i in range(last)]+[Q(0)]
    z=[Q(rng.randrange(-100,100)) for i in range(last)]+[Q(0)]
    U=L.det()*prod(t)
    F0=phi[0]*U
    chain=Matrix([[L[i,j] for j in range(1,last)] for i in range(1,last)]).inv()
    b=prod(t[3:-1:2])*t[-1]
    h=chain[0,n-1]
    assert h*F0==b*t[0]*t[1]
    rows=[]
    for e,(i,j) in enumerate(edges):
        for d,field in enumerate((phi,z)):
            row=[Q(0)]*(2*last+len(t))
            row[d:2*last:2]=[B[e,k] for k in range(last)]
            row[2*last+e]=(field[j]-field[i])/t[e]
            rows.append(row)
    def minors(z):
        xi=[a-z[0]*p/phi[0] for a,p in zip(z,phi)]
        ans=[xi[i+1]*phi[i]-xi[i]*phi[i+1] for i in range(1,n)]
        return ans+[xi[1]*(phi[0]-phi[n])-xi[n]*(phi[0]-phi[1])]
    expected=prod(minors(z))/prod(t)
    assert expected
    for i in {0,n,2*n,seed%(2*n+1)}:
        k=2*last+i
        value=Matrix([line[:k]+line[k+1:] for line in rows]).det()
        assert value==(-1)**i*t[i]*expected
    D=Matrix([minors([Q(int(k==j)) for k in range(last)]) for j in range(last)])
    cov=D.transpose()*G*D/2
    c=-phi[0]**2*h/(2*t[0]*t[1])
    weights=t[2:-1:2]+[t[0]*t[1]/phi[0]]
    for i in range(n):
        for j in range(i):
            assert cov[i,j]==c*weights[i]*weights[j]
    assert (-c)**r*prod(weights)/prod(t)==(F0*b)**(r-1)/(2**r*U**(n-1))
    return comb(n,2)


def wick(n,forward):
    # Remove the odd endpoint of each pair from the full interaction order.
    pairs=[(0,1),(0,n)]
    for j in range(1,n):
        pairs.extend(((j,j+1),(j,n+1)))
    pairs.append((n,n+1))
    odd=[(k,f) for k in range(n+1) for f in ("psi","c")]
    cost=0
    for i,j in pairs:
        if j==n+1:
            label=i,"c"
        else:
            head=j if ((j==i+1)==forward) else i
            label=head,"psi"
        cost+=odd.index(label)
        odd.remove(label)
    assert odd==[(0,"c")] and cost%2==0
    return cost


def beta(n):
    r=n//2
    f=lambda m:prod(F(2*i+1,2) for i in range(m))
    norm=F(prod(range(1,n,2)),2**r)*f(r)/f(n)/2**n
    integral=F(factorial(2*n),factorial(n)**3)
    total=(F(1,2)*factorial(n-2)+F(n+1,2)*factorial(n-1))/(f(n)*factorial(n))
    result=norm*integral*total
    assert result==F(2**(n-1)*comb(n,r)*n,(n-1)*factorial(2*n))
    return str(result)


if __name__=="__main__":
    print(json.dumps(dict(checks=[[n,sum(check(n,s) for s in (142,260,601))] for n in range(2,22,2)],
                          lexicographic=[[n,wick(n,True),wick(n,False)] for n in range(2,42,2)],
                          scalar=[beta(n) for n in range(2,22,2)]),indent=2))
