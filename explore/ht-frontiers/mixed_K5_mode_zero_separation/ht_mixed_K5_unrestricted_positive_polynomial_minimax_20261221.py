from fractions import Fraction as Q
from math import comb

def add(a,b):
    z=[Q(0)]*max(len(a),len(b))
    for i,x in enumerate(a):z[i]+=x
    for i,x in enumerate(b):z[i]+=x
    return z
def mul(a,b):
    z=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):z[i+j]+=x*y
    return z
def scale(a,q):return [q*x for x in a]
def powSminus1(m):return [Q(comb(m,k)*(-1)**(m-k)) for k in range(m+1)]
def jacobi(k,odd):
    z=[Q(0)]*(k+1)
    for m in range(k+1):
        j=comb(k,m)*comb(k+odd,m)
        p=powSminus1(m)
        for l in range(m+1):z[k-m+l]+=j*p[l]
    return z
def integ(p):return sum(x/Q(i+1) for i,x in enumerate(p))
for d in range(13):
    p=[Q(0)]
    for k in range(d+1):p=add(p,scale(jacobi(k,0),Q(2*k+1,(d+1)**2)))
    assert sum(p)==1 and integ(mul(p,p))==Q(1,(d+1)**2)
    a=[Q(0)]
    for k in range(d+1):a=add(a,scale(jacobi(k,1),Q(2*(k+1),(d+1)*(d+2))))
    assert sum(a)==1 and integ([Q(0)]+mul(a,a))==Q(1,(d+1)*(d+2))
    assert mul([Q(1),Q(-1)],scale(a,2*d+3))==add(jacobi(d,1),scale(jacobi(d+1,1),-1))
    assert [Q(0)]+jacobi(d,1)==scale(add(jacobi(d,0),jacobi(d+1,0)),Q(1,2))
print('both parity masses, odd Christoffel-Darboux and adjacent Legendre identities verified d=0..12')
