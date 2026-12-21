from fractions import Fraction as F
from math import comb,factorial,isqrt
import sys
def bi(a2,b):
    u=F(2,a2)
    for j in range(1,b):u*=F(2*j,a2+2*j)
    return u
def bh(a2,b2):
    assert a2%2==b2%2==1 and min(a2,b2)>0
    a,b=(a2-1)//2,(b2-1)//2
    return F(factorial(2*a)*factorial(2*b),4**(a+b)*factorial(a)*factorial(b)*factorial(a+b))
def site(s,j,L,M):
    old=[F(0)]*(L+1); star=[F(0)]*(L+1)
    for m in range(j%2,M+1,2):
        a=bi(m+j+1,(s+3)//2); b=(m+s+j+1)//2
        u=a*bi(1,b)
        bst=m+s+j
        v=bh(m+j+1,s+2)*bh(1,bst)
        for l in range(L+1):
            old[l]+=u; star[l]+=v
            u*=F(2*l+1,2*l+1+2*b)
            v*=F(2*l+1,2*l+1+bst)
    return zip(old,star)
def partial(K,J,L,M):
    z=F(0)
    for k in range(K+1):
        s=2*k+1
        w=F(comb(2*k,k)//(k+1),4**k)
        for j in range(J+1):
            z+=w*comb(s+j-1,j)*sum(
                 comb(s+j+2*l-1,2*l)*u*v for l,(u,v) in enumerate(site(s,j,L,M)))
    return z/128
if __name__=='__main__':
 vals=list(map(int,sys.argv[1:] or ['5','20','32','48']))
 K,J,L,M=vals
 assert 0<=K<=12 and 0<=J<=48 and 0<=L<=64 and 1<=M<=96
 lo=partial(*vals); R=10**22
 pi=F('3.14159265358979323846')
 su=F(isqrt((pi*R*R).numerator//(pi*R*R).denominator),R); assert su**2<=pi
 C=8*pi*su*lo
 print(vals,'B_star lower',lo.numerator*10**15//lo.denominator/10**15,
       'physical lower',C.numerator*10**15//C.denominator/10**15)
