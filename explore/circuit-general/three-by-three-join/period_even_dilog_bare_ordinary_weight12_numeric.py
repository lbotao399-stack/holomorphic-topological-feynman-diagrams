#!/usr/bin/env python3
"""High precision numerical controls for ordinary MZVs in the weight-12 answer."""
from functools import lru_cache
import mpmath as mp

def endpoint_mzvs(indices, digits=48, N=180):
    mp.mp.dps=digits
    Z=mp.mpf(0);O=mp.mpf(1);T=mp.mpf('0.5');L=mp.log(T)
    @lru_cache(None)
    def powers(w):
        if not w:return [(O,)]+[(Z,)]*N
        W=powers(w[1:])
        p=len(w)
        out=[];old=[Z]*(p+1)
        for n in range(N+1):
            if w[0]==0:
                src=list(W[n])+[Z]*(p+1-len(W[n]))
            else:
                old=[(old[j]-(W[n-1][j] if j<len(W[n-1]) else Z))/w[0] for j in range(p+1)] if n else old
                src=old
            q=[Z]*(p+1)
            if n:
                for j in range(p,-1,-1):q[j]=(src[j]-(j+1)*(q[j+1] if j<p else Z))/n
            else:
                for j in range(p):q[j+1]=src[j]/(j+1)
            out.append(tuple(q))
        return out
    @lru_cache(None)
    def half(w):
        return sum(T**n*sum(c*L**j for j,c in enumerate(P)) for n,P in enumerate(powers(w)))
    @lru_cache(None)
    def atone(w):
        return sum((-1)**i*half(tuple(1-a for a in w[:i][::-1]))*half(w[i:]) for i in range(len(w)+1))
    assert abs(atone((0,1))+mp.zeta(2))<mp.mpf(10)**(-digits+3)
    return [(-1)**len(ns)*atone(tuple(x for n in ns for x in (0,)*(n-1)+(1,))) for ns in indices]

from fractions import Fraction as F
I=[(2,2,2,2,2,2),(2,2,2,3,3),(2,2,3,2,3),(2,2,3,3,2),(2,3,2,2,3),(2,3,2,3,2),(2,3,3,2,2),(3,2,2,2,3),(3,2,2,3,2),(3,2,3,2,2),(3,3,2,2,2),(3,3,3,3)]
c=list(map(F,'297331103442275238150144/1287665594233025 -5774425941181612032/1051155587129 -156033553916051693568/7358089109903 -4712711254341967872/325579164155 -669678372963491033088/36790445549515 -862246286539104946176/36790445549515 -87761989865490573312/7358089109903 -24265953408627002880/7358089109903 -99861017151176598528/7358089109903 -428390730106376666112/36790445549515 -14389723838937655296/7358089109903 0'.split()))
for digits,N in [(48,180),(55,205)]:
 v=endpoint_mzvs(I,digits,N)
 print(mp.fsum(mp.mpf(a.numerator)/a.denominator*b for a,b in zip(c,v)),flush=True)

z=mp.zeta
z53,z73,z93,z6411=endpoint_mzvs([(5,3),(7,3),(9,3),(6,4,1,1)],55,205)
v=mp.fsum([mp.mpf(22327727760)/691*z(12),-20736000*z(2)*z(3)*z(7),-7257600*z(2)*z(5)**2,-6220800*z(2)*z73,
414720*z(2)**2*z(3)*z(5),-1244160*z(2)**2*z53,mp.mpf(7464960)/7*z(2)**3*z(3)**2,23067360*z(3)*z(9),
-172800*z(3)**4,-13031280*z(5)*z(7),2073600*z6411,8536320*z93])
expected=mp.mpf('-705.9753773105784292288619934667665904189154073723515')
assert abs(v-expected)<mp.mpf('1e-45')
print('Compact expression:',v)
