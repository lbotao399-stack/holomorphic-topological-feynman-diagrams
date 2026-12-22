from fractions import Fraction as Q
from math import comb

p=Q(5,2)
# Normalized retained beta polynomial: derivative and two endpoint values.
P=[Q(1),Q(5,2),Q(35,8)]
dP=[P[1],2*P[2],0]
assert [dP[i]-(dP[i-1] if i else 0)-p*P[i]
        for i in range(3)]==[0,0,-Q(315,16)]
assert P[0]==1  # tail at z=0 is one; (1-z)^p gives zero at z=1
# Geometric shift and split intervals from frozen directed constants.
A0,A1=map(Q,('0.60007860','0.60007965'))
B0,B1=map(Q,('0.50208179','0.50208250'))
b0,b1=map(Q,('0.773093364','0.773093378'))
chi0,chi1=Q(499929,10**6),Q(499932,10**6)
assert chi0<A0/(4*B1*b1*b1)<A1/(4*B0*b0*b0)<chi1
k0,k1=map(Q,('1.2578167','1.2578214'))
assert Q('1.257638')<2*chi0*k0<2*chi1*k1<Q('1.257651')
# Forward stencils: exact cancellation of background Taylor jets and noise norm.
for n in (4,5):
    w=[(-1)**(n-j)*comb(n,j) for j in range(n+1)]
    assert [sum(wj*j**k for j,wj in enumerate(w)) for k in range(n)]==[0]*n
    assert sum(abs(wj) for wj in w)==2**n
    assert (-1)**n*w[0]==1
# Strong-model scale: 3 starts c0-i*rho, step 4*rho, with |c-c0|≤rho/4.
for i in (1,2,3):
    assert i-Q(1,4)>0
    assert i+Q(1,4)-4<0
assert 5*4-1+Q(1,4)==Q(77,4)  # farther probes stay within 20*rho
# Endpoint/residue balance, and matching indistinguishable-pair exponents.
alpha=1/(p+2)  # rho=eta^alpha balances rho^3 and eta*rho^(1-p)
assert 3*alpha==1+(1-p)*alpha==Q(2,3)
assert 2*alpha==Q(4,9)
assert 1/(1+(p-1)/3)==Q(2,3)  # endpoint smoothing width delta^(1/3)
assert 1/(1+p/2)==Q(4,9)      # residue smoothing width sqrt(epsilon)
# Exact elementary smoothing profiles used in the lower bound.
# chi(s)=10s^3-15s^4+6s^5, 0<=s<=1; chi' = 30 s^2(1-s)^2.
co=[0,0,0,10,-15,6]
def jet(coeff,x,k):
    return sum(c*comb(i,k)*x**(i-k) for i,c in enumerate(coeff) if i>=k)
assert [jet(co,0,k) for k in range(3)]==[0,0,0]
assert [jet(co,1,k) for k in range(3)]==[1,0,0]
assert [i*co[i] for i in range(1,6)]==[0,0,30,-60,30]
assert Q(30,16)<2  # chi'≤30/16 from s(1-s)≤1/4
bump=[1,0,-3,0,3,0,-1]
assert all(jet(bump,x,k)==0 for x in (-1,1) for k in range(3))
assert jet(bump,0,0)==1
print("PASS exact cutoff beta profile, shear split brackets, and noisy spectroscopy exponents")
