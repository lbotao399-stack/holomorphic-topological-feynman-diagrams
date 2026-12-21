from fractions import Fraction as F
from pathlib import Path
import json,sys
D=json.loads(Path(sys.argv[1]).read_text())
aL,aU,eL,eU=(list(map(F,D[k])) for k in ('aL','aU','eL','eU'))
A=F(D['A'])
X=F(1773,1000)*F(45,112)*F(22,7)
assert F(1773,1000)**2>F(22,7)
def per_mode(k):
    b=k-F(1,2)
    return F(9,32)*F(8,15)*X/120*(k+1)**5*(F(40,(2*k+1)*(2*k+3))/b**6+F(60,2*k+1)/b**7)
def cap(N,M=256):
    return sum(per_mode(k) for k in range(N,M))+X/40*(F(M+1)/(M-F(1,2)))**5/(M-1)**2
p={0:1,2:5,4:-5,6:-1}
avg=sum(F(v,4)*sum(F(w,i+j+1) for i,w in p.items()) for j,v in [(0,1),(2,2),(4,1)])/sum(F(w,i+1) for i,w in p.items())
assert avg==F(76,165)
def b(k,side):
    m=F(k)-F(1,2)
    q=F(4,9)*avg if side>0 else F(5,9)
    return q*F(9,32)*F(8,15)*X/120*(k+1)**5*(F(40,(2*k+1)*(2*k+3))/m**6*(2*m+1)/(2*m+7)+F(60,2*k+1)/m**7*(2*m+1)/(2*m+8))

cap_tail=cap
from math import comb
rho=F(201,250)
def J0(k):
    return F(comb(2*k,k)//(k+1),4**(k+1))  # J_k(0)/pi
cc=[F(1,2)]
for l in range(1,24): cc.append(cc[-1]*F(2*l-1,2*l+2))
def J(k,m):
    u=J0(k)-sum(c*m**l*J0(k+l) for l,c in enumerate(cc,1))
    return u-(1-sum(cc))*m**25*J0(k+25),u
r=[]
for i in range(128):
    l=F(i,128);u=F(i+1,128)
    j1=J(1,u)[0];j3=J(3,u)[0]; assert j1>0 and j3>0
    r.append(J(2,l)[1]**2/(j1*j3))
assert max(r)<rho
n=6
def make(side,t):
    z=[F(0)]*6
    z[side:side+3]=[-t,F(1),-rho/(4*t)]
    return z
rows=[
 ([1,1,0,0,0,0],F('.027521385661266259')),
 ([0,0,0,5,1,1],sum(map(F,['.036867173661350','.00302209298225','.000385870014534']))),
 ([0,0,1,0,0,1],aU[3]),
 (make(0,F('.095')),F(0)),
 (make(3,F('.110')),F(0)),
 (make(3,F('.115')),F(0))]
g=[31,242,0,31,242,0]
# Exact nonnegative dual: solve the transposed supplier matrix.
M=[[F(rows[j][0][i]) for j in range(n)]+[F(g[i])] for i in range(n)]
for i in range(n):
    j=next(j for j in range(i,n) if M[j][i]); M[i],M[j]=M[j],M[i]
    d=M[i][i];M[i]=[x/d for x in M[i]]
    for j in range(n):
        if i!=j:
            d=M[j][i];M[j]=[u-d*v for u,v in zip(M[j],M[i])]
du=[r[-1] for r in M]
assert min(du)>0 and all(sum(d*row[i] for d,(row,b) in zip(du,rows))==g[i] for i in range(n))
# Outward ceiling on whole A3 imported exactly above.
cap=sum(d*b for d,(row,b) in zip(du,rows))
assert cap<F('2.427793')
w=lambda k:F((k+1)**5,120)
L=w(0)*(aL[0]-eU[0])+sum(max(w(k)*(aL[k]-eU[k]),-b(k,-1)) for k in range(1,7))-cap_tail(7)
U=(A-sum(aL[3:])+cap)/120-sum(w(k)*eL[k] for k in range(3))+sum(b(k,1) for k in range(3,7))+cap_tail(7)
assert L>F('-.227850') and U<F('.024599')
print('exact beta covariance ceiling',float(max(r)))
print('exact archive-complement joint dual objective',float(cap))
print('actual whole regular interval',float(L),float(U))
