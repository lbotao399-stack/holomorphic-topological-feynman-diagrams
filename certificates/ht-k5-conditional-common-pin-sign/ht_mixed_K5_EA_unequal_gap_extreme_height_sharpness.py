from fractions import Fraction as F
from math import isqrt
def c(z):return (z+1/z)/2
def s(z):return (z-1/z)/2
def scores(p,q):
    m=[F(1),p,p*q];out=[]
    for i,j,k in [(0,1,2),(1,0,2),(2,0,1)]:
        X=m[i]**2/(m[j]*m[k]); Y=m[k]/m[j]
        out.append(c(Y**3)-c(X)*c(Y**2))
    return out
def sharp(p,q):
    u,v,w=scores(p,q)
    assert u<0<v and w<0
    return v*s(p*q)+u*c(q)+w*c(p)
assert sharp(F(11,10),F(9,8))==F(-115909702955569,5246135009280000)
assert sharp(F(6,5),F(5,4))==F(17329,5760000)
def root(x):
    den=10**8
    a=F(isqrt(x.numerator*den**2//x.denominator),den)
    return a,a+F(1,den)
p,q=F(11,10),F(7,5)
u,v,w=scores(p,q)
assert u>0 and v>0 and w<0
N=-w
La=root(c(q*q)-1);Lb=root(c((p*q)**2)-1)
Ha=root(s(q*q));Hb=root(s((p*q)**2))
z=u*La[0]+v*Lb[0]
z_hi=u*La[1]+v*Lb[1]
R0=root(c(p*p));R1=root(c(p*p)+1)
assert z_hi-N*R1[0]<0  # independent extreme certificate indeed fails
assert z-N*R0[1]>F(1,10)
assert z+min(u*(Ha[0]-La[1]),v*(Hb[0]-Lb[1]))-N*R1[1]>F(3,100)
assert u*c(q)+w*c(p)<0  # linked threshold also fails
print("simultaneous sharp margins and one-negative tradeoff checks passed")
