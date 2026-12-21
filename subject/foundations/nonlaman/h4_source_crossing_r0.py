from fractions import Fraction as F
from math import comb, factorial
def mul(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,u in enumerate(a):
  for j,v in enumerate(b): c[i+j]+=u*v
 return c
def scale(a,b): return [v*b for v in a]
def add(a,b):
 return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))]
def fall(m,j):
 n=1
 for i in range(j): n*=m-i
 return n
P=[scale([-3200,3840,9107,-5526,-6885,3780],F(1,96)),
   scale([-3200,3840,-1033,3942,-4905,1512],F(1,48)),
   [0,0]+scale(mul([109,-135,36],[-5,3]),F(1,24)),
   [0,0]+scale(mul([-5,3],[-5,3]),F(-1,12))]
def pm(m):
 ans=[]
 for j,p in enumerate(P): ans=add(ans,scale(p,fall(m,j)))
 return ans
def bern(a):
 return [sum(a[i]*F(comb(k,i),comb(5,i)) for i in range(k+1)) for k in range(6)]
assert max(bern(pm(5)))<0
assert max(bern(add(pm(6),scale(pm(5),-1))))<0
print('Bernstein maxima:',max(bern(pm(5))),max(bern(add(pm(6),scale(pm(5),-1)))))
N=64; M=48; q=F(3,7); assert q*F(N+3,N+2)**2<F(1,2)
E=2*(N+2)**2*q**(N+1)
B=[];w=[F(3,7),F(-6,7)];power=[F(1)];bc=F(1)
for n in range(N+1):
 B=add(B,scale(power,bc));power=mul(power,w);bc*=F(-3,2)-n;bc/=n+1
a=[F(comb(2*n,n),4**n) for n in range(M+6+N)]
L=[sum(v*a[i+k] for i,v in enumerate(B)) for k in range(M+6)]
mom=[]
for m in range(M+1):
 p=pm(m); mean=sum(c*L[m+k] for k,c in enumerate(p)); err=sum(abs(c) for c in p)*E
 mom.append((mean,err))
for m,(mean,err) in enumerate(mom[:5]):
 assert (mean-err>0) if m<3 else (mean+err<0)
 print('signed moment',m,float(mean-err),float(mean+err))
# Each polynomial P_j has coefficient l1 norm less than 500. For m>=1,
# |P_m(x)| <= 2000(m+1)^3. Also (1+w)^(-3/2) <= (7/4)^(3/2) < 3.
assert all(sum(abs(c) for c in p)<500 for p in P)
assert F(7,4)**3<9
def certify(beta):
 assert 0<=beta<=2
 u=F(3,2)*beta
 means=sum(v*u**m/(factorial(m)*(m+1)) for m,(v,e) in enumerate(mom))
 uncertainty=sum(e*u**m/(factorial(m)*(m+1)) for m,(v,e) in enumerate(mom))
 assert F(3,M+2)*F(M+3,M+2)**3<F(1,2)
 uncertainty+=12000*(M+2)**3*F(3)**(M+1)/factorial(M+1)
 lo,hi=[F(4,49)*v for v in (means-uncertainty,means+uncertainty)]
 print('beta bracket endpoint:',beta,float(lo),float(hi))
 return lo,hi
left,right=F(1781791855968,10**12),F(1781791855969,10**12)
lo,_=certify(left);_,hi=certify(right)
assert lo>0 and hi<0
print('Unique strictly positive root isolated:',left,right)