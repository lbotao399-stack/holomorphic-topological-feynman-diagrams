from fractions import Fraction as F
from math import factorial
S=2**60; N=256; Y=40
def fix(q):
 q=F(q)*S
 return q.numerator//q.denominator,-((-q.numerator)//q.denominator)
def times(a,b):
 return a[0]*b[0]//S,-((-a[1]*b[1])//S)
x=F(1,N); a=sum((-x)**k/factorial(k) for k in range(10)); b=a+x**10/factorial(10)
fac=fix(a)[0],fix(b)[1]; ex=[(S,S)]
for i in range(Y*N):ex.append(times(ex[-1],fac))
def momento(r,k):
 rr=r*r*N*N; nk=N**k
 f=[]
 for i in range(Y*N+1):
  num=i**k*rr*S; den=nk*(rr+10000*i*i)
  f.append((num//den,-((-num)//den)))
 lo=sum(times(f[i],ex[i+1])[0] for i in range(Y*N))
 hi=sum(times(f[i+1],ex[i])[1] for i in range(Y*N))
 tail=F(ex[-1][1],S)*factorial(k)*sum(F(Y**j,factorial(j)) for j in range(k+1))
 return F(lo,N*S),F(hi,N*S)+tail
j={r:[momento(r,k) for k in [4,5]] for r in range(310,401)}
worst=(F(0),0)
for r in range(310,400):
 R=F(r,100)
 j4lo=j[r][0][0]; j4hi=j[r+1][0][1]
 j5lo=j[r][1][0]; j5hi=j[r+1][1][1]
 assert j5lo/j4hi>2
 n=-8+2*j5hi/R**2
 assert n<0
 a=1+n/j4hi
 b=(j5hi/j4lo-2)/R
 u=a+b*b/4
 worst=max(worst,(u,r))
assert worst[0]<1
assert F(60,36)+3*F(4-16,16+30)<1
print("90 exact outward interval cells on [3.10,4.00], worst derivative discriminant upper",float(worst[0]),"at",worst[1]/100)
print("For R>=4 Jensen/Cauchy upper starts at",float(F(60,36)+3*F(4-16,16+30)),"and decreases.")
