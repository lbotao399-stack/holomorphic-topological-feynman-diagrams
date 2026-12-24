from fractions import Fraction as F
from math import factorial,isqrt
pi=(F('3.141592653589793238462643383279'),F('3.141592653589793238462643383280'))
def atani(x,n):
 y=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(n))
 z=y+(-1)**n*x**(2*n+1)/(2*n+1)
 return min(y,z),max(y,z)
a,b=atani(F(1,5),24); c,d=atani(F(1,239),12)
assert pi[0]<16*a-4*d and 16*b-4*c<pi[1]
D=10**32
def sqlo(x):
 n=isqrt((x.numerator*D*D)//x.denominator)
 return F(n,D)
def sqhi(x):
 return sqlo(x)+F(1,D)
def mul(a,b):
 z=[i*j for i in a for j in b];return min(z),max(z)
def renclose(x):
 n=24
 aa=sum((-x)**k/F(factorial(k)*(2*k+1)) for k in range(n))
 bb=aa+x**n/F(factorial(n)*(2*n+1))
 alo,ahi=min(aa,bb),max(aa,bb)
 elo=sum(x**k/F(factorial(k)) for k in range(n))
 ehi=elo+x**n/F(factorial(n))/(1-x/F(n+1))
 lo=(x+F(1,2))*alo-sqhi(pi[1]*x)/2
 hi=(x+F(1,2))*ahi-sqlo(pi[0]*x)/2
 p,q=mul((elo,ehi),(lo,hi))
 return F(1,2)+p,F(1,2)+q
bounds={
 '.9':('1.070','1.071'),
 '.98':('1.122','1.123'),
 '1.02':('1.150','1.151'),
 '1.1':('1.208','1.209'),
 '.995':('1.13266','1.13267'),
 '.997':('1.13403','1.13405')
}
for x,(l,h) in bounds.items():
 a,b=renclose(F(x))
 assert F(l)<a<=b<F(h)
 print(x,l,h)
T=F(9,7)
V=F(4,10**7);DV=2*V
def dr(b):return F(1,3)+4*b/15-1/(4*b*b)
upper=F('1.151')*F('1.209')
assert (T+F('1.122')*dr(F('.9'))-upper)/45>F(1,250)+DV
assert (T+F('1.070')*dr(F('.98'))-upper)/45>F(1,250)+DV
assert (T-F('1.151')*F('1.071'))/45>F(1,1000)+V
assert (F('1.122')*F('1.208')-T)/45>F(1,1000)+V
assert (T-F('1.13267')**2)/45>V and (F('1.13403')**2-T)/45>V
print('directed width ratios, uniform finite rectangle margins and strict diagonal bracket passed')
