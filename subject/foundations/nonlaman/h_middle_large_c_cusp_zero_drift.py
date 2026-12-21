from fractions import Fraction as F
from math import comb,factorial
import sympy as s
z,m=s.symbols('z m')
D=407+334*m-20*m*(m-1)-8*m*(m-1)*(m-2)
C=-128-256*m
p=lambda m:-32*m**5-48*m**4+336*m**3+760*m*m+686*m+197
assert s.expand(D*(2*m+1)*(2*m+3)+4*(m+1)*(m+2)*C-p(m))==0
assert all(p(k)>0 for k in range(4))
assert all(v<0 for v in s.Poly(p(z+4),z).all_coeffs())
g=lambda m:F(comb(2*m,m),4**m)*F(p(m),384*(m+1)**2*(m+2)*factorial(m))
W1=[{0:F(-256,64),1:F(128,64),2:F(1670,64),3:F(-1263,64)},
    {1:F(-768,64),2:F(384,64),3:F(474,64),4:F(27,64)},
    {4:F(-306,64),5:F(261,64)},{5:F(-54,64),6:F(27,64)}]
assert sum(sum(abs(v) for v in W.values()) for W in W1)<200
assert sum(map(abs,s.Poly(p(m),m).all_coeffs()))<2304
def f(m):
 val=F(0)
 for j in range(min(3,m)+1):
  a=1
  for k in range(j):a*=m-k
  for d,v in W1[j].items():
   n=d+m-j
   val+=v*F(2,3)**j*a*F(comb(2*n,n),4**n)
 return val/((m+1)*factorial(m))
N=64
# |g_m| <= 6(m+1)^2/m!; |f_m| <= 200(m+1)^2/m!.
# Differentiating g may add a factor m. On 1<=xi<=4 both tails use the same denominator/factorial ratio.
assert F(4,N+2)*F(N+3,N+2)**3<F(1,2)
M=lambda K,d: 2*K*(N+2)**d*F(4)**(N+1)/factorial(N+1)
L,H=F(3649063442549,1099511627776),F(1824531721275,549755813888)
assert 1<L<H<4 and H-L==F(1,2**40)
def bracket(V,l,h,t):
 box=[sorted([c*l**k,c*h**k]) for k,c in enumerate(V)]
 return sum(x[0] for x in box)-t,sum(x[1] for x in box)+t
assert bracket([g(k) for k in range(N+1)],L,L,M(6,2))[0]>0
assert bracket([g(k) for k in range(N+1)],H,H,M(6,2))[1]<0
flo,fhi=bracket([f(k) for k in range(N+1)],L,H,M(200,2))
glo,ghi=bracket([k*g(k) for k in range(1,N+1)],L,H,M(6,3))
assert F(-224,100)<flo<=fhi<F(-223,100)
assert F(-303,100)<glo<=ghi<F(-302,100)
ratio=sorted(-a/b for a in (flo,fhi) for b in (glo,ghi))
assert F(-741,1000)<ratio[0]<ratio[-1]<F(-739,1000)
print('unique cusp root bracket',L,H, 'and exact pin drift in (-.741,-.739)')

