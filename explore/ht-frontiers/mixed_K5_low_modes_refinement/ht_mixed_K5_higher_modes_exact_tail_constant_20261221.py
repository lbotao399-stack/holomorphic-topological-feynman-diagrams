"""Exact rational bounds for the true fixed-period leading high-mode tail."""
from fractions import Fraction as F
from math import isqrt
from argparse import ArgumentParser
p=ArgumentParser();p.add_argument('N',nargs='?',type=int,default=128);N=p.parse_args().N
assert 1<=N<=2048
def A(n): return F(1,2*n+1)+F(5,2*n+3)-F(5,2*n+5)-F(1,2*n+7)
B=sum((F(1) if j%2==0 else -F(1))*a*F(2,2*j+3)
      for j,a in enumerate((1,3,3,1)))
assert B==F(32,315)
s=A(0)*B
w=F(1,2); sw=F(0)
for n in range(1,N+1):
 B*=F(2*n+6,2*n+9) # B(n+3/2,...) is not used: advance b only
 s-=w*A(n)*B;sw+=w
 w*=F(2*n-1,2*n+2)
B*=F(2*N+8,2*N+11)
rem=(1-sw)*A(N+1)*B
assert 0<s-rem<s
# Independent elementary Fermi collision star normalisation identity.
star_no_pi=(F(3,8)*(F(4,3)+3*F(4,15))+F(1,8)*F(16,15))/128
assert star_no_pi==F(7,960)
D=10**60; P0=F('3.141592653589793');P1=F('3.141592653589794')
rt0,rt1=[isqrt(P.numerator*D*D//P.denominator) for P in (P0,P1)]
L=F(7,10)*F(rt0,D)*(s-rem)
U=F(7,10)*F(rt1+1,D)*s
def out(x,up):
 scale=10**18;n=x.numerator*scale
 k=-((-n)//x.denominator) if up else n//x.denominator
 return f'{k//scale}.{k%scale:018d}'
print(f'N={N}  K^5 R_K limiting constant in [{out(L,0)},{out(U,1)}]')
print('rational compact integral truncation error upper',out(rem,1))
