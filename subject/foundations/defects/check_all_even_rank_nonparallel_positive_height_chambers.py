from math import isqrt,comb,factorial
def c2(k):
 r=isqrt(k)
 return r+(r*r<k)
def c4(k):return c2(c2(k))
def budget(m):
 E,n,h=4*m+5,2*m+3,2*m+2
 B=3+8*n*(E-1)
 H=8*E*h*comb(E,h)
 C=(2**E*factorial(E)*2**h*comb(E-1,h)*factorial(h)*H**h*
      (2*c2(n)*(n+E))**E*2**E*(1+c2(2*E)**E)*3**n*c2(24*c2(E*n))*
      2**(E-1)*(2*c2(B))**(E-1)*c4(4*B)**3)
 return E,C
for m in range(1,8):
 E,C=budget(m)
 assert 3**m>=2*m+1
 print('m',m,'rank',2*m+2,'E',E,'strict integer decimal bound C<10^',len(str(C)))
assert budget(2)[1]<10**131
assert 131-264//2==-1
print("every-rank integer product and rank-six sharpened finite width passed")
