from math import isqrt, comb, factorial
def ceil2(x):
    y=isqrt(x)
    return y+int(y*y!=x)
E,n,h=7,4,3
B=3+8*n*(E-1)
H=8*E*h*comb(E,h)
C=(2**E*factorial(E)*2**h*comb(E-1,h)*factorial(h)*H**h
   *(2*ceil2(n)*(n+E))**E*2**E*(1+ceil2(2*E)**E)
   *3**n*ceil2(24*ceil2(E*n))*2**(E-1)
   *(2*ceil2(B))**(E-1)*ceil2(ceil2(4*B))**3)
assert (H,B)==(5880,195)
assert C==545904967536138813859355098981321363722470424576000000
assert C<10**54 and 18*10**54<10**56
print(C)
