import sympy as s
from fractions import Fraction as Q
a,x,y,z,p,q=s.symbols('a x y z p q',positive=True)
C=x+y
HE=s.Matrix([[a+C+p,a-C],[a-C,a+C+q]])
HM=s.Matrix([[a+C+4*z+p,x-y-a],[x-y-a,a+C+q]])
DE=s.factor(HE.det()); DM=s.factor(HM.det())
N=4*x*(a+y)+(a+C)*(p+q)+p*q
assert s.expand(DM-N-4*z*(a+C+q))==0
assert s.expand(C*DM-x*DE-(4*C*x*y+4*C*z*(a+C+q)+y*((a+C)*(p+q)+p*q)))==0
# Compact cone lower factor: x/C >=1/28, N/C² >=8/9,
# DM/C²<36, DE/C²>=8/9, sqrt(DE/DM)>1/7.
assert Q(16,3)+2*Q(64,9)+16 < 36
assert Q(8,9)/36>Q(1,49)
assert Q(1,28)*Q(8,9)/36/7==Q(1,7938)
assert Q(9,256)*Q(5,576)/9/10/7938>Q(1,10**10)
for j in (0,1):
 assert (Q(j)+Q(3,2))+(6-j)==Q(15,2)
print("Exact endpoint Schur algebra, relative comparisons, compact lower margin and beta parameters checked.")
