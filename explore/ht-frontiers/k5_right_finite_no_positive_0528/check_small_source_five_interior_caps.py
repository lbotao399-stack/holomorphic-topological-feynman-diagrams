from fractions import Fraction as Q
U=lambda z:(35*z-21*z**5+10*z**7)/24
g=lambda z:z*(1-z*z)**3
nodes=[Q(i,6) for i in range(1,6)]
M=[[Q(1),U(z),g(z),g(z)*z*z,g(z)*z**4] for z in nodes]
d=Q(1)
for j in range(5):
 p=M[j][j]
 assert p
 d*=p
 for i in range(j+1,5):
  a=M[i][j]/p
  for k in range(j,5):
   M[i][k]-=a*M[j][k]
assert d==-Q(1289686868225,148074416822550528)
assert [(1-z)/(1+z) for z in nodes]==[Q(5,7),Q(1,2),Q(1,3),Q(1,5),Q(1,11)]
print("PASS exact all-interior five-raw-cap affine normalization")
