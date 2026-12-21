import sympy as s
from math import gcd
from fractions import Fraction as Q
def f(n,j,A,B):
 return 15*j*A**3-(6*j+15*n)*A*A*B+(-9*j+6*n)*A*B*B+9*n*B**3+A*(19*j**3-10*j*j*n-61*j*n*n+52*n**3)+B*(33*j*j*n-42*j*n*n+9*n**3)
def jet(n,j,A,B,D,E):
 u=n*D+A*E;v=j*D+B*E
 return 2*(u*f(j,n,B,A)-v*f(n,j,A,B))/(27*(j-n)**2*(A*j-B*n))
checks=0
for sig in [-1,1]:
 for N in range(1,20):
  for M in range(-15,16):
   for L in range(-15,16):
    if gcd(N,M)!=1 or gcd(N,L)!=1 or M==sig*L:continue
    th=Q(M+sig*L,2*N)
    if abs(th)>Q(1,2):continue
    check=Q(2)*th*N
    assert check.denominator==1
    # Reflection in primitive perpendicular source family.
    ur,vr=-M+2*th*N,-N
    assert ur.denominator==1 and sig*N*ur+L*vr==0
    if th and abs(th)<Q(1,2):assert M*L!=0 and M*M!=L*L
    H=Q(2); L0=th*th+H*H
    for uu,vv in ((uu,vv) for uu in range(-3,4) for vv in range(-3,4) if vv):
     ll=(uu+vv*th)**2+vv**2*H*H
     assert ll>=L0
     if 0<abs(th)<Q(1,2) and ll==L0:assert uu==0 and abs(vv)==1
    checks+=1
E=jet(-2,1,Q(-47,8),Q(-49,8),Q(864,145),Q(-72,145))
O=jet(2,1,Q(-47,8),Q(49,8),Q(6,145),Q(-72,145))
assert E==Q(3328,145)
assert O!=0
print('primitive geometry and branch-reflection cases',checks,'E/O next S2',E,O)
