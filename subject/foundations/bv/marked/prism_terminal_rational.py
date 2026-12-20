from fractions import Fraction as Q
from math import comb
A=[-Q(803,7560), Q(35,72), Q(307,72), -Q(13829,1080)]
B=[ Q(79,5760), -Q(7,128), -Q(499,1152), Q(7483,5760)]
M=[
 (-Q(58,63),Q(17,180)),
 (-Q(6394,8505),Q(863,11340)),
 (-Q(100118,155925),Q(5783,89100)),
 (-Q(316990,567567),Q(10169,180180)),
 (-Q(2999554,6081075),Q(57731,1158300)),
]
def moment(n):
 return tuple(sum(p[j]/(2*(n+j)+1) for j in range(4)) for p in (A,B))
for n,m in enumerate(M):assert moment(n)==m
def atan_bounds(x,n):
 q=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
 r=q+(-1)**n*x**(2*n+1)/(2*n+1)
 return min(q,r),max(q,r)
l,h=atan_bounds(Q(1,5),13); l1,h1=atan_bounds(Q(1,239),13)
pi_low=16*l-4*h1; pi_hi=16*h-4*l1
assert 0<pi_low<pi_hi
lo,hi=pi_low*pi_low,pi_hi*pi_hi
def valbounds(a,b):return (a+b*lo,a+b*hi) if b>=0 else (a+b*hi,a+b*lo)
def P(t):return tuple(sum(q[j]*t**(2*j) for j in range(4)) for q in (A,B))
assert valbounds(*P(0))[0]>0
assert valbounds(*P(1))[1]<0
assert valbounds(A[1],B[1])[1]<0
assert valbounds(A[3],B[3])[0]>0
assert valbounds(*moment(1))[1]<0
assert valbounds(*P(Q(7299,10000)))[0]>0>valbounds(*P(Q(73,100)))[1]
base=((0,1),(0,2),(0,3),(1,2),(1,4),(2,5),(3,4),(3,5),(4,5))
for k in range(15):
 ears=tuple(e for i in range(6,6+k) for e in ((2,i),(5,i)))
 E=tuple(sorted(base+ears))
 p=[E.index(e) for e in base+ears]
 inv=sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
 assert inv==3*k+comb(k,2)
assert tuple(-2*x for x in M[1])==(Q(12788,8505),-Q(863,5670))
print('EXACT_GRAM_FIVE_MOMENTS_AND_FAMILY_SIGNS',M,flush=True)
