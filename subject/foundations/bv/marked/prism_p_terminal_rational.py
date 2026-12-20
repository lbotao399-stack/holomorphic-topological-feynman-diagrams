from fractions import Fraction as Q
from math import comb

A=[-Q(9833,151200),Q(2527,720),-Q(479,96),-Q(2843,5400)]
B=[Q(7,512),-Q(35,96),Q(785,1536),Q(599,11520)]
M=[(Q(2,63),Q(1,560)),(-Q(553,6075),Q(473,45360)),(-Q(29594,259875),Q(289,23760)),(-Q(1609313,14189175),Q(3677,308880)),(-Q(3255598,30405375),Q(17227,1544400))]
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

assert valbounds(A[3],B[3])[1]<0
assert valbounds(2*A[2]+6*A[3],2*B[2]+6*B[3])[0]>0
assert valbounds(A[1]+2*A[2]+3*A[3],B[1]+2*B[2]+3*B[3])[1]<0
assert valbounds(*P(1))[0]>0
print('EXACT_P_MOMENTS_AND_STRICT_POSITIVITY',M,flush=True)
