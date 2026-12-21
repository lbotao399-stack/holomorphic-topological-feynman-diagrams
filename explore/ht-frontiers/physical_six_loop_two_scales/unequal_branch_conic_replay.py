
from fractions import Fraction as F
from htk.linalg import inverse
def impedance(W):
 # vertex order: three ports 0,1,2; leaves 3,4. Ground port 1.
 vids=[0,2,3,4];I={v:i for i,v in enumerate(vids)}
 L=[[F(0) for v in vids] for w in vids]
 tot=sum(W);t=[F(x,tot) for x in W]
 E=[(i,j) for i in (0,1,2) for j in (3,4)]
 for (i,j),te in zip(E,t):
  c=1/te
  for v,w in [(i,i),(j,j)]:
   if v in I:L[I[v]][I[w]]+=c
  if i in I and j in I:L[I[i]][I[j]]-=c;L[I[j]][I[i]]-=c
 Li=inverse(L)
 return [r[:2] for r in Li[:2]]
def det2(A):return A[0][0]*A[1][1]-A[0][1]*A[1][0]
A=impedance([1,2,3,4,5,6]);B=impedance([2,3,5,7,11,13])
a=det2(A);c=det2(B);b=det2([[u+v for u,v in zip(r,s)] for r,s in zip(A,B)])-a-c
s0=-B[0][0]/A[0][0]
print('ZA',A,'ZB',B)
print('Q coefficients',a,b,c,'s0',s0,'Q(s0)',a*s0*s0+b*s0+c)
assert a>0 and b>0 and c>0 and a*s0*s0+b*s0+c<0

