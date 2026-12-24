import json,sys
from fractions import Fraction as F
from math import comb
D=[tuple(map(F,x)) for x in json.load(open(sys.argv[1]))['coefficients']]
assert [1 if l>0 else -1 if h<0 else 0 for l,h in D]==[-1,1,1,1,-1,-1,1,-1]
M=[F(1)]+[F(0)]*7
for _ in range(4): M=[sum(comb(k,j)*M[j]/(k-j+1) for j in range(k+1)) for k in range(8)]
def bern(C,l,r):
 n=len(C)-1
 o=[]
 for i in range(n+1):
  weights=[sum(F(comb(k,h)*comb(i,h),comb(n,h))*l**(k-h)*(r-l)**h for h in range(min(k,i)+1)) for k in range(n+1)]
  o.append(tuple(sum(w*c[j] for w,c in zip(weights,C)) for j in (0,1)))
 return min(x[0] for x in o),max(x[1] for x in o)
def positive(C,l,r,depth=12):
 if bern(C,l,r)[0]>0:return 1
 assert depth
 m=(l+r)/2
 return positive(C,l,m,depth-1)+positive(C,m,r,depth-1)
for tag,C,hi in [('pure',D,(10,12)),('boundary',[(l*M[k]/2**k,h*M[k]/2**k) for k,(l,h) in enumerate(D)],('7.7','8.2'))]:
 l,r=F('0.00196'),F('0.00198')
 assert bern(C,l,l)[1]<0<bern(C,r,r)[0]
 assert bern([((j+1)*x,(j+1)*y) for j,(x,y) in enumerate(C[1:])],F(0),r)[0]>0
 cells=positive(C,r,F(6))
 z=F(6)
 assert -C[6][0]-2*C[5][0]/z-3*C[4][0]/z**2-7*C[0][0]/z**6<0
 h,k=map(F,hi)
 assert bern(C,h,h)[0]>0>bern(C,k,k)[1]
 print(tag,'two simple positive roots',str(l),str(r),str(h),str(k),'positive cells',cells)
# For large reciprocal gauge, the source polynomial is strictly negative
# coefficient by coefficient. Retain only the positive lower pure terms.
for y in map(F,[9,10,12,16]):
 U=[sum(max(F(0),D[j][1])*comb(j,k)*M[j-k]/2**(j-k)*y**(j-7) for j in range(k,7))+D[7][1]*comb(7,k)*M[7-k]/2**(7-k) for k in range(8)]
 if max(U)<0:
  print('zero-free for every reciprocal gauge y >=',y)
  break
else: raise AssertionError('no zero-free exterior')
