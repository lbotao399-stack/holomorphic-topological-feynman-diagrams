
# Run separately from the modular program so QQ arithmetic is explicit.
import numpy as np
import sympy as s
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
Q=s.QQ; R,x=ring('x',Q)
import sys
H=int(sys.argv[1]) if len(sys.argv)>1 else 25
N=14
HASH={16:'2d05abe81fb5bc9aa05e87ff8e5e36ee29499718a0d98a9aecfab40bba0d71d3',25:'b58a6cf22443757c90b826d066c304efc94d92b5af75bf789dc04be8dc495c3a',36:'35e5f0fe94080652d2fa361e87f2b081ac5e5c3a4b8e439f2ac1bbd341066566'}
assert H in HASH
def arr(x):return np.array(x,dtype=object)
def matinv(M):return arr(DomainMatrix([[Q(v) for v in row] for row in M],(len(M),len(M)),Q).inv().to_list())
VI=matinv([[i**j for j in range(5)] for i in range(5)])
I=np.eye(5,dtype=int).astype(object)
def data(h,k):
 gs=[R(k-b-c+(h+b*c)*x-k*h*x*x) for b,c in ((2,3),(1,3),(1,2))]
 f=gs[0]*gs[1]*gs[2]; fp=f.diff(x)
 def col(v):return [v.get((i,),Q.zero) for i in range(11)]
 T=arr([col(R(i*x**(i-1)*f-x**i*fp/2) if i else -fp/2) for i in range(6)]+[col(x**i*f) for i in range(5)]).T
 G=gs[1]*gs[2]+gs[0]*gs[2]+gs[0]*gs[1]
 def inp(z):return arr([col(-x**i*z/2) for i in range(5)]).T
 kc=inp((1-h*x*x)*G)
 rc=col(((gs[0]+gs[1])*f-(gs[0]*gs[1])**2)/2)
 return T,np.column_stack((inp(x*(1-k*x)*G),rc)),kc
def conv(X,Y,N):
 return arr([sum(X[j]@Y[i-j] for j in range(i+1)) for i in range(N)])
def sc(h,V):
 out=h*V.copy();out[1:]+=V[:-1];return out
def source(h,k):
 M=[data(h+i,k) for i in range(5)]
 TS=arr([v[0] for v in M]); NS=arr([v[1] for v in M])
 T=(VI@TS.reshape(5,-1)).reshape(TS.shape); B=(VI@NS.reshape(5,-1)).reshape(NS.shape)
 A0=matinv(T[0]); A=(A0@M[0][2])[6:,:].T-I/(2*Q(k))
 X=[]
 for i in range(N):
  Z=B[i].copy() if i<5 else 0*B[0]
  for j in range(1,min(i+1,4)):Z-=T[j]@X[i-j]
  X.append(A0@Z)
 XX=arr(X)[:,6:,:]; B=XX[:,:,:5].transpose(0,2,1); U=XX[:,:,5]
 g1=R(k-5+(h+6)*x-h*k*x*x);g2=R(k-4+(h+3)*x-h*k*x*x); dg=R(x-k*x*x)
 C=arr([[(k*v).get((i,),Q.zero) for i in range(5)] for v in [-g1*g2,-dg*(g1+g2),-dg**2]+[R.zero]*(N-3)])
 def hd(c):
  m=len(c)-1;return c[1:]*arr(list(range(1,m+1)))[:,None]+conv(c,B,m)
 C1=hd(C);C2=hd(C1)
 y=C[:-2]+4*sc(h,C1[:-1])+Q(4,3)*sc(h,sc(h,C2))+Q(2,3)*sc(h,U[:-2])
 rows=[y[0]]
 for _ in range(11):y=hd(y);rows.append(y[0])
 return arr(rows),A
def horner(z,k):
 b=Q.zero
 for c in reversed(z):b=b*k+c
 return b
def verify(k,coeff):
 q,A=source(H,k)
 ks=[(H+b*c)**2+4*H*k*(k-b-c) for b,c in [(2,3),(1,3),(1,2)]]
 delta=k**13*s.prod(ki**12 for ki in ks)
 ll=Q(13,k)+12*sum(Q(4*H*(2*k-b-c),ki) for (b,c),ki in zip([(2,3),(1,3),(1,2)],ks))
 m=102
 W=arr([horner(coeff[i*m:(i+1)*m],k)/delta for i in range(5)])
 Wr=arr([horner([j*coeff[i*m+j] for j in range(1,m)],k)/delta for i in range(5)])-ll*W
 y=Wr+W@A+W
 return q[11]-y-arr(coeff[-11:])@q[:11]

import base64,zlib,ast,hashlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
encoding=''.join(Path(__file__).with_name(f'MIXED_FOUR_TERMINAL_EXPONENTIAL_H{H}_payload{i}.txt').read_text().strip() for i in (1,2))
orig=zlib.decompress(base64.b64decode(encoding))
assert hashlib.sha256(orig).hexdigest()==HASH[H]
candidate=ast.literal_eval(orig.decode())
assert len(candidate)==521
V=[Q(a,b) for a,b in candidate]
def task(k):return k,all(not a for a in verify(k,V))
good=[k for k in range(4,200) if all((H+b*c)**2+4*H*k*(k-b-c) for b,c in [(2,3),(1,3),(1,2)])][:119]
with ProcessPoolExecutor(max_workers=4) as ex:
 for k,done in ex.map(task,good,chunksize=2):assert done,k
print('exact 119-node QQ identity passes')
