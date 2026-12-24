"""Literal determinant/Gauss-Hermite check of prism p marked Wick moments."""
from itertools import combinations,product
from functools import lru_cache
from fractions import Fraction as Q
import numpy as np
import sympy as sy
from numpy.polynomial.hermite import hermgauss
E=((0,1),(0,2),(0,3),(1,2),(1,4),(2,5),(3,4),(3,5),(4,5))
m=5;n=5
X=np.array([[int(a==j)-int(b==j) for j in range(n)] for a,b in E],np.int64)
D=[]
for Du in combinations([i for i in range(len(E)) if i!=m],4):
 row=[];Db=[i for i in range(len(E)) if i not in Du and i!=m]
 for e,v in enumerate(X):
   x=tuple(t for i in v for t in (i,0));y=tuple(t for i in v for t in (0,i))
   row.extend((x,y) if e==m else (y,) if e in Du else (x,))
 sg=int(sy.Matrix(row).det())
 if sg:D.append((Du,tuple(Db),sg))
print('DETERMINANT_PLANS',len(D),flush=True)
for w in (tuple([1]*9),tuple(1+(j%5) for j in range(9)),tuple(Q(2*j+3,j+1) for j in range(9))):
 L=sy.Matrix(5,5,lambda i,j:sum(w[e]*int(X[e,i])*int(X[e,j]) for e in range(9)))
 C=L.inv();A=sy.Matrix(X.tolist())*C*sy.Matrix(X.tolist()).T;B=sy.Matrix(X.tolist())*C
 Cf=np.array(C,dtype=float);chol=np.linalg.cholesky(Cf)
 @lru_cache(None)
 def r(T):
    if not T:return Q(1)
    x,u=T[0],T[1:]
    return sum(Q(A[x,y])*r(u[:j]+u[j+1:]) for j,y in enumerate(u))
 for a in range(5):
    W=sum(sg*r(tuple(sorted(Db+(m,)*(2*a))))*sum(Q(B[Du[i],1])*np.prod([Q(B[x,0]) for j,x in enumerate(Du) if j!=i]) for i in range(4)) for Du,Db,sg in D)
    x,wg=hermgauss(a+3);nodes=np.array(list(product(range(a+3),repeat=n)))
    uv=x[nodes]@chol.T;weight=np.prod(wg[nodes],axis=1)/np.pi**(n/2);u=uv@X.T
    def detsum(t):
      bar=X@(Cf[:,0]*t+Cf[:,1]);M=np.zeros((len(nodes),2*n,2*n));i=0
      for e,b in enumerate(X):
        if e==m:
          M[:,i,::2]=b;M[:,i+1,1::2]=b;i+=2
        else:
          M[:,i,::2]=u[:,e,None]*b
          M[:,i,1::2]=-2*bar[e]*b;i+=1
      return np.sum(weight*u[:,m]**(2*a)*np.linalg.det(M))
    got=(detsum(2)-detsum(-2)-2*(detsum(1)-detsum(-1)))/2
    expected=float(W*Q(24,2**a))
    print('LITERAL_GAUSSIAN',w,a,got,expected,abs(got-expected),flush=True)
    assert abs(got-expected)<2e-13
