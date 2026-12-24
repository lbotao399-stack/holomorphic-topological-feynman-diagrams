from itertools import combinations, permutations
from collections import Counter
from fractions import Fraction as R
from functools import lru_cache
import sympy as sy
E=((0,1),(0,2),(0,3),(1,2),(1,4),(2,6),(3,5),(3,6),(4,5),(4,6),(5,6))
n=6;h=2;m=7
X=tuple(tuple(int(i==a)-int(i==b) for i in range(6)) for a,b in E)
def det(A):
    a=[list(w) for w in A];last=1;s=1
    for j in range(len(a)-1):
        k=next((k for k in range(j,len(a)) if a[k][j]),None)
        if k is None:return 0
        if k!=j:a[j],a[k]=a[k],a[j];s=-s
        q=a[j][j]
        for k in range(j+1,len(a)):
            for l in range(j+1,len(a)):
                d=a[k][l]*q-a[k][j]*a[j][l]
                assert d%last==0
                a[k][l]=d//last
        last=q
    return s*a[-1][-1]
D=[]
rem=tuple(e for e in range(11) if e!=m)
for Du in combinations(rem,5):
    A=[]
    for e,b in enumerate(X):
        x=tuple(v for i in b for v in (i,0))
        y=tuple(v for i in b for v in (0,i))
        A.extend((x,y) if e==m else (y,) if e in Du else (x,))
    q=det(A)
    if q:D.append((Du,tuple(e for e in rem if e not in Du),q))
print('SIGNED_MATROID',len(D),Counter(s for _,_,s in D),flush=True)
S=(((1,4,5,0,0),(1,4,5,0,3)),((1,2,5,0,0),(1,2,5,0,3)))
def calc(w):
    L=sy.Matrix(6,6,lambda i,j:sum(s*x[i]*x[j] for s,x in zip(w,X)))
    C=L.inv()
    Z=sy.Matrix(X)
    A=Z*C*Z.T
    B=Z*C
    @lru_cache(None)
    def real(T):
        if not T:return R(1)
        e,t=T[0],T[1:]
        return sum(R(A[e,f])*real(t[:i]+t[i+1:]) for i,f in enumerate(t))
    @lru_cache(None)
    def hol(T,U):
        if not T:return R(1)
        e,t=T[0],T[1:]
        return sum(R(B[e,f])*hol(t,U[:i]+U[i+1:]) for i,f in enumerate(U))
    out=[sum(s*real(tuple(sorted((h,)+Db)))*sum(hol(Du,tuple(sorted(v))) for v in V) for Du,Db,s in D) for V in S]
    print('EXACT_HEAT_WICK',w,L.det(),out,flush=True)
    return out
for w in [[1]*11,[j%5+1 for j in range(11)],[1+j%2 for j in range(11)]]:
    w[m]=1
    calc(w)

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(a,c):return tuple(c*x for x in a)
def mul(a,b):
  c=[R(0)]*9
  for i,x in enumerate(a):
    if x:
      for j,y in enumerate(b[:9-i]):
        if y:c[i+j]+=x*y
  return tuple(c)
one=(R(1),)+(R(0),)*8
zero=(R(0),)*9
for evar in [0,2,4,6,9]:
    w=[j%5+1 for j in range(11)];w[m]=1
    L=sy.Matrix(6,6,lambda i,j:sum(s*x[i]*x[j] for s,x in zip(w,X)))
    C=L.inv();Z=sy.Matrix(X)
    b=Z[evar,:].T;v=C*b;d=(b.T*v)[0]
    C0=C-v*v.T/d
    C1=v*v.T/d
    A0=Z*C0*Z.T; A1=Z*C1*Z.T
    B0=Z*C0;B1=Z*C1
    A={(i,j):(R(A0[i,j]),R(A1[i,j]))+(R(0),)*7 for i in range(len(E)) for j in range(len(E))}
    B={(i,j):(R(B0[i,j]),R(B1[i,j]))+(R(0),)*7 for i in range(len(E)) for j in range(6)}
    @lru_cache(None)
    def real(T):
        if not T:return one
        e,t=T[0],T[1:];out=zero
        for i,f in enumerate(t):out=add(out,mul(A[e,f],real(t[:i]+t[i+1:])))
        return out
    @lru_cache(None)
    def hol(T,U):
        if not T:return one
        e,t=T[0],T[1:];out=zero
        for i,f in enumerate(U):out=add(out,mul(B[e,f],hol(t,U[:i]+U[i+1:])))
        return out
    out=[zero,zero]
    for Du,Db,s in D:
      ar=scale(real(tuple(sorted((h,)+Db))),s)
      for j,V in enumerate(S):
        for T in V:out[j]=add(out[j],mul(ar,hol(Du,tuple(sorted(T)))))
    print('EXACT_POLES',evar,[max(k for k,x in enumerate(P) if x) for P in out],[[str(x) for x in P] for P in out],flush=True)
    assert all(not any(P[6:]) for P in out)
