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

DM={}
for m in range(11):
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
 DM[m]=D

S=(((1,4,5,0,0),(1,4,5,0,3)),((1,2,5,0,0),(1,2,5,0,3)))
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def prod(a,b):return (a[0]*b[0],a[0]*b[1]+a[1]*b[0])
def scl(a,t):return (a[0]*t,a[1]*t)
for w in [[1]*11,[j%5+1 for j in range(11)],[R(2*j+3,j+1) for j in range(11)]]:
    L=sy.Matrix(6,6,lambda i,j:sum(s*x[i]*x[j] for s,x in zip(w,X)))
    C=L.inv();Z=sy.Matrix(X);AA=Z*C*Z.T;BB=Z*C
    Wsum=[R(0),R(0)]
    markvalues=[]
    for m in range(11):
      v=C*Z[m,:].T;Cd=-w[m]*v*v.T
      AD=Z*Cd*Z.T;BD=Z*Cd
      A={(i,j):(R(AA[i,j]),R(AD[i,j])) for i in range(11) for j in range(11)}
      B={(i,j):(R(BB[i,j]),R(BD[i,j])) for i in range(11) for j in range(6)}
      @lru_cache(None)
      def haf(T):
        if not T:return R(1),R(0)
        e,U=T[0],T[1:];acc=(R(0),R(0))
        for i,f in enumerate(U):acc=add(acc,prod(A[e,f],haf(U[:i]+U[i+1:])))
        return acc
      @lru_cache(None)
      def pm(T,U):
        if not T:return R(1),R(0)
        e,t=T[0],T[1:];acc=(R(0),R(0))
        for i,f in enumerate(U):acc=add(acc,prod(B[e,f],pm(t,U[:i]+U[i+1:])))
        return acc
      out=[(R(0),R(0)),(R(0),R(0))]
      for Du,Db,sg in DM[m]:
        real=scl(haf(tuple(sorted((h,)+Db))),sg)
        for i,V in enumerate(S):
          for T in V:out[i]=add(out[i],prod(real,pm(Du,tuple(sorted(T)))))
      markvalues.append(tuple((-1)**m*p[0] for p in out))
      al=R(2) if m==h else R(3,2)
      d1=al-R(3,2)*w[m]*R(AA[m,m])
      c=(-1)**m
      for i,d in enumerate(out):Wsum[i]+=c*(d[1]+d1*d[0])
    print('EXACT_COMBINED_FLUX_DIVERGENCE',w,L.det(),Wsum,flush=True)
    assert Wsum==[0,0]
    print('COMMON_MARKVALUES', w, markvalues,flush=True)
    assert len(set(markvalues))==1
