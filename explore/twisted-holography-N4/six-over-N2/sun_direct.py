"""Direct SU(N) check at n=2 with a traceless (non-orthonormal) basis and its Gram dual:
T(D,E,F) = sum_sigma sum_{A,B,C} tr(t_A t_B t_C F) tr([t^s3,[t^s2,[t^s1,D]]] E), t^A dual basis.
Claim (tau=1 dual normalization): T = (N^2+6) tr([D,E]F). Exact rationals."""
from fractions import Fraction as Fr
import itertools, random
def mm(A,B):
    n=len(A); return [[sum(A[i][k]*B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
def add(A,B,c=1): return [[A[i][j]+c*B[i][j] for j in range(len(A))] for i in range(len(A))]
def tr(A): return sum(A[i][i] for i in range(len(A)))
def com(A,B): return add(mm(A,B),mm(B,A),-1)
def inv(M):
    n=len(M); A=[row[:]+[Fr(int(i==j)) for j in range(n)] for i,row in enumerate(M)]
    for c in range(n):
        p=next(r for r in range(c,n) if A[r][c]!=0); A[c],A[p]=A[p],A[c]
        pv=A[c][c]; A[c]=[x/pv for x in A[c]]
        for r in range(n):
            if r!=c and A[r][c]!=0:
                f=A[r][c]; A[r]=[a-f*b for a,b in zip(A[r],A[c])]
    return [row[n:] for row in A]
random.seed(7)
ok=True
for N in (2,3,4):
    Z=lambda:[[Fr(0)]*N for _ in range(N)]
    basis=[]
    for i in range(N):
        for j in range(N):
            if i!=j:
                M=Z(); M[i][j]=Fr(1); basis.append(M)
    for k in range(N-1):
        M=Z(); M[k][k]=Fr(1); M[k+1][k+1]=Fr(-1); basis.append(M)
    d=len(basis); G=[[tr(mm(a,b)) for b in basis] for a in basis]; Gi=inv(G)
    dual=[]
    for A in range(d):
        M=Z()
        for B in range(d):
            if Gi[A][B]: M=add(M,basis[B],Gi[A][B])
        dual.append(M)
    def rnd():
        M=[[Fr(random.randint(-3,3)) for _ in range(N)] for _ in range(N)]
        t=tr(M); M[N-1][N-1]-=t; return M
    D,E,F=rnd(),rnd(),rnd()
    # precompute ad-chain with dual basis
    T=Fr(0)
    for A,B,C in itertools.product(range(d),repeat=3):
        x=tr(mm(mm(mm(basis[A],basis[B]),basis[C]),F))
        if x==0: continue
        lab=(A,B,C)
        for s in itertools.permutations(range(3)):
            Y=D
            for k in s: Y=com(dual[lab[k]],Y)
            T+=x*tr(mm(Y,E))
    target=(N*N+6)*tr(mm(com(D,E),F))
    print('N=%d  T=%s  (N^2+6)tr([D,E]F)=%s  equal=%s'%(N,T,target,T==target))
    ok&= (T==target and target!=0)
print('ALL_OK' if ok else 'FAIL')
