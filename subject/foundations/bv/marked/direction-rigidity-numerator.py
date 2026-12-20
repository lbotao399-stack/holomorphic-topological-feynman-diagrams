from fractions import Fraction as Q
from collections import Counter

def det(A):
    A=[[Q(t) for t in row] for row in A]
    n=len(A)
    sign=1;out=Q(1)
    for i in range(n):
        j=next((j for j in range(i,n) if A[j][i]),None)
        if j is None:return Q(0)
        if j!=i:A[i],A[j]=A[j],A[i];sign=-sign
        q=A[i][i];out*=q
        for j in range(i+1,n):
            z=A[j][i]/q
            if z:
                for k in range(i+1,n):A[j][k]-=z*A[i][k]
                A[j][i]=0
    return sign*out

def incidence(E,n,r):
    return [tuple(int(k==u)-int(k==v) for k in range(n) if k!=r) for u,v in E]

def verify(E,P,r):
    n=len(P);D=len(P[0]);N=D*(n-1)
    assert (D-1)*len(E)==N-1 and not any(P[r])
    I=incidence(E,n,r)
    blocks=[];weights=[];marks=[]
    for p,(u,v) in zip(I,E):
        X=[Q(P[u][i]-P[v][i]) for i in range(D)]
        U=[tuple(b*int(j==i) for b in p for j in range(D)) for i in range(D)]
        a=next(i for i,x in enumerate(X) if x)
        blocks.append([tuple(b-X[i]*c/X[a] for b,c in zip(U[i],U[a])) for i in range(D) if i!=a])
        weights.append((-1)**a*X[a]);marks.append(U)
    row=[a for b in blocks for a in b]
    W=Q(1)
    for b in weights:W*=b
    X=tuple(v for k,p in enumerate(P) if k!=r for v in p)
    assert all(sum(a*b for a,b in zip(X,t))==0 for t in row)
    gauges=[]
    for a in range(N):
        e=tuple(int(i==a) for i in range(N))
        minor=W*det([t[:a]+t[a+1:] for t in row])*(-1)**a
        top=W*det([e]+row)
        assert top==minor
        if X[a]:
            gauges.append(top/X[a])
        else:assert top==0
    assert len(set(gauges))==1
    markvals=[]
    for j in range(len(E)):
        w=Q(1)
        for k,z in enumerate(weights):
            if k!=j:w*=z
        nrow=[t for i,block in enumerate(blocks) for t in (marks[i] if i==j else block)]
        markvals.append(w*det(nrow)*(-1)**((D-1)*j))
    assert len(set(markvals))==1 and markvals[0]==gauges[0]
    if D==2:
        # Fixed column rotation v'=Jv gives equivalence to bar-and-joint rows.
        Rdir=[];Rb=[]
        for b,(u,v) in zip(I,E):
            p,q=[P[u][i]-P[v][i] for i in range(2)]
            Rdir.append(tuple(t for x in b for t in (-q*x,p*x)))
            Rb.append(tuple(t for x in b for t in (p*x,q*x)))
        assert all(tuple(t for i in range(0,N,2) for t in (-q[i+1],q[i]))==p for q,p in zip(Rb,Rdir))
        # Our factorization must equal the exact directional row, never only
        # equality of the determinant up to an unfixed edge sign.
        assert [tuple(weights[j]*v for v in blocks[j][0]) for j in range(len(E))]==Rdir
    print('EXACT_DIRECTION_RIGIDITY',D,n,len(E),'root',r,'B',gauges[0],'all marks',len(markvals),'all nonzero coordinate gauges',len(gauges))
    assert gauges[0]
    return gauges[0]

diamond=((0,1),(0,2),(0,3),(1,2),(1,3))
P=((2,1),(6,4),(-2,5),(0,0))
v=verify(diamond,P,3)
assert v==-56
cycle=((0,1),(0,3),(1,2),(2,3))
P3=((1,0,2),(0,4,-1),(2,1,3),(0,0,0))
v3=verify(cycle,P3,3)
assert v3==-3
E=((0,1),(0,2),(0,3),(1,2),(1,4),(2,6),(3,5),(3,6),(4,5),(4,6),(5,6))
PH=((2,2),(6,-1),(-2,4),(4,1),(10,-3),(-6,6),(0,0))
vh=verify(E,PH,6)
assert vh==-120960
