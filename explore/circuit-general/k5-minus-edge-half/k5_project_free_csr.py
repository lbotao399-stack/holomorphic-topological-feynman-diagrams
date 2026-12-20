
"""Bounded exact GF projection of sparse echelon equations (no giant refactor).

Input: variables 0..n-1, prime p, normalized echelon rows (j,U) meaning
x_j + sum(U[k]*x_k) = 0, with dependents later in pivot order or free.
Candidate rows are sparse homogeneous equations in the same variables.
"""
from collections import defaultdict
from hashlib import sha256
import numpy as np
from scipy.sparse import csr_matrix


def prepare(echelon,n,p):
    assert 2<p<32768 and all(p%d for d in range(2,int(p**0.5)+1))
    assert n*(p-1)**2 < (1<<63)
    piv={j for j,U in echelon}
    assert len(piv)==len(echelon)
    free=sorted(set(range(n))-piv)
    ready=set(free)
    work=[]
    for j,U in reversed(echelon):
        assert j not in ready and 0<=j<n
        data=[(i,int(c)%p) for i,c in sorted(U.items()) if int(c)%p]
        assert all(i in ready for i,c in data)
        work.append((j,np.asarray([i for i,c in data],dtype=np.int32),
                     np.asarray([c for i,c in data],dtype=np.int64)))
        ready.add(j)
    return free,work


def csr_rows(rows,n,p):
    indptr=[0];index=[];coeff=[]
    for row in rows:
        merged=defaultdict(int)
        for i,c in row:
            assert 0<=i<n
            merged[i]=(merged[i]+int(c))%p
        for i,c in sorted(merged.items()):
            if c:index.append(i);coeff.append(c)
        indptr.append(len(index))
    return csr_matrix((np.array(coeff,dtype=np.int64),np.array(index,dtype=np.int32),
                       np.array(indptr,dtype=np.int64)),shape=(len(indptr)-1,n))


def project_csr(echelon,n,A,p=1009,tile=64):
    """Project a compact sparse candidate matrix without dense bucket storage."""
    assert tile>=1 and A.shape[1]==n
    free,work=prepare(echelon,n,p)
    A=A.tocsr().astype(np.int64)
    A.sum_duplicates()
    A.data%=p
    Y=np.empty((A.shape[0],len(free)),dtype=np.int16)
    for a in range(0,len(free),tile):
        b=min(a+tile,len(free))
        X=np.zeros((n,b-a),dtype=np.int64)
        X[np.array(free[a:b]),np.arange(b-a)]=1
        for j,I,C in work:
            if len(I):X[j]=(-(C @ X[I])) % p
        Y[:,a:b]=(A@X)%p
    return free,Y


def project(echelon,n,rows,p=1009,tile=64):
    """Return free coordinate labels and the exact projected int16 matrix."""
    return project_csr(echelon,n,csr_rows(rows,n,p),p,tile)


def signed_sketch(rows,m,p=1009,seed=0):
    """Optional exact row combinations, not an assumption of random full rank.

    The caller must pass only valid homogeneous quotient equations. Original
    rows may be streamed. Keep the actual marked saturation rows separately
    if their structure is useful; never assume a saturated variable vanishes.
    """
    assert m>=1
    accum=[defaultdict(int) for _ in range(m)]
    for j,row in enumerate(rows):
        h=sha256(f"{seed}:{j}".encode()).digest()
        k=int.from_bytes(h[:8],"little")%m
        sign=1 if h[8]&1 else -1
        A=accum[k]
        for i,c in row:A[i]=(A[i]+sign*int(c))%p
    return [tuple((i,c) for i,c in sorted(A.items()) if c) for A in accum]


def pivot_witness(Y,p=1009):
    """Return original row indices, column indices and a certified minor determinant mod p.

    The ordered row indices are exactly the pivot order, not sorted; this
    convention fixes the determinant sign without matching row swaps.
    """
    H=np.asarray(Y,dtype=np.int64).copy()%p
    order=np.arange(H.shape[0])
    rids=[];cids=[];det=1
    t=0
    for j in range(H.shape[1]):
        if t>=H.shape[0]:break
        ids=np.flatnonzero(H[t:,j])
        if not ids.size:continue
        u=t+int(ids[0])
        if u!=t:
            H[[t,u],:]=H[[u,t],:]
            order[[t,u]]=order[[u,t]]
        pivot=int(H[t,j])
        det=det*pivot%p
        rids.append(int(order[t]));cids.append(j)
        H[t,j:]=(H[t,j:]*pow(pivot,-1,p))%p
        H[t+1:,j:]=(H[t+1:,j:]-H[t+1:,j,None]*H[t,j:][None,:])%p
        t+=1
    return rids,cids,det


def rank_mod(Y,p=1009):
    """Exact dense elimination on the reduced quotient only, not the giant."""
    r,c,d=pivot_witness(Y,p)
    return len(r)


def fixture():
    """Cold small proof with genuine sparse rows and 26 nontrivial bypass rows."""
    from random import Random
    rng=Random(175)
    p=1009;n=180;k=42;h=26
    free0=list(range(n-k,n));sept=k-h
    E=[]
    for j in range(n-k):
        candidates=list(range(j+1,n-h))
        take=rng.sample(candidates,min(len(candidates),7))
        E.append((j,{i:rng.randrange(1,p) for i in take}))
    ordinary=[[(j,1),*u.items()] for j,u in E]
    # Valid position rows have no saturated columns; a few known-coordinate
    # equations are obscured by sparse combinations of old echelon rows.
    independent=[]
    for i in free0[:sept]:
        independent.append([(i,1),*((j,3*c) for j,c in rng.choice(ordinary))])
        independent.append([(i,2),*((j,-7*c) for j,c in rng.choice(ordinary))])
    # Literal marked-bypass rows, not erroneous unit assumptions: each has
    # one saturated coefficient 1 and nonzero nonsaturated giant coefficients.
    bypass=[]
    for i in free0[sept:]:
        bypass.append([(i,1),*((j,rng.randrange(1,p)) for j in rng.sample(range(n-h),5))])
    rows=ordinary+independent+bypass

    def ref():
        matrix=np.zeros((len(rows),k),dtype=np.int16)
        for col,f in enumerate(free0):
            x=[0]*n;x[f]=1
            for j,U in reversed(E):
                x[j]=-sum(c*x[i] for i,c in U.items())%p
            for r,L in enumerate(rows):
                matrix[r,col]=sum(c*x[i] for i,c in L)%p
        return matrix

    expected=ref()
    for tile in (1,7,64):
        free,Z=project(E,n,rows,p,tile)
        assert free==free0 and np.array_equal(Z,expected)
    assert (Z[:len(E)]==0).all()
    assert (Z[:-h,-h:]==0).all()
    assert (Z[-h:,-h:]==np.eye(h)).all()
    assert np.count_nonzero(Z[-h:,:-h])>0
    assert rank_mod(Z[:-h],p)==sept and rank_mod(Z,p)==k

    # Rank is certified only for the concrete projected sketch. Force a
    # too-small sketch to show that no implicit no-collision claim is used.
    too_small=signed_sketch(ordinary+independent,sept-2,p,175)
    _,W=project(E,n,too_small+bypass,p,5)
    assert rank_mod(W,p)<k
    good=signed_sketch(ordinary+independent,128,p,175)
    _,W=project(E,n,good+bypass,p,5)
    assert rank_mod(W,p)==k
    r,c,d=pivot_witness(W,p)
    H=W[np.ix_(r,c)]
    import sympy
    assert int(sympy.Matrix(H.tolist()).det())%p==d
    print("exact tiled projection equals scalar sparse reference for tile sizes 1,7,64")
    print("giant quotient rank",sept,"plus 26 literal marked identity-block rows gives",k)
    print("undersized sketch demonstrably loses rank; concrete adequate sketch certifies full fixture rank")
    print("independent integer determinant of chosen compact minor agrees mod 1009:",d)


if __name__=="__main__":
    fixture()
