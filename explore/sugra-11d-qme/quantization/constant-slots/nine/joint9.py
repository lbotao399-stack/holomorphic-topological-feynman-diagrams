"""Corrected frozen wave action at the weight-five leading level."""
from stage import *

def ker(M,n):
    return support(span([{i:a for i,a in enumerate(row) if a} for row in M]),n)

def joint9(floor=10):
    X,M=first_test(5,9,10,15)
    N=ker(M,len(X))
    assert len(N)==8, len(N)
    initial=[]
    for v in N:
        x=defaultdict(dict); y=defaultdict(dict)
        for j,c in v.items():
            q,L=X[j]
            add_scaled(x[q],L,c)
        for q,L in x.items():
            for wave in (1,2):
                add_scaled(y[q-int(wave==2)],apply(4,5,q,L,wave,1),1)
        z={q:preimage(4,6,q,L) for q,L in y.items()}
        initial.append((x,z))
    E=columns(4,6)
    M=[]
    for r in range(9,16):
        Y=rows(4,7,r,floor)
        L=defaultdict(list)
        A=[[0]*len(Y) for _ in range(len(initial)+len(E))]
        for (x,z),v in zip(initial,A):
            for q,V in x.items():
                if q-r in (0,2):
                    L[1+(q-r)//2,2].append((V,1,v))
            for q,V in z.items():
                if q-r in (0,1):
                    L[1+q-r,1].append((V,-1,v))
        for (q,V),v in zip(E,A[len(initial):]):
            if q-r in (0,1):
                L[1+q-r,1].append((V,1,v))
        for (i,step),terms in L.items():
            project(Y,i,step,terms)
        M.extend(map(list,zip(*A)))
        print('joint rows',r,len(Y),rank([row[len(initial):] for row in M]),rank(M),flush=True)
        if rank(M)==len(initial)+len(E): break
    print('completed joint',len(N),len(E),len(M),rank(M),flush=True)
    assert len(N) == 8 and len(E) == 16 and rank(M) == 24
    return X,N,E,M
if __name__=='__main__': X,N,E,M=joint9()
