from frame9 import *
def first_test(s,floor,qlo,qhi):
    X=columns(4,s)
    print('input',s,len(X),flush=True)
    M=[]
    for r in range(qlo,qhi+1):
        Y=rows(4,s+1,r,floor)
        A=[[0]*len(Y) for _ in X]
        for drop in (0,1):
            project(Y,drop+1,1,[(x,1,v) for (q,x),v in zip(X,A) if q==r+drop])
        M.extend(map(list,zip(*A)))
        print('rows',s+1,r,len(Y),rank(M),flush=True)
    return X,M
