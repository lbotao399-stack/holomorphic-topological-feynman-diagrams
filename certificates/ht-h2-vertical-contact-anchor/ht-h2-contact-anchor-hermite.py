"""Staged exact Hermite remainder checker; no integration or numerical evaluation."""
import hashlib,json,sys
from pathlib import Path
from sympy import I,sqrt
from sympy.polys.domains import QQ
from sympy.polys.rings import ring
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=="88fa23e3a7b1ed79c2473fe654c2c3f868749552e98a4922ae66eb69260b3136"
obj=json.loads(raw)
assert obj["format"]=="ht-h2-vertical-contact-anchor-coefficients-v1"
K=QQ.algebraic_field(I,sqrt(2))
ii=K.from_sympy(I); rt2=K.from_sympy(sqrt(2)); one=K.one; zero=K.zero
R,t=ring("t",K); L=t-ii

def solve(A,b):
    M=[list(a)+[v] for a,v in zip(A,b)]
    n=len(M)
    assert len(M[0])==n+1
    for col in range(n):
        pivot=next(r for r in range(col,n) if M[r][col]!=zero)
        M[col],M[pivot]=M[pivot],M[col]
        M[col]=[v/M[col][col] for v in M[col]]
        for r in range(n):
            if r==col or M[r][col]==zero: continue
            c=M[r][col]
            M[r]=[x-c*y for x,y in zip(M[r],M[col])]
    return [row[-1] for row in M]

def basis(x):
    return str(K.to_sympy(x))

out={}
for e in (1,-1):
    a=-one+(3*e*one)/rt2; b=one+(3*e*one)/rt2
    Q=a*t*t-2*ii*t+b
    D=L**13*Q**6
    B=L*D
    op=lambda X: L*Q*X.diff(t)-(13*Q+(11*one/2)*L*Q.diff(t))*X
    columns=[op(t**j) for j in range(25)]+[2*D]
    assert max(c.degree() for c in columns)<=25
    A=[[c.get((i,),zero) for c in columns] for i in range(26)]
    channels={}
    for name in ("rational","master"):
        H=R.zero
        for n,k,re,rd,im,idn in obj["channels"][name]["F"]:
            assert n+k<=12 and 0<=k<=5
            f=K.convert(re)/rd+ii*K.convert(im)/idn
            mu=K.convert(k)-13*one/2
            c=f*K.convert(4)**(6-k)/(mu*K.convert(2)**(n+1))
            H+=c*t**(12-n-k)*(t*t-1)**n*(t+ii)*Q**k
        assert H.degree()<=25
        sol=solve(A,[H.get((i,),zero) for i in range(26)])
        X=R.from_dict({(i,):sol[i] for i in range(25) if sol[i]!=zero})
        residue=sol[25]
        assert op(X)+2*residue*D==H
        channels[name]={"X_descending":[[i,basis(v)] for (i,),v in sorted(X.items(),reverse=True)],"scaled_residue":basis(residue)}
    out[str(e)]=channels
print(json.dumps(out,sort_keys=True,separators=(",",":")))
