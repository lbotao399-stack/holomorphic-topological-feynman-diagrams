"""One bounded second-jet probe at a positive wheel pole; no period/mode loops."""
from fractions import Fraction as F
from math import comb,factorial,lcm,prod
import numpy as np
from hepp_w5_source_cubic_physical_runner import integer_transport
from hepp_w5_source_cubic_all_pole_derivatives import POWERS,D0

def jets(st,co,z,depth=2):
    assert 1<=z<=14 and 0<=depth<=2
    y0=z*z
    m=POWERS[y0]
    assert depth<m  # noncolliding branches are holomorphic and never enter
    J=[(i,j) for j in range(depth+1) for i in range(depth+1-j)]
    ids={ij:k for k,ij in enumerate(J)}
    merges=[[ (ids[(a,b)],ids[(i-a,j-b)]) for a in range(i+1) for b in range(j+1)] for i,j in J]
    def mul(A,B,D=merges):
        return [sum(A[p]*B[q] for p,q in d) for d in D]
    # Regular part of one edge denominator 1/[(s+left)(s-2δ+right)] at each ladder point.
    tab=np.empty((8,29,len(J)),dtype=object);tab.fill(F(0))
    L=1
    one=[F(int(i==j==0)) for i,j in J]
    for k in range(8):
        for c in range(-14+k,15-k):
            U=[c-k+2*j for j in range(k+1) if c-k+2*j]
            V=[c+k-2*j-z for j in range(k+1) if c+k-2*j-z]
            b=one
            for t,is_right in [(t,False) for t in U]+[(t,True) for t in V]:
                w=[F((-1)**(i+j)*comb(i+j,j)*(-2)**j,t**(i+j+1)) if is_right or j==0 else F(0)
                    for i,j in J]
                b=mul(b,w)
            tab[k,c+14]=b
            L=lcm(L,*(w.denominator for w in b))
    for i in np.ndindex(tab.shape):tab[i]=int(tab[i]*L)
    # (s-2δ)^(-r) contributes a Laurent term indexed by p-1-i.
    # Odd z has a simple angular zero, taken out before summing the Laurent coefficients.
    zero=z%2
    coeff={}
    for p in range(1,4):
        for r in range(1,4):
            ell=p+r-1-zero
            terms=[]
            for i,j in J:
                h=m-ell+i+j
                if i<p and 0<=h<=depth:
                    t=p-1-i
                    terms.append((h,ids[(i,j)],F((-1)**t*comb(r+t-1,t),(-2)**(r+t))))
            if terms:coeff[p,r]=terms
    C=lcm(*(v.denominator for terms in coeff.values() for _,_,v in terms))
    coeff={pr:[(h,i,int(v*C)) for h,i,v in terms] for pr,terms in coeff.items()}
    total=[0]*(depth+1);counts={}
    for lo in range(0,len(st),24576):
        W=st[lo:lo+24576];a=W[:,1:5].astype(np.int16);k=W[:,5:10].astype(np.int16)-1
        g=2*a-15+k[:,:4]+k[:,1:]
        d=np.column_stack((np.cumsum(g[:,::-1],axis=1)[:,::-1],np.zeros(len(k),dtype=np.int16)))
        c=np.arange(-14,15,dtype=np.int16)[None,:,None]-d[:,None,:];r0=c-z
        p=np.sum((abs(c)<=k[:,None,:])&(((c+k[:,None,:])&1)==0),axis=2,dtype=np.uint8)
        r=np.sum((abs(r0)<=k[:,None,:])&(((r0+k[:,None,:])&1)==0),axis=2,dtype=np.uint8)
        for pr,ts in coeff.items():
            ix,x=np.nonzero((p==pr[0])&(r==pr[1]))
            if not len(ix): continue
            counts[pr]=counts.get(pr,0)+len(ix)
            ks,ds,ws=integer_transport(W[ix],co[lo+ix])
            cs=x[:,None]-14-ds
            assert np.all(abs(cs)<=14-ks)
            e=tab[ks,cs+14]
            A=list(e[:,0,:].T)
            for j in range(1,5):A=mul(A,list(e[:,j,:].T))
            for h,i,v in ts:total[h]+=sum((v*ws)*A[i])
    s0=480*prod(range(1,16,2))**5
    const=F(prod(range(1,14,2))**5,C*s0*L**5)
    ang=[F(15,2)**4/factorial(14)]+[F(0)]*depth
    x0=F(z,2)
    for d in [x0]+[x0+j-F(15,2) for j in range(1,15) if x0+j-F(15,2)]:
        ang=[a*d+(ang[j-1] if j else 0) for j,a in enumerate(ang)]
    R=[sum(ang[i]*total[j-i] for i in range(j+1))*const for j in range(depth+1)]
    # Undo pole clearing in x and re-express in Y=4x^2 by triangular conversion.
    import sympy as S
    d=S.Symbol("e")
    Y=y0+4*z*d+4*d*d
    polynomial=S.Poly(1,d)
    for u,k0 in POWERS.items():
        base=(4*z+4*d) if u==y0 else Y-u
        b=S.Poly(base,d)
        n=min(depth,b.degree())
        for j in range(k0):
            polynomial=S.Poly(sum(sum(polynomial.nth(i-h)*b.nth(h) for h in range(min(i,n)+1))*d**i
                                  for i in range(depth+1)),d)
    P=[F(0)]*(depth+1)
    for j in range(depth+1):
        P[j]=(sum(F(polynomial.nth(i))*R[j-i] for i in range(j+1))*D0
              -sum(P[h]*F(comb(h,j-h))*(4*z)**(2*h-j)*4**(j-h) for h in range((j+1)//2,j))) / (4*z)**j
        assert P[j].denominator==1
    return tuple(map(int,P)),tuple(R),counts

if __name__=="__main__":
 import hashlib,json,sys
 from pathlib import Path
 p,h,pl,dl,*zs=sys.argv[1:]
 with open(p,"rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==h
 def read(path,key):return json.loads(next(x[len(key)+1:] for x in Path(path).read_text().splitlines() if x.startswith(key+" ")))
 fn=read(pl,"CUBIC_PHYSICAL_POLE_NODE_JSON")
 fj=read(dl,"CUBIC_PHYSICAL_NUMERATOR_POSITIVE_DERIVATIVES_JSON")
 with np.load(p,allow_pickle=False) as f:
  assert str(f['source_tag'])=='cubic-S-plus-tA-source-20261221'
  st,co=f["states"],f["coef"]
 out={}
 for z in map(int,zs):
  jet,R,cnt=jets(st,co,z)
  y=str(z*z)
  assert jet[:2]==(int(fn[y]),int(fj[y]))
  print("second jet checked against actual known lower jets",z,*map(str,R),cnt,flush=True)
  out[y]=str(jet[2])
 print(json.dumps({"source_tag":"cubic-S-plus-tA-source-20261221","state_sha256":h,"P_second_taylor":out},indent=2),flush=True)
