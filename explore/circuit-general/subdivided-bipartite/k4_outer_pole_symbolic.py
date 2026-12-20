"""Symbolic double-perimeter check of the first allowed seed Laurent residue."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sympy as S
import k3m_probe as P

x=S.symbols('x')
def bump(k,i):return k[:i]+(k[i]+1,)+k[i+1:]
def nz(a):return {k:v for k,v in a.items() if v}

@lru_cache(None)
def raw_slot(pattern,V,extra):
    # Ground the chosen terminal 0 but set z relative to the first terminal in each family.
    zz=(S.Integer(0),x,x+1)
    terms=Counter()
    def rec(slots,beta,ell,t,r,w):
        if not slots:
            terms[beta,ell,t,r]+=w
            return
        (k,i),more=slots[0],slots[1:]
        for j in range(3):
            if i==j:continue
            p=bump(beta,j)
            if k==1:
                rec(more,p,ell+1,t,r,w*(zz[i]-zz[j]))
            else:
                for s,c in ((V[i],w),(V[j],-w)):
                    if s:rec(more,p,ell+1,bump(t,s-1),r,c)
        if k==0:
            for j,(l,_) in enumerate(more):
                if l==0:
                    rec(more[:j]+more[j+1:],beta,ell+1,t,r+1,w/2)
    rec(tuple((u,i) for i,u in enumerate(pattern))+(((1,1),) if extra else ()),
        (0,0,0),0,(0,0,0),0,S.Integer(1))
    out={}
    d=(S.Integer(1),-1-x,x)
    for (b,ell,t,r),w in terms.items():
        if w==0:continue
        for e,v in P.star(tuple(F(3,2)+p+int(extra and i==1) for i,p in enumerate(b)),F(3,2)+ell).items():
            j=ell+e[3]
            if j>1:continue
            assert j>=0
            w0=w*v*S.prod(a**b for a,b in zip(d,e))
            if j==0:w0*=e[1]/d[1]
            out.setdefault(r,Counter())[t]+=w0
    return {r:nz({t:S.cancel(w) for t,w in p.items()}) for r,p in out.items()}

def linearize(bank):
    D={}
    for r in {r for p in bank.values() for r in p}:
        vals=[S.denom(v) for p in bank.values() for v in p.get(r,{}).values()]
        D[r]=S.lcm(vals)
    lin={}
    for k,p in bank.items():
        lin[k]={}
        for r,poly in p.items():
            V={}
            for t,w in poly.items():
                q=S.Poly(S.cancel(w*D[r]),x)
                for (i,),u in q.terms(): V[(*t,i)]=F(u)
            lin[k][r]=nz(V)
    return lin,D

def pmul(a,b):
    out=Counter()
    for u,x in a.items():
        for v,y in b.items():out[tuple(i+j for i,j in zip(u,v))]+=x*y
    return nz(out)

def pair_bank(a,b):
    fam={}
    for t in a:
        for s in b:
            out=Counter()
            for r,p in a[t].items():
                for ss,q in b[s].items():
                    prod=pmul(p,q)
                    for k,v in prod.items():out[(r,ss,*k)]+=v
            fam[t,s]=nz(out)
    return fam

def main(root):
    P.use_base(root)
    fam=((0,2,3),(1,2,3),(0,2,3),(1,2,3))
    edges=((0,1),)+tuple((fam[j][i],4+j) for i in range(3) for j in range(4))
    T=range(1,13);C=P.Graph(8,edges).cycle_matrix()
    def det(e):return int(P.det([[r[i] for i in e] for r in C]))
    R=[]; patterns=set()
    for t in combinations(T,6):
        h=tuple(i for i in T if i not in t)
        w=P.perm_sign(tuple(i-1 for i in (*t,*h)))*det(t)*det(h)
        if w:
            p=tuple(tuple(int(1+4*i+j not in t) for i in range(3)) for j in range(4))
            patterns.update(p);R.append((p,w))
    assert len(R)==216
    families={}; denoms={}
    for j,V in enumerate(fam):
        families[j],denoms[j]=linearize({t:raw_slot(t,V,j<2) for t in patterns})
    A=pair_bank(families[0],families[2]);B=pair_bank(families[1],families[3])
    result=Counter()
    # Keep each satellite's real-pair grade separately; denominators then common.
    for (p,q,r,s),w in R:
        for (r0,r2,t1,t2,t3,a),u in A[p,r].items():
            for (r1,r3,z1,z2,z3,b),v in B[q,s].items():
                result[(r0,r1,r2,r3,t1+z1,t2+z2,t3+z3,a,b)]+=w*u*v
    print('first-permitted joint seed residue at rank-two symbol',len(result),'integer/rational comparisons',len(nz(result)),'nonzero',flush=True)
    assert not nz(result)
if __name__=='__main__':
    a=ArgumentParser(description=__doc__);a.add_argument('root',type=Path)
    main(a.parse_args().root)
