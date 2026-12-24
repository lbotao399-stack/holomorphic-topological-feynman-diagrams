"""Pre-terminal coefficient of a square of two identical four-terminal leaves."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,product
from pathlib import Path
import k3m_probe as P

def bump(k,i):return k[:i]+(k[i]+1,)+k[i+1:]
def sparse(rows):return {k:v for k,v in rows.items() if v}
def pmul(a,b):
    out=Counter()
    for u,x in a.items():
        for v,y in b.items():
            out[tuple(i+j for i,j in zip(u,v))]+=x*y
    return sparse(out)

def triple_star_leading(pattern,vertices,shape,mark,jet=1):
    state=Counter()
    def rec(A,beta,ell,xyz,local,w):
        if not A:
            state[beta,ell,xyz,local]+=w
            return
        (k,i),tail=A[0],A[1:]
        for j in range(3):
            if i!=j:
                for p,v in ((vertices[i],w),(vertices[j],-w)):
                    if p:rec(tail,bump(beta,j),ell+1,bump(xyz,3*k+p-1),local,v)
        if k==0:
            for j,(l,_) in enumerate(tail):
                if l==0:rec(tail[:j]+tail[j+1:],beta,ell+1,xyz,local+1,w/2)
    rec(tuple((c,i) for i,c in enumerate(pattern))+(((1,mark),) if mark is not None else ()),
        (0,0,0),0,(0,)*6,0,F(1))
    out={}
    d=tuple(F(shape[vertices[i]][vertices[j]]) for i,j in ((1,2),(0,2),(0,1)))
    assert sum(d)==0
    # Vary d03 for A=(0,2,3) and d13 for B=(1,2,3), i.e. opposite index 1.
    for (k,ell,p,local),w in sparse(state).items():
        for e,v in P.star(tuple(F(3,2)+p+int(i==mark) for i,p in enumerate(k)),
                          F(3,2)+ell).items():
            j0=e[3]+ell
            assert j0>=0
            if j0>jet:continue
            f=w*v*P.prod(a**b for a,b in zip(d,e))
            power=e[1]
            for h in range(jet-j0+1):
                out.setdefault((local,j0+h),Counter())[p]+=f
                f*=F(power-h,h+1)/d[1]
    return {r:sp for r,p in out.items() if r[1]==1 and (sp:=sparse(p))}


def seed_leading(shape):
    fam=((0,1,2),(0,1,3),(0,2,3),(1,2,3))
    E=((0,1),)+tuple((fam[j][i],4+j) for i in range(3) for j in range(4))
    C=P.Graph(8,E).cycle_matrix();I=range(1,13)
    def det(es):return int(P.det([[r[e] for e in es] for r in C]))
    bank={};pols={};count=0
    for t in combinations(I,6):
        h=tuple(e for e in I if e not in t)
        sg=P.perm_sign(tuple(e-1 for e in (*t,*h)))*det(t)*det(h)
        if not sg:continue
        count+=1
        banks=[]
        for j,V in enumerate(fam):
            types=tuple(int(1+4*i+j not in t) for i in range(3))
            key=(types,V)
            if key not in bank:
                bank[key]=triple_star_leading(types,V,shape,None)
            banks.append(bank[key])
        for choices in product(*(x.keys() for x in banks)):
            p={(0,)*6:sg}
            for B,r in zip(banks,choices):p=pmul(p,B[r])
            r=tuple(x[0] for x in choices)
            pols.setdefault(r,Counter()).update(p)
    return {r:v for r,p in pols.items() if (v:=sparse(p))},count

def cubic_log(z,shape):
    zz=(F(0),*z)
    t=[{}, {(1,0,0):1}, {(0,1,0):1}, {(0,0,1):1}]
    def lin(*items):
        out=Counter()
        for w,p in items:
            for k,v in p.items():out[k]+=w*v
        return sparse(out)
    out=Counter()
    for a,b,sg in ((2,3,1),(3,2,-1)):
        da=lambda j:lin((1,t[j]),(-1,t[a]))
        za=lambda j:zz[j]-zz[a]
        for f,g in ((0,1),(1,0)):
            u=F(sg)*F(shape[a][b])**-3*F(shape[a][f])**-3*F(shape[a][g])**-1
            branch=lin((za(f),da(b)),(-za(b),da(f)))
            for k,v in pmul(pmul(da(0),da(1)),branch).items():out[k]+=u*v
    return sparse(out)

def test(shape,seed,alphas,lam):
    fam=((0,1,2),(0,1,3),(0,2,3),(1,2,3))
    L=[[F(0)]*3 for _ in range(3)]
    for i,j in combinations(range(4),2):
        s=sum(a for a,V in zip(alphas,fam) if i in V and j in V)/(2*F(shape[i][j]))
        d=[int(u==i)-int(u==j) for u in range(1,4)]
        for k,l in product(range(3),repeat=2):L[k][l]+=s*d[k]*d[l]
    D=P.det(L);assert D
    L=P.inverse(L)
    z=[sum(u*v for u,v in zip(row,lam)) for row in L]
    G=[[u/2 for u in row] for row in L]
    kk=cubic_log(z,shape)
    kk=pmul(kk,kk)
    @lru_cache(None)
    def wick(k):
        if not any(k):return F(1)
        a=next(i for i,x in enumerate(k) if x)
        b=list(k);b[a]-=1
        out=F(0)
        for i,w in enumerate(b):
            if w:
                c=list(b);c[i]-=1
                out+=w*G[a][i]*wick(tuple(c))
        return out
    ans=F(0)
    for rs,poly in seed.items():
        for k,v in poly.items():
            w=v*P.prod(a**n for a,n in zip(z,k[3:]))*P.prod(a**(1-r) for a,r in zip(alphas,rs))
            for j,c in kk.items():
                ans+=w*c*wick(tuple(a+b for a,b in zip(k[:3],j)))
    return D**10*ans

def run():
    a=ArgumentParser(description=__doc__);a.add_argument('root',type=Path);args=a.parse_args()
    P.use_base(args.root)
    for abc in ((1,2,-3),(1,3,-4)):
        a,b,c=abc
        shape=((0,a,b,c),(a,0,c,b),(b,c,0,a),(c,b,a,0))
        assert P.det([[F(shape[0][i]**2+shape[0][j]**2-shape[i][j]**2,2) for j in (1,2,3)] for i in (1,2,3)])
        seed,count=seed_leading(shape)
        print('tetra seed signed cofactors',count,'first allowed simultaneous perimeter coefficients',[(r,len(p)) for r,p in sorted(seed.items())],flush=True)
        assert count==112
        for A in ((1,2,1,-1),(2,3,1,-1),(1,1,1,-1),(1,2,-1,1)):
            y=test(shape,seed,tuple(map(F,A)),(1,2,3))
            if abc==(1,2,-3) and A==(1,1,1,1):assert y==F(-90167598041,626913312768)
            assert y
            if abc==(1,2,-3) and A==(1,2,1,-1):assert y==F(-31162857995,507227047723008)
            if abc==(1,2,-3) and A==(1,2,-1,1):assert y==F(3729935879785,962938848411648)
            print('nonzero colliding-perimeter residue symbol',abc,A,y,flush=True)
if __name__=='__main__':run()
