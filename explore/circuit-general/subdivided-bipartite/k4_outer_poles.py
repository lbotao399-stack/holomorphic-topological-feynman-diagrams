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

def seed_leading(shape,jet=4):
    families=((0,2,3),(1,2,3),(0,2,3),(1,2,3))
    edges=((0,1),)+tuple((families[j][i],4+j) for i in range(3) for j in range(4))
    C=P.Graph(8,edges).cycle_matrix();I=range(1,13)
    def det(s):return int(P.det([[r[e] for e in s] for r in C]))
    banks={};out={}
    for top in combinations(I,6):
        tail=tuple(i for i in I if i not in top)
        sgn=P.perm_sign(tuple(e-1 for e in (*top,*tail)))*det(top)*det(tail)
        if not sgn:continue
        A=[]
        for j,v in enumerate(families):
            pattern=tuple(int(1+4*i+j not in top) for i in range(3))
            key=(pattern,v,1 if j<2 else None)
            if key not in banks:banks[key]=triple_star_leading(pattern,v,shape,key[2],jet)
            A.append(banks[key])
        for u in product(*(x.keys() for x in A)):
            rs=tuple(a for a,b in u);js=tuple(b for a,b in u)
            if sum(js)>jet:continue
            t={(0,)*6:sgn}
            for D,r in zip(A,u):t=pmul(t,D[r])
            out.setdefault((rs[0]+rs[2],rs[1]+rs[3],js[0]+js[2],js[1]+js[3]),Counter()).update(t)
    return {rs:sp for rs,p in out.items() if (sp:=sparse(p))}
def mt(A,B):return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]
def mv(A,B):return [sum(x*y for x,y in zip(r,B)) for r in A]
def lead(shape,seed,sab,sbb,lam):
    edges=((0,2),(0,3),(1,2),(1,3),(2,3))
    coeff=(sab,sab,sbb,sbb,sab+sbb)
    L=[[F(0)]*3 for _ in range(3)]
    for (i,j),ab in zip(edges,coeff):
        s=ab/(2*F(shape[i][j]))
        b=[int(k==i)-int(k==j) for k in (1,2,3)]
        for u in range(3):
            for v in range(3):L[u][v]+=s*b[u]*b[v]
    assert P.det(L)==0
    A=[[(-1)**(i+j)*P.det([[L[k][l] for l in range(3) if l!=i] for k in range(3) if k!=j])
        for j in range(3)] for i in range(3)]
    z=mv(A,lam); qq=sum(a*b for a,b in zip(z,lam)); assert qq
    W=[[F(-lam[1],lam[0]),F(-lam[2],lam[0])],[F(1),F(0)],[F(0),F(1)]]
    WT=list(zip(*W))
    K=mt(mt(W,P.inverse(mt(mt(WT,L),W))),WT)
    C=[[a/2 for a in r] for r in K]
    zz=(F(0),*z)
    linear={}
    for a,b,sgn in ((2,3,1),(3,2,-1)):
        for f,g in ((0,1),(1,0)):
            v=F(sgn)*F(shape[a][b])**-3*F(shape[a][f])**-3*F(shape[a][g])**-1
            v*=(zz[f]-zz[a])*(zz[g]-zz[a])
            for w,j,k in ((zz[f]-zz[a],b,a),(-(zz[b]-zz[a]),f,a)):
                for u,h in ((v*w,j),(-v*w,k)):
                    if h:
                        p=tuple(int(i+1==h) for i in range(3))
                        linear[p]=linear.get(p,0)+u
    assert sparse(linear),'the individual leaf does not cause this cancellation'
    square=pmul(linear,linear)
    @lru_cache(None)
    def wick(a):
        if not any(a):return F(1)
        i=next(i for i,m in enumerate(a) if m)
        b=list(a);b[i]-=1;out=0
        for j,m in enumerate(b):
            if m:
                c=list(b);c[j]-=1
                out+=m*C[i][j]*wick(tuple(c))
        return out
    parts={}
    from math import factorial
    for (ra,rb,ja,jb),poly in seed.items():
        polt=Counter()
        for k,v in poly.items():polt[k[:3]]+=v*P.prod(a**i for a,i in zip(z,k[3:]))
        assert not sparse(polt)
        ans=0
        for k,v in poly.items():
            w=v*P.prod(a**i for a,i in zip(z,k[3:]))
            for l,y in square.items():
                ans+=w*y*wick(tuple(i+j for i,j in zip(k[:3],l)))
        aa,bb=7-ra-ja,7-rb-jb
        parts[ra,rb,ja,jb]=ans*F(3,4)/(qq**2)*sab**(aa-1)*sbb**(bb-1)/(factorial(aa-1)*factorial(bb-1))
    return sparse(parts),sum(parts.values())
def run():
    p=ArgumentParser(description=__doc__);p.add_argument('root',type=Path);arg=p.parse_args()
    P.use_base(arg.root)
    for shape in (((0,5,2,-3),(5,0,3,-4),(2,3,0,1),(-3,-4,1,0)),
                  ((0,3,1,-3),(3,0,5,-7),(1,5,0,2),(-3,-7,2,0))):
        G=[[F(shape[0][i]**2+shape[0][j]**2-shape[i][j]**2,2) for j in (1,2,3)] for i in (1,2,3)]
        assert P.det(G)!=0
        seed=seed_leading(shape,4)
        order=min((j+k for r,s,j,k in seed),default=5)
        seed={key:p for key,p in seed.items() if sum(key[2:])==order}
        print('first nonzero seed Laurent masks at decrement',order,[(r,len(p)) for r,p in sorted(seed.items())],flush=True)
        assert order==4 and list(seed)==[(1,1,2,2)] and len(seed[(1,1,2,2)])==102
        for a,b in ((1,1),(1,2),(3,5)):
            x,y=lead(shape,seed,F(a),F(b),(-2,2,6))
            assert not x and y==0
            print('exact subleading seed residue dies at joint-perimeter rank-two symbol',shape[0],a,b,flush=True)
if __name__=='__main__':run()
