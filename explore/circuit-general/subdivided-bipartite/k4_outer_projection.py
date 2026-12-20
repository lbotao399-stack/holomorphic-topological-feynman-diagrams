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

@lru_cache(None)
def star(pattern,vertices,shape,mark):
    state=Counter()
    def rec(A,beta,ell,xyz,w):
        if not A:
            state[beta,ell,xyz]+=w
            return
        (k,i),tail=A[0],A[1:]
        for j in range(3):
            if j==i:continue
            for p,v in ((vertices[i],w),(vertices[j],-w)):
                if p:
                    rec(tail,bump(beta,j),ell+1,bump(xyz,3*k+p-1),v)
        if k==0:
            for j,(l,_) in enumerate(tail):
                if l==0:
                    rec(tail[:j]+tail[j+1:],beta,ell+1,xyz,w/2)
    rec(tuple((c,i) for i,c in enumerate(pattern))+(((1,mark),) if mark is not None else ()),(0,0,0),0,(0,)*6,F(1))
    out=Counter()
    sides=tuple(F(shape[vertices[i]][vertices[j]]) for i,j in ((1,2),(0,2),(0,1)))
    for (k,ell,xyz),w in sparse(state).items():
        value=0
        for e,v in P.star(tuple(F(3,2)+p+int(i==mark) for i,p in enumerate(k)),F(3,2)+ell).items():
            value+=v*P.prod(a**b for a,b in zip((*sides,sum(sides)),e))
        out[xyz]+=w*value
    return sparse(out)

def full_cofactor(seed_signs):
    families=((0,2,3),(1,2,3),(0,2,3),(1,2,3))
    edges=((0,1),)+tuple((families[j][i],4+j) for i in range(3) for j in range(4))
    edges+=tuple((i,j) for j in (8,9) for i in range(4))
    V=(13,14,17,18)
    W=range(1,21);idx={i:j+4 for j,i in enumerate(W)}
    C=P.Graph(10,edges).cycle_matrix()
    @lru_cache(None)
    def det(s):return int(P.det([[r[e] for e in s] for r in C]))
    def test(t):
        h=tuple(i for i in W if i not in t)
        return P.perm_sign((*[idx[i] for i in t],0,1,2,3,*[idx[i] for i in h]))*det(t)*det((*V,*h))
    count=0
    for t,s in seed_signs:
        for k,l in product((0,1),repeat=2):
            tt=tuple(sorted((*t,*V,15+k,19+l)))
            assert test(tt)==-s*(-1)**(k+l)
            count+=1
    assert count==864
    print('full twelve-loop signed leaf allocation controls',count,flush=True)

def seed(shape,replay_cofactor=False):
    # Gauge 01; four trivalent satellites: A=(0,2,3), B=(1,2,3), A, B.
    families=((0,2,3),(1,2,3),(0,2,3),(1,2,3))
    edges=((0,1),)+tuple((families[j][i],4+j) for i in range(3) for j in range(4))
    C=P.Graph(8,edges).cycle_matrix()
    I=range(1,13)
    def det(s):return int(P.det([[r[e] for e in s] for r in C]))
    out=Counter(); count=0; signs=[]
    for top in combinations(I,6):
        tail=tuple(i for i in I if i not in top)
        weight=P.perm_sign(tuple(e-1 for e in (*top,*tail)))*det(top)*det(tail)
        if weight:
            count+=1; signs.append((top,weight)); z={(0,)*6:weight}
            for j,v in enumerate(families):
                pattern=tuple(int(1+4*i+j not in top) for i in range(3))
                z=pmul(z,star(pattern,v,shape,1 if j<2 else None))
            out.update(z)
    assert count==216
    if replay_cofactor:full_cofactor(signs)
    print('seed signed cofactor pairs',count,flush=True)
    return sparse(out)

def probe(poly,z,C):
    # X_t=t2+t3-t0-t1, Y_z=z2-z3. Ground t0=z0=0.
    xt={(1,0,0):-1,(0,1,0):1,(0,0,1):1}
    xx=pmul(xt,xt)
    @lru_cache(None)
    def wick(a):
        if not any(a):return F(1)
        if sum(a)%2:return F(0)
        i=next(i for i,m in enumerate(a) if m)
        b=list(a);b[i]-=1
        val=0
        for j,m in enumerate(b):
            if m:
                c=list(b);c[j]-=1
                val+=m*C[i][j]*wick(tuple(c))
        return val
    ans=F(0)
    for p,w in poly.items():
        rest=w*P.prod(v**e for v,e in zip(z,p[3:]))*(z[1]-z[2])**2
        for q,u in xx.items():
            ans+=rest*u*wick(tuple(i+j for i,j in zip(p[:3],q)))
    return ans


def regular_log_poly(z):
    """Eight times the full one-leaf (1-x)log(1-x) coeff, divided by pi^(3/2)."""
    vals=(0,*z)
    t=[{}, {(1,0,0):1}, {(0,1,0):1}, {(0,0,1):1}]
    def lin(*items):
        out=Counter()
        for w,p in items:
            for k,v in p.items():out[k]+=w*v
        return sparse(out)
    def tone(a,b):
        da=lambda j:lin((1,t[j]),(-1,t[a]))
        za=lambda j:vals[j]-vals[a]
        bracket=lin((za(0)+za(1),da(b)),(-za(b),da(0)),(-za(b),da(1)))
        return pmul(pmul(da(0),da(1)),bracket)
    Xt=lin((1,t[2]),(1,t[3]),(-1,t[0]),(-1,t[1]))
    return lin((2*(vals[2]-vals[3]),Xt),(1,tone(2,3)),(-1,tone(3,2)))

def all_grades(pol,z,C):
    K=regular_log_poly(z)
    KK=pmul(K,K)
    @lru_cache(None)
    def wick(a):
        if not any(a):return F(1)
        if sum(a)%2:return F(0)
        i=next(i for i,m in enumerate(a) if m)
        b=list(a);b[i]-=1
        ans=0
        for j,m in enumerate(b):
            if m:
                c=list(b);c[j]-=1
                ans+=m*C[i][j]*wick(tuple(c))
        return ans
    ans=Counter()
    for p,x in pol.items():
        h=x*P.prod(m**r for m,r in zip(z,p[3:]))
        for q,y in KK.items():
            ans[(sum(p[:3])+sum(q))//2]+=h*y*wick(tuple(i+j for i,j in zip(p[:3],q)))
    return ans

def replay():
    a=ArgumentParser(description=__doc__);a.add_argument("root",type=Path);args=a.parse_args()
    P.use_base(args.root)
    regular=tuple(tuple(int(i!=j) for j in range(4)) for i in range(4))
    pol=seed(regular,True)
    assert len(pol)==662
    identity=[[F(int(i==j)) for j in range(3)] for i in range(3)]
    complete=[[F(1+int(i==j),8) for j in range(3)] for i in range(3)]
    x=probe(pol,(1,2,3),identity)
    y=probe(pol,(1,2,3),complete)
    assert x==F(916321,17496) and y
    print('formal paired elliptic master squared coefficient at regular terminal shape, pre-global orientation',x,y,flush=True)
    g=all_grades(pol,(1,2,3),complete)
    g=sparse(g)
    assert sum(g.values())==F(13677251,17915904)
    print('complete all-Wick-grades two-leaf logarithmic coefficient times 64, stripped pi powers',dict(sorted(g.items())),flush=True)

if __name__=="__main__":
    replay()
