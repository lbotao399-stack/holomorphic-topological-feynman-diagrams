#!/usr/bin/env python3
"""Verify the signed-line witness using rational profiles."""
from verify_zero_edge import *
def raw_pairs(a,q,delta):
    d0,d1=delta
    if sum(a[i] for i in (0,1,4,5))!=2*q-d0 or sum(a[i] for i in (0,2,6,7))!=2*q-d1:return
    if not valid(R,a,q):return
    b=[q-i for i in a]
    w=[b[1]+b[2],b[4]+b[6],b[5]+b[7]]
    h=2*q+d0+d1-b[0]-w[2]
    eff={}
    for (i,j,*nu),ratio in pol(q,d0,d1):
        ra=(b[0],b[1],b[4],b[2],b[6],q-h)
        ra=tuple(q-x+k for x,k in zip(ra,(*nu,-sum(nu))))
        hp=h-d0-d1+i+j
        rb=(a[3],a[8],a[9],q-hp,q-(w[0]-hp+i),q-(w[1]-hp+j))
        eff[ra,rb]=eff.get((ra,rb),0)+ratio
    eff={k:v for k,v in eff.items() if v}
    if any(not screen(B,rb,q) for ra,rb in eff):return
    return eff


from collections import defaultdict
def pmul(a,b,maxd=None):
    n=len(a)+len(b)-1
    if maxd is not None:n=min(n,maxd+1)
    c=[F(0) for _ in range(n)]
    for i,x0 in enumerate(a):
        for j,y0 in enumerate(b[:n-i]):
            c[i+j]+=x0*y0
    return c

@lru_cache(None)
def wheel_coeff(q,key):
    N=dict(key)
    pri={}
    for j,n in N.items():
        h=[F(1)]
        for l,m in N.items():
            if l!=j:
                h=pmul(h,[F((-1)**k*comb(m+k-1,k),(j-l)**(m+k)) for k in range(n)],n-1)
        h += [0]*(n-len(h))
        for k in range(1,n+1):pri[j,k]=h[n-k]
    blocks=defaultdict(F)
    for (j,k),a in pri.items():
        for (l,t0),b in pri.items():
            blocks[j-l,k+t0-1]+=(-1)**(sum(N.values())+t0)*comb(k+t0-2,k-1)*a*b
    poles=defaultdict(F);poly=defaultdict(F)
    for (h,m),v in blocks.items():
        if not v:continue
        # M(h+x)
        p0=[F(2,factorial(2*q-2))]
        for j in range(q-1):
            p0=pmul(p0,[h*h-j*j,2*h,1])
        for i,c in enumerate(p0):
            if i<m:poles[h,m-i]+=c*v
            else:
                for k in range(i-m+1):
                    poly[k]+=c*v*comb(i-m,k)*(-h)**(i-m-k)
    assert not any(poly.values())
    coeff=defaultdict(F)
    for (h,m),v in poles.items():
        assert q-1-h>=1
        coeff[m]+=v
        coeff[0]-=v*sum((F(1,j**m) for j in range(1,q-1-h)),F(0))
    assert coeff.pop(1,0)==0
    return tuple((k,a) for k,a in coeff.items() if a)

def tetrahedron(edges,a,q):
    all_v=sorted({i for e in edges for i in e})
    lookup=dict(zip(edges,a))
    def edge(i,j):return lookup[tuple(sorted((i,j)))]
    hub,*rim=all_v
    spokes=[q-edge(hub,i) for i in rim]
    r=[q-edge(i,j) for i,j in zip(rim,rim[1:]+rim[:1])]
    ds=[q-1-p for p in r]
    cs=[sum(2*q-2*spokes[j]-r[j-1]-r[j] for j in range(i+1)) for i in range(3)]
    assert cs[-1]==0
    loc=[j for c,d in zip(cs,ds) for j in range(c-d,c+d+1,2)]
    N=Counter((i-min(loc))//2 for i in loc)
    pre=prod(gamma(b)*factorial(d) for b,d in zip(spokes,ds))
    return sum(pre*v*(s.Symbol('z'+str(k)) if k else 1) for k,v in wheel_coeff(q,tuple(sorted(N.items()))))


def chain(q,a,b):
    if not(0<a<q and 0<b<q and a+b>q):
        raise ValueError((a,b))
    return F(gamma(q-a)*gamma(q-b)*gamma(a+b-q),
             gamma(a)*gamma(b)*gamma(2*q-a-b))


def tensor(q,a,b,m):
    assert 0<a<q and 0<b<q and a+b>q+m
    for j in range(m+1):
        c=a+b-q-j
        for l1 in range(m-j+1):
            for l2 in range(m-j-l1+1):
                l3=m-j-l1-l2
                multinomial=F(((-1)**l3)*comb(m,j)*prod(q+m-j+k for k in range(j))*factorial(m-j),
                              factorial(l1)*factorial(l2)*factorial(l3))
                p1,p2=q-b+j+l1+l3,q-a+j+l2+l3
                yield l1,l2,c-l3,multinomial*F(gamma(c)*gamma(p1)*gamma(p2),
                                             gamma(a)*gamma(b)*gamma(p1+p2))


@lru_cache(None)
def j_negative(edges,alpha,q):
    ww=dict(zip(edges,(q-z for z in alpha)))
    def get(x,y):
        return ww[tuple(sorted((x,y)))]
    neg=[(edge,-value) for edge,value in ww.items() if value<0]
    if not neg:
        # Resolve this module's faster wheel, not the imported verifier's wheel.
        if min(ww.values())>0:
            return F(gamma(q),prod(gamma(v) for v in ww.values()))*tetrahedron(edges,alpha,q)
        return jz(edges,alpha,q)
    for (x0,y0),m in neg:
        vtx=tuple(sorted({i for e in edges for i in e}-{x0,y0}))
        for x,y in [(x0,y0),(y0,x0)]:
            for u,v in [vtx,vtx[::-1]]:
                a,b,b2,c2=get(x,u),get(x,v),get(y,v),get(u,v)
                if not(0<a<q and 0<b<q and a+b>q+m):
                    continue
                try:
                    return sum( coeff*chain(q,b2-l2,c2+c)
                                for _,l2,c,coeff in tensor(q,a,b,m) )
                except ValueError:
                    pass
    raise ValueError(("all negative-power routes failed",edges,alpha,q))


if __name__ == "__main__":
    for q,a,b,m in [(4,3,3,1),(6,5,5,2),(7,6,5,3)]:
        ss=list(tensor(q,a,b,m))
        assert sum(c for l,_,_,c in ss if l==0)==chain(q,a-m,b)
        assert sum(c for _,l,_,c in ss if l==0)==chain(q,a,b-m)
    q=6
    a=(1,5,1,1,3,1,3,5,5,5)  # swap right vertices 4 and 5
    assert valid(R,a,q)
    ff=raw_pairs(a,q,(2,2))
    assert len(ff)==690
    assert sum(max(u)>q for u,_ in ff)==90
    res=F(prod(gamma(q-i) for i in a),gamma(q))*sum(
      c*j_negative(A,u,q)*j_negative(B,w,q) for (u,w),c in ff.items())
    z3=s.Symbol("z3")
    assert s.expand(res+109*z3**2/210210-2400641*z3/1362160800+F(8813712709,9415255449600))==0
    print("690 accepted terms, 90 negative-power routes, exact residue:",s.expand(res))
