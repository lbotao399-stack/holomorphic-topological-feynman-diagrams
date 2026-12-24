"""Rational-interval certification of the four physical source-plane critical points.

Uses pinned exact (pi^3,pi^5,pi^7) coefficients, not a physical integrator.
Optional --plane verifies the numerical input against the combined receipt.
"""
import argparse,json
from fractions import Fraction as F
from pathlib import Path
from sympy import integer_nthroot

P={
 "s^1t^0":("-25061117/5613300","379021/2993760","58717/1774080"),
 "s^0t^1":("26734157/11226600","-1408013/59875200","-77347/3548160"),
 "s^3t^0":("4336/10395","-2549/138600","-179/73920"),
 "s^2t^1":("-18383/5775","632/14175","3329/118272"),
 "s^1t^2":("5353451/1403325","-474137/1871100","-4019/295680"),
 "s^0t^3":("-70243/42525","29263/415800","811/84480"),
}

def pt(x):return F(x),F(x)
def add(A,B):return A[0]+B[0],A[1]+B[1]
def neg(A):return -A[1],-A[0]
def sub(A,B):return add(A,neg(B))
def mul(A,B):
    v=[x*y for x in A for y in B];return min(v),max(v)
def div(A,B):
    assert not B[0]<=0<=B[1]
    return mul(A,(1/B[1],1/B[0]))
def ipow(A,n):
    p=pt(1)
    for _ in range(n):p=mul(p,A)
    return p
def together(*xs):
    s=pt(0)
    for x in xs:s=add(s,x)
    return s
def sign(A):
    if A[0]>0:return 1
    if A[1]<0:return -1
    return 0
def intersect(A,B):
    C=max(A[0],B[0]),min(A[1],B[1])
    assert C[0]<=C[1]
    return C
def atan(q,n):
    a=sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
    b=a+F((-1)**n,(2*n+1)*q**(2*n+1))
    return min(a,b),max(a,b)
def pi_box():
    return add(mul(pt(8),atan(3,104)),mul(pt(4),atan(7,104)))
def only_positive_root(A,n,digits=70):
    assert A[0]>0
    S=10**digits
    def lower(x):return integer_nthroot(x.numerator*S**n//x.denominator,n)[0]
    return F(lower(A[0]),S),F(lower(A[1])+1,S)
def value(cs,z):
    y=pt(0)
    for c in reversed(cs):y=add(mul(y,z),c)
    return y
def dec(A,digits=15):
    S=10**digits
    def t(q):
        a,b=divmod(abs(q),S); return ("-" if q<0 else "")+str(a)+"."+str(b).zfill(digits)
    return [t((A[0]*S).__floor__()),t((A[1]*S).__ceil__())]

def compute():
    pi=pi_box();X=ipow(pi,2);pi3=ipow(pi,3)
    physical={k:mul(value([pt(F(w)) for w in v],X),pi3) for k,v in P.items()}
    A0,B0,C0,D0=[physical[k] for k in ("s^3t^0","s^2t^1","s^1t^2","s^0t^3")]
    ell,m=[physical[k] for k in ("s^1t^0","s^0t^1")]
    f=lambda z:value([A0,B0,C0,D0],pt(z))
    r,s=F(-378095,10**6),F(-378094,10**6)
    assert sign(f(r))==1 and sign(f(s))==-1
    for _ in range(175):
        z=(r+s)/2;sg=sign(f(z));assert sg
        if sg>0:r=z
        else:s=z
    a=(r,s)
    # eta=alpha*s-t and C=eta*(A s^2+2 B s eta+G eta^2)
    A=neg(together(B0,mul(pt(2),mul(C0,a)),mul(pt(3),mul(D0,ipow(a,2)))))
    B=mul(pt(F(1,2)),add(C0,mul(pt(3),mul(D0,a))))
    G=neg(D0)
    g=sub(G,div(ipow(B,2),A))
    lam=add(ell,mul(m,a))
    rootA=only_positive_root(A,2)
    rootg=only_positive_root(g,6)
    rootg3=ipow(rootg,2)
    p=div(mul(lam,rootg),rootA)
    q=neg(div(add(m,mul(lam,div(B,A))),rootg3))
    assert sign(p)==-1 and sign(q)==-1
    sd=sub(ipow(q,2),mul(pt(3),ipow(p,2)))
    d=only_positive_root(sd,2)
    up=div(add(neg(q),d),pt(6))
    um=div(ipow(p,2),mul(pt(12),up))
    assert sign(sub(up,um))==1
    points={}
    for typ,u in (("minimum",up),("negative_saddle",um)):
        y=only_positive_root(u,2)
        x=div(neg(p),mul(pt(2),y))
        eta=div(y,rootg3)
        s=sub(div(mul(x,rootg),rootA),mul(div(B,A),eta))
        t=sub(mul(a,s),eta)
        lev=mul(pt(-2),mul(y,add(ipow(x,2),ipow(y,2))))
        # Independent original-coordinate gradient, value, and Morse signature.
        s2,t2=ipow(s,2),ipow(t,2);st=mul(s,t)
        ds=together(ell,mul(pt(3),mul(A0,s2)),mul(pt(2),mul(B0,st)),mul(C0,t2))
        dt=together(m,mul(B0,s2),mul(pt(2),mul(C0,st)),mul(pt(3),mul(D0,t2)))
        assert sign(ds)==sign(dt)==0
        hss=add(mul(pt(6),mul(A0,s)),mul(pt(2),mul(B0,t)))
        hst=mul(pt(2),add(mul(B0,s),mul(C0,t)))
        htt=add(mul(pt(2),mul(C0,s)),mul(pt(6),mul(D0,t)))
        dH=sub(mul(hss,htt),ipow(hst,2))
        assert sign(dH)==(1 if typ=="minimum" else -1)
        if typ=="minimum":assert sign(hss)==1
        rawlev=together(mul(ell,s),mul(m,t),mul(A0,ipow(s,3)),
            mul(B0,mul(s2,t)),mul(C0,mul(s,t2)),mul(D0,ipow(t,3)))
        lev=intersect(lev,rawlev)
        assert sign(lev)==-1
        points[typ]=(s,t,lev,dH)
    assert sign(sub(points["negative_saddle"][2],points["minimum"][2]))==1
    points["maximum"]=tuple(neg(q) if i<3 else q for i,q in enumerate(points["minimum"]))
    points["positive_saddle"]=tuple(neg(q) if i<3 else q for i,q in enumerate(points["negative_saddle"]))
    return {"canonical_p":dec(p),"canonical_q":dec(q),"canonical_discriminant_q2_minus_3p2":dec(sd),
        "cubic_null_slope":dec(a),
        "critical_points":{k:{"s":dec(v[0]),"t":dec(v[1]),"level":dec(v[2]),"original_hessian_determinant":dec(v[3])}
                           for k,v in points.items()},
        "topology":{"extremum_levels":"unbounded component plus an isolated point",
                   "saddle_levels":"one unbounded nodal component with an attached loop",
                   "saddle_extremum_open_bands":"one unbounded component plus one compact oval",
                   "all_other_regular_levels":"one unbounded smooth component"}}

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("--plane",type=Path);a=ap.parse_args()
    if a.plane:
        d=json.loads(a.plane.read_text())
        if d["coefficient_basis"]!=["pi^3","pi^5","pi^7"] or {k:tuple(map(F,v)) for k,v in d["coefficients"].items()}!={k:tuple(map(F,v)) for k,v in P.items()}:
            raise ValueError("plane receipt differs from pinned exact data")
    print(json.dumps(compute(),indent=2,sort_keys=True))
if __name__=="__main__":main()
