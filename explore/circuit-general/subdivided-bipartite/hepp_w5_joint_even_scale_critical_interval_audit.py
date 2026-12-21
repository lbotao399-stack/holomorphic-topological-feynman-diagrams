"""Exact rational-interval critical audit for the completed joint scaled plane.

Accepts the eight exact vector coefficients. It first normalizes by pi^3,
then isolates the cubic projective gradient directions by rational boxes.
This is an algebraic audit only, not a physical integration.
"""
import argparse,json
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
import sympy as S

def pt(x):return F(x),F(x)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def mul(a,b):
    x=[p*q for p in a for q in b];return min(x),max(x)
def div(a,b):
    if b[0]<=0<=b[1]:raise ArithmeticError("interval division by possible zero")
    return mul(a,(1/b[1],1/b[0]))
def val(cs,x):
    a=pt(0)
    for c in cs:a=add(mul(a,x),c)
    return a
def sgn(a):
    return 1 if a[0]>0 else -1 if a[1]<0 else 0
def pi(n):
    def at(q):
        a=sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
        b=a+F((-1)**n,(2*n+1)*q**(2*n+1));return min(a,b),max(a,b)
    return add(mul(pt(8),at(3)),mul(pt(4),at(7)))
def sqrt(a,n=45):
    assert a[0]>0
    M=10**n;lo,hi=(isqrt(x.numerator*M*M//x.denominator) for x in a)
    return F(lo,M),F(hi+1,M)
def dec(a,n=13):
    m=10**n
    def p(x):
        v,w=divmod(abs(x),m);return ("-" if x<0 else "")+str(v)+"."+str(w).zfill(n)
    return [p((a[0]*m).__floor__()),p((a[1]*m).__ceil__())]

class Retry(Exception):pass

def bracketing(poly,z,X,intervals_eps=F(1,10**28)):
    P=S.Poly(poly,z);degree=P.degree()
    if degree<1:raise ValueError("unexpected constant or identically zero eliminant")
    # Signs of exact PI-dependent coefficients use rational enclosing operations.
    XX=S.Symbol("X")
    cc=[val([pt(F(w)) for w in S.Poly(q,XX).all_coeffs()],X) for q in P.all_coeffs()]
    if not sgn(cc[0]):raise Retry
    d=S.discriminant(poly,z)
    if d==0:raise ValueError("symbolically multiple eliminant; special branch needed")
    ds=sgn(val([pt(F(w)) for w in S.Poly(d,XX).all_coeffs()],X))
    if not ds:raise Retry
    if degree==3:nreal=3 if ds>0 else 1
    elif degree==2:nreal=2 if ds>0 else 0
    elif degree==1:nreal=1
    else:raise ValueError("unexpected degree")
    # Use rational exact roots of the midpoint-coefficient approximant only
    # to propose separated boxes, then prove each box by true interval signs.
    approx=S.Poly.from_list([S.Rational((a+b)/2) for a,b in cc],gens=z)
    candidates=approx.intervals(eps=S.Rational(intervals_eps/10))
    if len(candidates)!=nreal:raise Retry
    ans=[]
    for (a,b),m in candidates:
        if m!=1:raise Retry
        lo,hi=F(a)-intervals_eps,F(b)+intervals_eps
        if sgn(val(cc,pt(lo)))*sgn(val(cc,pt(hi)))!=-1:raise Retry
        if ans and lo<=ans[-1][1]:raise Retry
        ans.append((lo,hi))
    return ans

def audit(obj):
    X,z,s,t=S.symbols("X z s t")
    data=obj["coefficients"]
    def v(k):return sum(S.Rational(a)*X**i for i,a in enumerate(data[k]))
    A=v("c^4s")*s+v("c^4t")*t;B=v("c^2s")*s+v("c^2t")*t
    C=sum(v("c^2s"+("^"+str(3-j) if 3-j!=1 else "")+
              (("t"+("^"+str(j) if j!=1 else "")) if j else ""))*s**(3-j)*t**j
          for j in range(3))+v("c^2t^3")*t**3
    a=[S.diff(A,k) for k in (s,t)];b=[S.diff(B,k) for k in (s,t)]
    det_ab=S.expand(a[0]*b[1]-a[1]*b[0])
    Cg=[S.diff(C,k) for k in (s,t)]
    h=[5*A*b[k]-2*B*a[k] for k in (0,1)]
    G=S.expand(Cg[0]*h[1]-Cg[1]*h[0])
    Gz=G.subs({s:1,t:z})
    if G.subs({s:0,t:1})==0:
        raise ValueError("vertical critical candidate needs explicit treatment")
    Cz=S.expand(C.subs({s:1,t:z}));Az=A.subs({s:1,t:z});Bz=B.subs({s:1,t:z})
    def go(n):
        pp=pi(n);pi3=mul(mul(pp,pp),pp);XX=mul(pp,pp)
        def vv(expr,z0=pt(0)):
            coeff=[val([pt(F(q)) for q in S.Poly(a,X).all_coeffs()],XX)
                   for a in S.Poly(S.expand(expr),z).all_coeffs()]
            return val(coeff,z0)
        sep=vv(det_ab)
        if not sgn(sep):raise Retry
        roots=bracketing(Gz,z,XX)
        records=[];cnt=0
        for box in roots:
            u=div(mul(pt(F(-2,5)),vv(Bz,box)),vv(Az,box))
            r2=div(mul(pt(F(-1,5)),vv(Bz,box)),vv(Cz,box))
            if not sgn(u) or not sgn(r2):raise Retry
            rec={"projective_direction_t_over_s":dec(box),"c_squared":dec(u),"radius_squared_s_coordinate":dec(r2)}
            if sgn(u)>0 and sgn(r2)>0:
                c=sqrt(u);s0=sqrt(r2);t0=mul(box,s0)
                lev=mul(pi3,mul(pt(-2),mul(u,mul(mul(r2,s0),vv(Cz,box)))))
                # The two radial/even-scale Hessian directions have sign A(z).
                # The angular sign is sign(K)*sign(G'/ (A*B*C)).
                ang=sgn(lev)*sgn(div(vv(S.diff(Gz,z),box),mul(vv(Az,box),mul(vv(Bz,box),vv(Cz,box)))))
                pair=sgn(vv(Az,box))
                if not ang or not pair or not sgn(lev):raise Retry
                rec.update({"admissible":True,"positive_s_and_c":{"c":dec(c),"s":dec(s0),"t":dec(t0),"level":dec(lev)},
                    "morse_index_at_positive_s":int(ang<0)+2*int(pair<0),"number_of_sign_variants":4})
                cnt+=4
            else:rec["admissible"]=False
            records.append(rec)
        rootC=bracketing(Cz,z,XX)
        assert len(rootC)==1
        w=div(neg(vv(Bz,rootC[0])),vv(Az,rootC[0]))
        if not sgn(w):raise Retry
        return {"midpoint_ear_covector_independence_determinant_normalized":dec(sep),
            "candidate_projective_roots":records,"off_c0_critical_count":cnt,
            "asymptote_tangent_common_slice_if_positive_u":dec(w) if sgn(w)>0 else None,
            "algebraic_common_slice_u":dec(w)}
    for n in (64,96,144,200):
        try:return go(n)
        except Retry:pass
    raise ArithmeticError("could not separate diagnostic interval bounds")

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("joint",type=Path);a=p.parse_args()
    q=json.loads(a.joint.read_text())
    if q["quantity"]!="joint_even_scale_ear_center_amplitude_eight_exact_coefficients":raise ValueError("wrong exact form")
    print(json.dumps(audit(q),indent=2,sort_keys=True))
if __name__=="__main__":main()
