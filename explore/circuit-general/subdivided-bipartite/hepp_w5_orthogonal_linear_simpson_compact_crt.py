"""Read-only independent W5 ear-Simpson orthogonal-linear CRT replay.

Only compact pinned mode, jet, and order-three double-endpoint receipts are
read. The n-coordinate sum uses exact shift plus explicit binomial inverse
factors, not the backend's y-coordinate Horner or n-principal-part routine.
"""
import argparse
from ast import literal_eval
from fractions import Fraction as F
from itertools import combinations
from math import comb,factorial,prod
from pathlib import Path
from hashlib import sha256
import json
import sys
import sympy as S

TAG="linear-S-plus-tA-orthogonal-1-minus1-ear-simpson-pack-div48-20261221"
W4_TAG="linear-S-plus-tA-orthogonal-1-minus1-source-20261221"
EAR="simpson_0_half_1_weights_1_4_1_over_6"
W5_SCALE=F(5,4)
POWERS={0:2}|{z*z:3 if z%2 else 5 for z in range(1,15)}
D0=480*prod(range(1,16,2))**5*2**14*factorial(14)
def row(text,key):
    vals=[l[len(key)+1:] for l in text.splitlines() if l.startswith(key+" ")]
    assert len(vals)==1,key
    return vals[0]

def load(paths,quantity,V,sha,projector_sha):
    out={}
    for p in paths:
        d=json.loads(p.read_text())
        if (d["source_tag"],d["state_sha256"],d["quantity"],d["physical_w5_scale"],d["integer_pack_divisor"],d["ear_source_average"])!=(TAG,sha,quantity,"5/4",48,EAR):
            raise ValueError(f"receipt provenance mismatch: {p}")
        digest=d.get("projectors_sha256")
        if digest!=projector_sha:
            raise ValueError(f"receipt projector digest mismatch: {p}")
        for k,v in d["payload"].items():
            i=int(k); w=V(v)
            if i in out and out[i]!=w:raise ValueError(f"conflicting receipt row {i}")
            out[i]=w
    return out

def residues_in_n(P,powers,D0):
    n=S.Symbol("n"); y=P.gens[0]
    N=S.Poly(P.as_expr().subs(y,(2*n+15)**2),n,domain=S.QQ)
    a={F(15,2):2*powers[0]}
    for r,m in powers.items():
        if r:
            z=int(r**0.5);assert z*z==r
            for sign in (-1,1):a[F(15+sign*z,2)]=m
    assert N.degree()<sum(a.values())
    scale=D0*4**sum(powers.values())
    out=[]
    for c,m in sorted(a.items()):
        shifted=N.shift(-c)
        v=[F(shifted.nth(i))/scale for i in range(m)]
        for b,p in a.items():
            if b==c:continue
            # Multiply by truncated series (n+b)^(-p) around n=-c.
            q=[F((-1)**j*comb(p+j-1,j),1)/(b-c)**(p+j) for j in range(m)]
            v=[sum(v[i]*q[j-i] for i in range(j+1)) for j in range(m)]
        out.extend((c,m-i,v[i]) for i in range(m))
    # Partial fractions should agree with the original object at fresh n.
    for j in (-31,-19,29,37,48):
        d=D0*prod(((2*j+15)**2-r)**m for r,m in powers.items())
        assert sum(v/(j+b)**k for b,k,v in out)==F(N.eval(j),d)
    return out

def sum_residues(rows):
    z=[F(0)]*4;odd={};harm=F(0);log=F(0)
    for b,k,c in rows:
        base=F(1,2) if b.denominator==2 else F(1)
        z[0]-=c*sum((base+i)**(-k) for i in range(int(b-base)))
        if k==1:
            harm+=c
            if base==F(1,2):log+=2*c
        else:
            c*=2**k-1 if base==F(1,2) else 1
            if k%2:odd[k]=odd.get(k,F(0))+c
            else:z[k//2]+=c
    assert harm==log==0 and not any(odd.values())
    return z


def read_inputs(args):
    root=args.root; sha=args.sha256
    if len(sha)!=64 or set(sha)-set("0123456789abcdef"):
        raise ValueError("expected externally pinned lowercase state SHA-256")
    raw=(args.projectors or root/"projectors-simpson.log").read_bytes()
    pdig=sha256(raw).hexdigest()
    raw=raw.decode()
    if (row(raw,"CUBIC_PHYSICAL_SOURCE_TAG"),row(raw,"PHYSICAL_W5_SCALE_FROM_INTEGER_ARCHIVE"),
            row(raw,"PHYSICAL_W5_EAR_SOURCE_AVERAGE"))!=(TAG,"5/4",EAR):
        raise ValueError("projector source/scale/ear quadrature mismatch")
    loaded=row(raw,"loaded cubic packed state archive").split()
    if len(loaded)!=2 or loaded[1]!=sha:
        raise ValueError("projector state archive mismatch")
    node={int(k):int(v) for k,v in json.loads(row(raw,"CUBIC_PHYSICAL_POLE_NODE_JSON")).items()}
    if node.keys()!=POWERS.keys() or node[196]!=0 or int(row(raw,"CUBIC_PHYSICAL_ENDPOINT_DERIVATIVE"))!=0:
        raise ValueError("bad structural pole/endpoint projectors")
    rho,A,B,*_=row(raw,"CUBIC_PHYSICAL_LEADING_EXPONENT_AND_COEFFS").split()
    rho,A,B=int(rho),F(A),F(B)
    if rho%2 or rho>-6:
        raise ValueError("asymptotic envelope incompatible with degree-55 bound")
    top=58+rho//2
    fit=top-33
    if fit<=0:raise ValueError("insufficient polynomial dimension for this CRT path")
    end=json.loads((args.endpoint or root/"direct-double.json").read_text())
    if (end["source_tag"],end["state_sha256"],end["quantity"],end["Y"],end["states"],
        end["physical_w5_scale"],end["integer_pack_divisor"],end["ear_source_average"]) != (
          TAG,sha,"independent_double_endpoint_x7",196,int(loaded[0]),"5/4",48,EAR):
        raise ValueError("direct double-endpoint provenance mismatch")
    a3=int(end["P_coefficient_(y-196)^3"])
    Drest=prod((196-r)**m for r,m in POWERS.items() if r!=196)
    if F(end["x_double_coefficient_at_7"])*56**2*D0*Drest!=a3:
        raise ValueError("direct double coefficient does not match raw Taylor slot")
    dp=(root/"by-node").glob("numerator_first_derivatives-*.json")
    mp=(root/"by-node").glob("exact_modes-*.json")
    jets=load(dp,"numerator_first_derivatives",int,sha,pdig)
    values=load(mp,"exact_modes",F,sha,pdig)
    if set(jets)-set(node) or any(i<0 for i in values):
        raise ValueError("extraneous derivative or mode index")
    missing_jets=sorted(set(node)-set(jets))
    missing_modes=sorted(set(range(fit+2))-set(values))
    if missing_jets or missing_modes:
        print(json.dumps({"status":"not_ready","fit":fit,
              "missing_first_derivative_nodes":missing_jets,"missing_contiguous_modes":missing_modes}))
        return None
    if jets[196]!=0:raise ValueError("first derivative at y=196 must vanish")
    return sha,pdig,node,jets,values,top,A,B,a3,fit

def multiply(p,q,upto=None):
 n=len(p)+len(q)-1
 if upto is not None:n=min(n,upto)
 w=[F(0)]*n
 for i,u in enumerate(p):
  if not u:continue
  for j,v in enumerate(q[:max(0,n-i)]):w[i+j]+=u*v
 return w
def inverse(a,k):
 b=[1/a[0]]
 for i in range(1,k):
  b.append(-sum(a[j]*b[i-j] for j in range(1,i+1) if j<len(a))/a[0])
 return b
def horner_at(a,y,k):
 c=[F(0)]*k
 for v in reversed(a):
  for j in reversed(range(1,k)):c[j]=c[j]*y+c[j-1]
  c[0]=c[0]*y+v
 return c
def hz(u,k):
 # rationals plus the relevant ordinary-zeta coefficient; for k=1 omit
 # common divergent harmonic term and its fractional-class log-2 term.
 assert u>0 and u.denominator in (1,2)
 if u.denominator==1:return -sum(F(1,j**k) for j in range(1,int(u))),1
 return -sum(1/F(2*j+1,2)**k for j in range(int(u-F(1,2)))),2**k-1
def kern(a,t,lam,K):
 Z=[F(0)]*(K+1)
 if not a:
  u,c=hz(lam,2*t);Z[0]=u;Z[t]=c
  return Z
 for k in range(1,t+1):
  w=F((-1)**(t-k)*comb(2*t-k-1,t-k),1)/(2*a)**(2*t-k)
  p,h=hz(lam-a,k);r,j=hz(lam+a,k)
  Z[0]+=w*(p+(-1)**k*r)
  if k%2:
   assert h==j
  else:Z[k//2]+=w*(h+j)
 return Z

def exact_wheel_only(p, d):
    """No use of a helper that assembles the old source normalization."""
    from math import isqrt, comb
    from sympy import factor_list
    D0=480*prod(range(1,16,2))**5*2**14*factorial(14)
    assert p.degree() < d.degree()
    lc, fs = factor_list(d)
    assert lc==1
    factors={}
    for f,k in fs:
        assert f.degree()==1 and f.LC()==1
        r=-int(f.nth(0))
        assert r>=0 and isqrt(r)**2==r and isqrt(r)<=14
        factors[r]=k
    coeff=list(reversed(list(map(F,p.all_coeffs()))))
    z=[F(0)]*4
    for r,k in factors.items():
        u=[F(1)]
        for b,m in factors.items():
            if b!=r:
                u=multiply(u,[F(comb(m,j)*(r-b)**(m-j)) for j in range(min(m,k-1)+1)],k)
        v=multiply(horner_at(coeff,F(r),k),inverse(u,k),k)
        for j,c in enumerate(v):
            for i,w in enumerate(kern(F(isqrt(r),2),k-j,F(15,2),3)):
                z[i]+=c*w/(4**(k-j)*D0)
    return z

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root",type=Path)
    ap.add_argument("--sha256",required=True)
    ap.add_argument("--projectors",type=Path)
    ap.add_argument("--endpoint",type=Path)
    ap.add_argument("--w4",type=Path)
    ap.add_argument("--check-ready",action="store_true",help="verify input coverage without fitting")
    args=ap.parse_args()
    batch=read_inputs(args)
    if batch is None:return 75
    sha,pdig,node,jets,values,top,A,B,a3,fit=batch
    heldouts=sorted(set(values)-set(range(fit)))
    if args.check_ready:
        print(json.dumps({"status":"ready","fit":fit,"heldouts":heldouts}));return 0
    y=S.Symbol("y")
    D=S.Poly(prod((y-r)**m for r,m in POWERS.items()),y,domain=S.QQ)
    ca=D0*4**(58-top)*A
    cb=D0*4**(59-top)*B+ca*D.nth(57)
    fixed=S.Poly(ca*y**top+cb*y**(top-1),y,domain=S.QQ)
    assert ca.denominator==cb.denominator==1
    ms={k:4 if k==196 else 2 for k in node}
    J=S.Poly(prod((y-r)**m for r,m in ms.items()),y,domain=S.QQ)
    R=S.Poly(0,y,domain=S.QQ)
    for r,m in ms.items():
        g=S.Poly((y-r)**m,y,domain=S.QQ)
        f=node[r]+jets[r]*(y-r)+(a3*(y-r)**3 if r==196 else 0)
        local=(S.Poly(f,y,domain=S.QQ)-fixed).rem(g)
        q=J.exquo(g)
        R+=(local*q.invert(g)).rem(g)*q
    R=R.rem(J)
    assert J.degree()==32 and top==J.degree()+fit+1
    target=[]
    for n in range(fit):
        r=(2*n+15)**2
        q=F(D0*D.eval(r))*values[n]
        target.append((r,(q-fixed.eval(r)-R.eval(r))/J.eval(r)))
    Q=S.Poly(S.interpolate(target,y),y,domain=S.QQ)
    P=fixed+R+J*Q
    assert P.degree()<=top and all(w.q==1 for w in P.all_coeffs())
    assert P.diff((y,2)).eval(196)==0
    assert P.diff((y,3)).eval(196)==factorial(3)*a3
    assert all(P.eval(r)==node[r] and P.diff().eval(r)==jets[r] for r in node)
    assert all(F(P.eval((2*n+15)**2),D0*D.eval((2*n+15)**2))==v for n,v in values.items())
    terms=sorted(ms.items())+[((2*n+15)**2,1) for n in range(fit)]
    rank_det=prod(pow(b-a,ma*mb,65537) for (a,ma),(b,mb) in combinations(terms,2))%65537
    assert rank_det
    g=S.gcd(P,D)
    z_y=exact_wheel_only(P.exquo(g),D.exquo(g))
    z_n=sum_residues(residues_in_n(P,POWERS,D0))
    assert z_y==z_n and z_y[3]==0
    phys=[w*W5_SCALE for w in z_y]
    result={"quantity":"orthogonal_linear_certificate","source_tag":TAG,
            "state_sha256":sha,"projectors_sha256":pdig,"physical_w5_scale":"5/4",
            "integer_pack_divisor":48,"ear_source_average":EAR,"payload":{
          "mode_fit_count":fit,"independent_holdout_mode_indices":heldouts,
          "rank_certificate":{"rank":J.degree()+fit,"prime":65537,"det_mod_prime":rank_det},
          "numerator_sha256":sha256(",".join(map(str,P.all_coeffs())).encode()).hexdigest(),
          "endpoint_raw_Taylor_order3":str(a3),
          "W5_raw_pi3_times_1_zeta2_zeta4_zeta6":list(map(str,z_y)),
          "W5_physical_pi3_times_1_zeta2_zeta4_zeta6":list(map(str,phys))}}
    w4=args.w4 or args.root/"w4-linear.log"
    if w4.exists():
        raw=w4.read_text()
        if row(raw,"CUBIC_PHYSICAL_SOURCE_TAG")!=W4_TAG:raise ValueError("W4 source mismatch")
        w4_vec=list(map(F,literal_eval(row(raw,"PHYSICAL_W4_ORTHOGONAL_LINEAR_PI3_PI5"))))
        m7=literal_eval(row(raw,"W4_linear_M7").split(" monomials ")[0])
        if w4_vec!=[F(x)*F(2,3) for x in m7]:
            raise ValueError("raw M7 normalization mismatch")
        result["payload"]["W4_s1_pi3_pi5"]=list(map(str,w4_vec))
        result["payload"]["full_s1_pi3_pi5_pi7"]=list(map(str,[phys[0]+w4_vec[0],phys[1]/6+w4_vec[1],phys[2]/90]))
    print(json.dumps(result,sort_keys=True))
    return 0

if __name__=="__main__":sys.exit(main())
