"""Read-only W5 CRT replay using exact endpoint Taylor order four.

Uses compact receipts only; does not read the underlying state archive, launch
physical mode evaluation, or write files. The --sha256 argument pins the
external state archive identity; the actual projector log digest is checked
against each by-node receipt.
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

TAGS={
 "d":"cubic-S-plus-tA-source-20261221",
 "o":"cubic-S-plus-tA-orthogonal-1-minus1-source-20261221",
 "u":"cubic-S-plus-tA-reflection-odd-u-outer-source-20261221",
 "v":"cubic-S-plus-tA-reflection-odd-v-inner-source-20261221",
}
POWERS={0:2}|{z*z:3 if z%2 else 5 for z in range(1,15)}
D0=480*prod(range(1,16,2))**5*2**14*factorial(14)
def row(text,key):
    vals=[l[len(key)+1:] for l in text.splitlines() if l.startswith(key+" ")]
    assert len(vals)==1,key
    return vals[0]

def load(paths,quantity,V,tag,sha,projector_sha,legacy):
    out={}
    for p in paths:
        d=json.loads(p.read_text())
        if (d["source_tag"],d["state_sha256"],d["quantity"])!=(tag,sha,quantity):
            raise ValueError(f"receipt provenance mismatch: {p}")
        digest=d.get("projectors_sha256")
        if digest!=projector_sha and not (legacy and digest is None):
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
    tag=TAGS[args.axis]; sha=args.sha256
    raw=args.root.read_bytes()
    if sha256(raw).hexdigest()!=args.bundle_sha256:raise ValueError("bundle digest mismatch")
    data=json.loads(raw)
    if (data["source_tag"],data["state_sha256"])!=(tag,sha):raise ValueError("bundle source mismatch")
    pdig=data["projectors_sha256"]
    node={int(k):int(v) for k,v in data["exact_projector_nodes"].items()}
    if set(node)!=set(POWERS) or node[196]!=0 or int(data["endpoint_derivative"])!=0:raise ValueError("structural probe mismatch")
    rr,A,B=data["first_infinity_data"]
    rho,A,B=int(rr),F(A),F(B)
    if rho%2 or rho>-8:raise ValueError("asymptotic envelope")
    top=58+rho//2;fit=top-34
    end=data["direct_endpoint"]
    if (end["source_tag"],end["state_sha256"],end["quantity"],end["Y"])!=(tag,sha,"independent_simple_endpoint_x7",196):raise ValueError("endpoint scope")
    a4=int(end["P_coefficient_(y-196)^4"])
    Drest=prod((196-r)**m for r,m in POWERS.items() if r!=196)
    if F(end["x_residue_at_7"])*56*D0*Drest!=a4:raise ValueError("direct endpoint conversion defect")
    jets={int(k):int(v) for k,v in data["numerator_first_derivatives"].items()}
    values={int(k):F(v) for k,v in data["exact_modes"].items()}
    if set(jets)-set(node) or any(i<0 for i in values):
        raise ValueError("extraneous derivative or mode index")
    missing_jets=sorted(set(node)-set(jets))
    missing_modes=sorted(set(range(fit+2))-set(values))
    if missing_jets or missing_modes:
        print(json.dumps({"status":"not_ready","fit":fit,
              "missing_first_derivative_nodes":missing_jets,"missing_contiguous_modes":missing_modes}))
        return None
    if jets[196]!=0:raise ValueError("first derivative at y=196 must vanish")
    return tag,sha,pdig,node,jets,values,top,A,B,a4,fit

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("axis",choices=tuple(TAGS))
    ap.add_argument("root",type=Path)
    ap.add_argument("--sha256",required=True)
    ap.add_argument("--bundle-sha256",required=True)
    ap.add_argument("--check-ready",action="store_true",help="verify input coverage without fitting")
    args=ap.parse_args()
    batch=read_inputs(args)
    if batch is None:return 75
    tag,sha,pdig,node,jets,values,top,A,B,a4,fit=batch
    heldouts=sorted(set(values)-set(range(fit)))
    if args.check_ready:
        print(json.dumps({"status":"ready","fit":fit,"heldouts":heldouts}));return 0
    y=S.Symbol("y")
    D=S.Poly(prod((y-r)**m for r,m in POWERS.items()),y,domain=S.QQ)
    ca=D0*4**(58-top)*A
    cb=D0*4**(59-top)*B+ca*D.nth(57)
    fixed=S.Poly(ca*y**top+cb*y**(top-1),y,domain=S.QQ)
    assert ca.denominator==cb.denominator==1
    ms={k:5 if k==196 else 2 for k in node}
    J=S.Poly(prod((y-r)**m for r,m in ms.items()),y,domain=S.QQ)
    R=S.Poly(0,y,domain=S.QQ)
    for r,m in ms.items():
        g=S.Poly((y-r)**m,y,domain=S.QQ)
        f=node[r]+jets[r]*(y-r)+(a4*(y-r)**4 if r==196 else 0)
        local=(S.Poly(f,y,domain=S.QQ)-fixed).rem(g)
        q=J.exquo(g)
        R+=(local*q.invert(g)).rem(g)*q
    R=R.rem(J)
    assert J.degree()==33 and top==J.degree()+fit+1
    target=[]
    for n in range(fit):
        r=(2*n+15)**2
        q=F(D0*D.eval(r))*values[n]
        target.append((r,(q-fixed.eval(r)-R.eval(r))/J.eval(r)))
    Q=S.Poly(S.interpolate(target,y),y,domain=S.QQ)
    P=fixed+R+J*Q
    assert P.degree()<=top and all(w.q==1 for w in P.all_coeffs())
    assert P.diff((y,2)).eval(196)==P.diff((y,3)).eval(196)==0
    assert P.diff((y,4)).eval(196)==factorial(4)*a4
    assert all(P.eval(r)==node[r] and P.diff().eval(r)==jets[r] for r in node)
    assert all(F(P.eval((2*n+15)**2),D0*D.eval((2*n+15)**2))==v for n,v in values.items())
    terms=sorted(ms.items())+[((2*n+15)**2,1) for n in range(fit)]
    rank_det=prod(pow(b-a,ma*mb,65537) for (a,ma),(b,mb) in combinations(terms,2))%65537
    assert rank_det
    from hepp_w5_source_cubic_18mode_assembler import exact_wheel_only
    g=S.gcd(P,D)
    z_y=exact_wheel_only(P.exquo(g),D.exquo(g))
    z_n=sum_residues(residues_in_n(P,POWERS,D0))
    assert z_y==z_n and z_y[3]==0
    result={"status":"verified","source_tag":tag,"state_sha256":sha,"projectors_sha256":pdig,
          "fit":fit,"heldouts":heldouts,"rank":J.degree()+fit,"rank_det_mod65537":rank_det,
          "numerator_sha256":sha256(",".join(map(str,P.all_coeffs())).encode()).hexdigest(),
          "W5_1_zeta2_zeta4_zeta6":list(map(str,z_y))}
    source=json.loads(args.root.read_text())
    w4_vec=list(map(F,source["w4_signed_pi3_pi5"]))
    if w4_vec!=[F(x)*F(2,3) for x in source["raw_w4_M7"]]:raise ValueError("raw M7 normalization mismatch")
    result["W4"]=list(map(str,w4_vec))
    result["coefficients_pi3_pi5_pi7"]=list(map(str,[z_y[0]+w4_vec[0],z_y[1]/6+w4_vec[1],z_y[2]/90]))
    if "physical_21fit_certificate" in source and result["coefficients_pi3_pi5_pi7"]!=source["physical_21fit_certificate"]["full_s3_pi3_pi5_pi7"]:
        raise ValueError("unconstrained 21-fit comparison mismatch")
    print(json.dumps(result,sort_keys=True))
    return 0

if __name__=="__main__":sys.exit(main())

