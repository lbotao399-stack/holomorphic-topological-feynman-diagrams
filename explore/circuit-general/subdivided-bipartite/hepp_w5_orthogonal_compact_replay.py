"""Compact orthogonal W5 cold replay; no archive data or physical modes read."""
from ast import literal_eval
from fractions import Fraction as F
from itertools import combinations
from math import comb,factorial,prod
from pathlib import Path
from hashlib import sha256
import json
import sympy as S

TAG="cubic-S-plus-tA-orthogonal-1-minus1-source-20261221"
SHA="722113759f3c46d45a87600425005d72286939bf92dd443b99ad160b24db14db"
import sys
receipt=Path(sys.argv[1])
assert sha256(receipt.read_bytes()).hexdigest()=="01fbc8260b022a8c6d12bc2e4f4f0fd4e4362495809758e4fa3be22dc4d888f0"
rec=json.loads(receipt.read_text())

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

assert (rec["orthogonal_signed_cubic"]["source_tag"],rec["orthogonal_signed_cubic"]["state_sha256"])==(TAG,SHA)
assert rec["leading_even_exponent"]==-8
node={int(k):int(v) for k,v in rec["exact_projector_nodes"].items()}
A,B=map(F,rec["first_two_infinity_coefficients"])
jets={int(k):int(v) for k,v in rec["exact_projector_first_derivatives"].items()}
values={int(k):F(v) for k,v in rec["exact_modes"].items()}
assert set(node)==set(jets)=={z*z for z in range(15)}
assert set(values)==set(range(25))
assert node[196]==jets[196]==0

y=S.Symbol("y")
powers={0:2}|{z*z:3 if z%2 else 5 for z in range(1,15)}
D=S.Poly(prod((y-r)**m for r,m in powers.items()),y,domain=S.QQ)
D0=480*prod(range(1,16,2))**5*2**14*factorial(14)
ca=D0*4**4*A; cb=D0*4**5*B+ca*D.nth(57)
fixed=S.Poly(ca*y**54+cb*y**53,y,domain=S.QQ)

ms={k:4 if k==196 else 2 for k in node}
J=S.Poly(prod((y-r)**m for r,m in ms.items()),y,domain=S.QQ)
R=S.Poly(0,y,domain=S.QQ)
for r,m in ms.items():
    g=S.Poly((y-r)**m,y,domain=S.QQ)
    local=(S.Poly(node[r]+jets[r]*(y-r),y,domain=S.QQ)-fixed).rem(g)
    q=J.exquo(g)
    R+=(local*q.invert(g)).rem(g)*q
R=R.rem(J)

fit=21
assert fixed.degree()==54 and J.degree()==32
target=[]
for n in range(fit):
    r=(2*n+15)**2
    q=F(D0*D.eval(r))*values[n]
    target.append((r,(q-fixed.eval(r)-R.eval(r))/J.eval(r)))
Q=S.Poly(S.interpolate(target,y),y,domain=S.QQ)
P=fixed+R+J*Q
assert P.degree()==54 and all(w.q==1 for w in P.all_coeffs())
assert P.diff((y,2)).eval(196)==P.diff((y,3)).eval(196)==0
assert P.diff((y,4)).eval(196)!=0
assert all(P.eval(r)==node[r] and P.diff().eval(r)==jets[r] for r in node)
assert all(F(P.eval((2*n+15)**2),D0*D.eval((2*n+15)**2))==v for n,v in values.items())
terms=sorted(ms.items())+[((2*n+15)**2,1) for n in range(fit)]
rank_det=prod(pow(b-a,ma*mb,65537) for (a,ma),(b,mb) in combinations(terms,2))%65537
assert rank_det==14249

from hepp_w5_source_cubic_18mode_assembler import exact_wheel_only
g=S.gcd(P,D)
z_y=exact_wheel_only(P.exquo(g),D.exquo(g))
z_n=sum_residues(residues_in_n(P,powers,D0))
assert z_y==z_n==[F("12885731/1403325"),F("-373543/155925"),F("-5961/1232"),F(0)]

w4=list(map(F,rec["w4_signed_pi3_pi5"]))
assert w4==[F("-4904/42525"),F("71/5670")]
total=[z_y[0]+w4[0],z_y[1]/6+w4[1],z_y[2]/90]
assert total==[F("12723899/1403325"),F("-180914/467775"),F("-1987/36960")]
endpoint_taylor=F(P.diff((y,4)).eval(196),factorial(4))
endpoint_x_residue=endpoint_taylor/(D0*56*prod((196-r)**m for r,m in powers.items() if r!=196))
print(json.dumps({"source_tag":TAG,"state_sha256":SHA,"fit":fit,
      "heldouts":list(range(fit,25)),"rank":53,"rank_det_mod65537":rank_det,
      "reduced_numerator_degree":P.exquo(g).degree(),"reduced_denominator_degree":D.exquo(g).degree(),
      "numerator_sha256":sha256(",".join(map(str,P.all_coeffs())).encode()).hexdigest(),
      "simple_endpoint_residue_witness_taylor_coeff_y4":str(endpoint_taylor),
      "endpoint_residue_x7_from_fit":str(endpoint_x_residue),
      "W4":list(map(str,w4)),"W5_1_zeta2_zeta4_zeta6":list(map(str,z_y)),
      "coefficients_pi3_pi5_pi7":list(map(str,total))},sort_keys=True))

