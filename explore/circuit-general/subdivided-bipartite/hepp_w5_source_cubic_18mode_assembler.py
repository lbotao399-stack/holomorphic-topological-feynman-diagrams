"""Assemble the physical coefficient of s^3, never the old s=1 W4 contribution."""
import argparse
import json
from fractions import Fraction as F
from math import factorial, prod
from pathlib import Path

from hepp_w5_source_cubic_verified_second_hermite import reconstruct_with_infinity
from hepp_w5_independent_mode_partial_fraction import linear_principal_parts
from hepp_wheel_exact_harmonic_quadrature import horner_at, inverse, multiply, kern

TAG = "cubic-S-plus-tA-source-20261221"

def row(lines, tag):
    out = [s[len(tag)+1:] for s in lines if s.startswith(tag+" ")]
    if len(out) != 1:
        raise ValueError(f"expected one {tag} receipt, got {len(out)}")
    return out[0]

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

def independent_n_sum(p,d):
    z=[F(0)]*4
    h=F(0)
    log2=F(0)
    odd={}
    for a,k,c in linear_principal_parts(p,d):
        assert a>0 and a.denominator in (1,2)
        b=F(1,2) if a.denominator==2 else F(1)
        z[0]-=c*sum(1/(b+i)**k for i in range(int(a-b)))
        if k==1:
            h+=c
            if b==F(1,2): log2+=2*c
        else:
            v=c*(2**k-1 if b==F(1,2) else 1)
            if k%2: odd[k]=odd.get(k,F(0))+v
            else:
                assert k in (2,4,6)
                z[k//2]+=v
    assert h==log2==0 and not any(odd.values())
    return z

def assemble(projectors,derivatives,modes,w4,support,endpoint_coeff,second):
    sha=row(projectors,"wrote cubic packed state archive").split()[-1]
    assert len(sha)==64 and all(c in "0123456789abcdef" for c in sha)
    assert row(derivatives,"loaded exact cubic state archive").split()[-1]==sha
    assert modes["source_tag"]==TAG and modes["state_sha256"]==sha
    assert support["source_tag"]==TAG and support["state_sha256"]==sha
    endpoint=support["nodes"]["14"]
    assert set(endpoint["collision_counts"])=={"1,1"} and endpoint["forced_zero_order_at_y"]==4
    assert endpoint_coeff["source_tag"]==TAG and endpoint_coeff["state_sha256"]==sha
    assert endpoint_coeff["Y"]==196 and endpoint_coeff["collisions"]==endpoint["collision_counts"]["1,1"]
    v4=int(endpoint_coeff["P_coefficient_(y-196)^4"])
    assert second["source_tag"]==TAG and second["state_sha256"]==sha
    mid={int(k):int(v) for k,v in second["P_second_taylor"].items()}
    assert set(mid)=={144,169}
    assert w4["source_tag"]==TAG and w4["quantity"]=="physical_coefficient_s3_W4_pi3_pi5"
    rho,aa,bb,*_=row(projectors,"CUBIC_PHYSICAL_LEADING_EXPONENT_AND_COEFFS").split()
    assert int(rho)<=-4 and int(rho)%2==0
    K=(6-int(rho))//2
    nodes={int(k):int(v) for k,v in json.loads(row(projectors,"CUBIC_PHYSICAL_POLE_NODE_JSON")).items()}
    jets={int(k):int(v) for k,v in json.loads(row(derivatives,"CUBIC_PHYSICAL_NUMERATOR_POSITIVE_DERIVATIVES_JSON")).items()}
    assert set(nodes)==set(jets)=={j*j for j in range(15)}
    j196=int(row(projectors,"CUBIC_PHYSICAL_ENDPOINT_DERIVATIVE"))
    assert jets[196]==j196
    vals={int(k):F(v) for k,v in modes["exact_modes"].items()}
    assert set(range(27-K))<=set(vals)
    p,d,n=reconstruct_with_infinity(vals,F(aa),F(bb),pole_nodes=nodes,endpoint_derivative=j196,leading_k=K,pole_derivatives=jets,extra_zero_orders={196:4,144:2,169:2},extra_top_taylor={196:v4,**mid})
    assert n==25-K and len(vals)>=n+2
    z=exact_wheel_only(p,d)
    assert z==independent_n_sum(p,d) and z[3]==0
    c3,c5=map(F,w4["coefficients"])
    ans=[z[0]+c3,z[1]/6+c5,z[2]/90]
    return {"source_tag":TAG,"state_sha256":sha,"mode_fit_count":n,
            "independent_holdout_mode_indices":sorted(vals)[n:],
            "W5_pi3_times_1_zeta2_zeta4_zeta6":list(map(str,z)),
            "W4_s3_pi3_pi5":[str(c3),str(c5)],
            "full_s3_pi3_pi5_pi7":list(map(str,ans))}

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for field in ("projectors","derivatives","modes","cubic_w4","support_census","endpoint_coefficient","second_coefficients"):
        ap.add_argument(field,type=Path)
    a=ap.parse_args()
    print(json.dumps(assemble(a.projectors.read_text().splitlines(),a.derivatives.read_text().splitlines(),
                             json.loads(a.modes.read_text()),json.loads(a.cubic_w4.read_text()),json.loads(a.support_census.read_text()),json.loads(a.endpoint_coefficient.read_text()),json.loads(a.second_coefficients.read_text())),indent=2))
