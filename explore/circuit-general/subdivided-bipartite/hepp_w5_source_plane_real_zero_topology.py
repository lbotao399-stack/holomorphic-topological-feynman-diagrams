"""Cold exact certificate for the real zero topology of the physical source plane.

Cubic data are the verified U,V binary form. This uses no physical state or
mode files and does not require the orthogonal linear coefficient. Optional
linear receipt yields the sign on the unique cubic-null direction.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from math import lcm
import json
from pathlib import Path

C=tuple(tuple(map(F,a.split())) for a in (
 "4336/10395 -2549/138600 -179/73920",
 "-18383/5775 632/14175 3329/118272",
 "5353451/1403325 -474137/1871100 -4019/295680",
 "-70243/42525 29263/415800 811/84480"))
D1=tuple(x-y for x,y in zip(map(F,("-2741663/1020600","-643541/11975040","117199/3548160")),
                                 map(F,("-846277/1403325","-293441/1871100","153/7040"))))
TAG="linear-S-plus-tA-orthogonal-1-minus1-ear-simpson-pack-div48-20261221"
EAR="simpson_0_half_1_weights_1_4_1_over_6"

def pt(x):return F(x),F(x)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
    v=[x*y for x in a for y in b];return min(v),max(v)
def div(a,b):
    assert not b[0]<=0<=b[1]
    return mul(a,(1/b[1],1/b[0]))
def ipow(a,n):
    o=pt(1)
    for _ in range(n):o=mul(o,a)
    return o
def atan_box(q,n):
    p=sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
    tail=F((-1)**n,(2*n+1)*q**(2*n+1))
    return min(p,p+tail),max(p,p+tail)
def pi_box(n):return sub(mul(pt(16),atan_box(5,n)),mul(pt(4),atan_box(239,n)))
def val(coeff,z):
    a=pt(0)
    for q in reversed(coeff):a=add(mul(a,z),pt(q))
    return a
def hform(coeff,z):
    a=pt(0)
    for q in reversed(coeff):a=add(mul(a,pt(z)),q)
    return a
def discriminant(a,b,c,d):
    p=mul(ipow(b,2),ipow(c,2))
    p=sub(p,mul(pt(4),mul(a,ipow(c,3))))
    p=sub(p,mul(pt(4),mul(ipow(b,3),d)))
    p=sub(p,mul(pt(27),mul(ipow(a,2),ipow(d,2))))
    return add(p,mul(pt(18),mul(mul(a,b),mul(c,d))))
def decimal(box,k=15):
    S=10**k;x,y=box
    def f(n):
        a,b=divmod(abs(n),S)
        return ('-' if n<0 else '')+str(a)+'.'+str(b).zfill(k)
    return [f((x*S).__floor__()),f((y*S).__ceil__())]

def exact_classify(linear=None):
    denom=lcm(*(q.denominator for row in C for q in row))
    assert denom==718502400
    zz=[[int(v*denom) for v in row] for row in C]
    mod5=[sum(row)%5 for row in zz]
    assert mod5==[4,3,4,1]
    mod_vals=[sum(a*t**i for i,a in enumerate(mod5))%5 for t in range(5)]
    assert mod_vals==[4,2,4,1,4] and mod5[-1]
    pi=pi_box(48);X=ipow(pi,2);cs=[val(a,X) for a in C]
    assert all(c[1]<0 for c in cs)
    disc=discriminant(*cs)
    assert disc[1]<0
    d1=val(D1,X);assert d1[0]>0
    a,b=F(-378095,10**6),F(-378094,10**6)
    assert hform(cs,a)[0]>0 and hform(cs,b)[1]<0
    # The one cubic-null direction is u=(1,alpha). The sign-switch value on
    # this ray is L(O)/L(D)=-(1+alpha)/(1-alpha), monotonically decreasing.
    threshold=lambda z:-(1+z)/(1-z)
    out={"denominator_clear":denom,"irreducibility_mod5":{"X":1,"form":mod5,
           "finite_projective_values":mod_vals,"infinity_projective_value":mod5[-1]},
         "normalized_discriminant_interval":decimal(disc),
         "unique_cubic_null_slope_interval":[str(a),str(b)],
         "exceptional_linear_ratio_threshold_interval":decimal((threshold(b),threshold(a)),10),
         "diagonal_physical_linear_interval":decimal(mul(d1,ipow(pi,3))),
         "real_affine_zero_curve_components":1,"real_affine_singularities":0,
         "common_linear_and_cubic_projective_directions":0}
    if linear is not None:
        o=tuple(map(F,linear))
        l_u=tuple((d+e)/2 for d,e in zip(D1,o,strict=True))
        l_v=tuple((d-e)/2 for d,e in zip(D1,o,strict=True))
        # Refine only rational brackets; irreducibility guarantees nonzero limit.
        for n in range(32,4097,16):
            z=ipow(pi_box(n),2)
            cs=[val(q,z) for q in C]
            for _ in range(10):
                m=(a+b)/2;f=hform(cs,m)
                if f[0]>0:a=m
                elif f[1]<0:b=m
                else:break
            at_r=add(val(l_u,z),mul((a,b),val(l_v,z)))
            if at_r[0]>0 or at_r[1]<0:
                sgn=1 if at_r[0]>0 else -1
                out["linear_sign_on_unique_cubic_null_direction"]=sgn
                out["admissible_rays_approach_null_slope_from"]="larger affine t/s" if sgn>0 else "smaller affine t/s"
                break
        else:raise ArithmeticError("could not separate the near-null linear sign within bound")
    return out

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--simpson-linear",type=Path)
    a=p.parse_args();linear=None
    if a.simpson_linear:
        obj=json.loads(a.simpson_linear.read_text())
        if (obj["source_tag"],obj["ear_source_average"],obj["physical_w5_scale"])!=(TAG,EAR,"5/4"):
            raise ValueError("not a full orthogonal-linear physical receipt")
        linear=obj["payload"]["full_s1_pi3_pi5_pi7"]
    print(json.dumps(exact_classify(linear),indent=2,sort_keys=True))
if __name__=="__main__":main()

