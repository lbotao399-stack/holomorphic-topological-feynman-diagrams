"""Rational certification of the O even-scale / odd-slope section.

The coordinates here are (c,s) in lambda*+c E+s O. They are not the U/V
coordinates of the original two-variable plane. No modes are evaluated.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
import json

P0=tuple(map(F,("-16904963/2494800","17429801/119750400","387749/7096320")))
P1=tuple(map(F,("-34847/498960","12157/2661120","259/1013760")))
C3=tuple(map(F,("12723899/1403325","-180914/467775","-1987/36960")))
STATE="028f975e32da66a704fed7397385c77c996dfe2683428c6552dbf07ce093e473"

def atan(q,n):
    a=sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(n))
    b=a+F((-1)**n,(2*n+1)*q**(2*n+1))
    return min(a,b),max(a,b)
def val(cs):
    lo,hi=atan(3,80);a,b=atan(7,80);lo=8*lo+4*a;hi=8*hi+4*b
    return sum(min(x*lo**k,x*hi**k) for x,k in zip(cs,(3,5,7))),sum(max(x*lo**k,x*hi**k) for x,k in zip(cs,(3,5,7)))
def neg(x):return -x[1],-x[0]
def div(x,y):
    assert x[0]>0 and y[0]>0
    return x[0]/y[1],x[1]/y[0]
def sqrt_box(x,n=45):
    assert x[0]>0
    q=10**n
    r=[isqrt(v.numerator*q*q//v.denominator) for v in x]
    return F(r[0],q),F(r[1]+1,q)
def dec(x,n=15):
    q=10**n
    def f(k):
        a,b=divmod(abs(k),q);return ("-" if k<0 else "")+str(a)+"."+str(b).zfill(n)
    return f((x[0]*q).__floor__()),f((x[1]*q).__ceil__())
def core():
    a,d,b=map(val,(P0,P1,C3))
    assert a[1]<0<d[0] and b[0]>0
    cstar=sqrt_box(div(d,neg(a)))
    assert cstar[1]<1
    slopes=sqrt_box(div(neg(a),b))
    det=neg(div((4*d[0]**3,4*d[1]**3),neg(a)))
    # At c=1 the O slice equals the verified physical averaged O response.
    s_at1=sqrt_box(div(neg((a[0]+d[0],a[1]+d[1])),b))
    return {"coefficient_intervals":{"P0_a":dec(a),"P1_d":dec(d),"cubic_b":dec(b)},
        "off_c0_isolated_critical_count":2,"off_c0_morse_type":"saddles",
        "saddle_c_positive":dec(cstar),"saddle_c_negative":dec(neg(cstar)),
        "saddle_s":"0","saddle_level":"0","saddle_hessian_determinant":dec(det),
        "conic_asymptote_abs_s_over_c":dec(slopes),"O_slice_at_c1_abs_nonzero_s":dec(s_at1),
        "conic_kind":"hyperbola opening along c",
        "zero_complement_components":{"positive":4,"negative":4},
        "critical_line":"c=0; transverse minimum for s>0, maximum for s<0; degenerate origin"}
def main():
    p=ArgumentParser(description=__doc__);p.add_argument("--receipt",type=Path);a=p.parse_args()
    if a.receipt:
        q=json.loads(a.receipt.read_text())
        if q["quantity"]!="orthogonal_linear_midpoint_constituent_P0_and_ear_correction_P1" or q["state_sha256"]!=STATE:
            raise ValueError("wrong O midpoint/ear constituent")
        if (tuple(map(F,q["P0"])),tuple(map(F,q["P1"])))!=(P0,P1):
            raise ValueError("exact O midpoint/ear values do not match pinned input")
    print(json.dumps(core(),sort_keys=True,indent=2))
if __name__=="__main__":main()
