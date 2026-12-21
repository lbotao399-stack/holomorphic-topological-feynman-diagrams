"""Exact connector for the joint even-scale/odd-source amplitude.

Accepts independent compact U/O midpoint receipts, verifies the two raw W5
scales and W4 additions, and emits all eight rational coefficient vectors.
No physical, polynomial-fit, or spectral mode jobs run.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json

O_SHA="028f975e32da66a704fed7397385c77c996dfe2683428c6552dbf07ce093e473"
U_SHA="253fab9a92d08bdeb5abb90cb4f9058ea8ff01e36b8c49555fd798d4a9d74ed7"
O_TAG="linear-S-plus-tA-orthogonal-1-minus1-pack-div48-20261221"
U_TAG="linear-S-plus-tA-u-outer-midpoint-pack-div48-20261221"
U_EAR_MID="linear-S-plus-tA-u-outer-midpoint-w4-20261221"
P1={
 "s":("-25061117/5613300","379021/2993760","58717/1774080"),
 "t":("26734157/11226600","-1408013/59875200","-77347/3548160"),
 "s^3":("4336/10395","-2549/138600","-179/73920"),
 "s^2t":("-18383/5775","632/14175","3329/118272"),
 "st^2":("5353451/1403325","-474137/1871100","-4019/295680"),
 "t^3":("-70243/42525","29263/415800","811/84480"),
}
def v(x):return tuple(map(F,x))
def add(a,b):return tuple(x+y for x,y in zip(a,b,strict=True))
def scale(q,a):return tuple(q*x for x in a)
def sub(a,b):return add(a,scale(-1,b))
def texts(a):return list(map(str,a))
def read(path):
    a=path.read_bytes(); return json.loads(a),sha256(a).hexdigest()
def raw_midpoint(q,axis):
    tag,sha,qty={"u":(U_TAG,U_SHA,"u_linear_midpoint_P0_certificate"),
                 "o":(O_TAG,O_SHA,"orthogonal_linear_midpoint_P0_certificate")}[axis]
    if (q["source_tag"],q["state_sha256"],q["quantity"],q["physical_w5_scale"],q["integer_pack_divisor"])!=(tag,sha,qty,"15/2",48):
        raise ValueError("wrong midpoint source/scale metadata")
    p=q["payload"]
    if p["mode_fit_count"]!=22 or set(p["independent_holdout_mode_indices"])!={22,23}:
        raise ValueError("expected two exact independent midpoint holdouts")
    rank=p["rank_certificate"]
    if (rank["rank"],rank["prime"],rank["det_mod_prime"])!=(54,65537,34322):
        raise ValueError("wrong midpoint rank witness")
    z=v(p["W5_raw_pi3_times_1_zeta2_zeta4_zeta6"])
    phys=v(p["W5_physical_pi3_times_1_zeta2_zeta4_zeta6"])
    if len(z)!=4 or scale(F(15,2),z)!=phys or phys[-1]:
        raise ValueError("wrong W5 physical scale")
    a,b=v(p["W4_s1_pi3_pi5"])
    expect=(a+phys[0],b+phys[1]/6,phys[2]/90)
    if v(p["full_s1_pi3_pi5_pi7"])!=expect:raise ValueError("wrong W4+W5 combination")
    return expect
def main():
    q=ArgumentParser(description=__doc__)
    q.add_argument("o_midpoint",type=Path)
    q.add_argument("u_midpoint",type=Path)
    q.add_argument("--o-crosscheck",type=Path,help="O P0/P1 separate exact sum")
    q.add_argument("--u-w4-log",type=Path,help="optional exact directed W4 constituent log")
    a=q.parse_args()
    o,os=read(a.o_midpoint);u,us=read(a.u_midpoint)
    O=raw_midpoint(o,"o");U=raw_midpoint(u,"u");V=sub(U,O)
    if a.u_w4_log:
        lines=a.u_w4_log.read_text().splitlines()
        if "CUBIC_PHYSICAL_SOURCE_TAG "+U_EAR_MID not in lines:
            raise ValueError("wrong U midpoint W4 source")
    LU,LV=v(P1["s"]),v(P1["t"])
    BU,BV=sub(LU,U),sub(LV,V)
    if a.o_crosscheck:
        other,hs=read(a.o_crosscheck)
        if v(other["P0"])!=O or v(other["P1"])!=sub(BU,BV):
            raise ValueError("separate physical O constituent cross-check failed")
    else:hs=None
    out={"quantity":"joint_even_scale_ear_center_amplitude_eight_exact_coefficients",
         "basis":["pi^3","pi^5","pi^7"],
         "source_coordinates":{"base":[F(-1,2),0,0,F(-1,2),0,0,0,1],
             "E":[F(-5,2),1,-1,F(3,2),-1,1,1,0],"U":[0,1,0,0,0,-1,0,0],"V":[0,0,1,0,-1,0,0,0]},
         "scope":"lambda=lambda*+c E+s U+t V, lambda7 fixed at 1",
         "coefficients":{"c^4s":texts(U),"c^4t":texts(V),"c^2s":texts(BU),"c^2t":texts(BV),
                         **{f"c^2{k}":list(z) for k,z in P1.items() if k not in {"s","t"}}},
         "midpoint_forms":{"U":texts(U),"V":texts(V),"D":texts(add(U,V)),"O":texts(O)},
         "ear_correction_forms":{"U":texts(BU),"V":texts(BV),"D":texts(add(BU,BV)),"O":texts(sub(BU,BV))},
         "verified_receipt_sha256":{"U_midpoint":us,"O_midpoint":os,"O_crosscheck":hs}}
    assert add(U,BU)==LU and add(V,BV)==LV and sub(U,V)==O
    print(json.dumps(out,sort_keys=True,indent=2,default=str))

if __name__=="__main__":main()
