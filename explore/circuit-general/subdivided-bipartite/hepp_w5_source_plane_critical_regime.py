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


def compare_ratio(maybe_linear=None):
    X=ipow(pi_box(48),2)
    A,B,C0,D=[val(row,X) for row in C]
    u=sub(ipow(B,2),mul(pt(3),mul(A,C0)))
    v=sub(mul(pt(9),mul(A,D)),mul(B,C0))
    w=sub(ipow(C0,2),mul(pt(3),mul(B,D)))
    # Four times G in r=L(O)/L(D), normalized L(D)=1.
    gr=(add(add(u,v),w),mul(pt(2),sub(w,u)),add(sub(u,v),w))
    assert gr[-1][1]<0 and gr[0][0]>0
    lo=(F(-735324,10**6),F(-735323,10**6))
    hi=(F(1726421,10**6),F(1726422,10**6))
    assert hform(gr,lo[0])[1]<0<hform(gr,lo[1])[0]
    assert hform(gr,hi[1])[1]<0<hform(gr,hi[0])[0]
    alpha=(F(-378095,10**6),F(-378094,10**6))
    assert add(C0,mul(pt(3),mul(D,alpha)))[0]>0
    assert alpha[0]>-1
    out={"ratio_lower_transition_interval":list(map(str,lo)),
         "ratio_upper_transition_interval":list(map(str,hi)),
         "rule":"four Morse critical points strictly between transitions, zero outside; equality impossible"}
    if maybe_linear is not None:
        O=tuple(map(F,maybe_linear))
        for n in range(32,4097,16):
            X=ipow(pi_box(n),2)
            A,B,C0,D=[val(row,X) for row in C]
            ol,dl=val(O,X),val(D1,X)
            if dl[0]<=0:continue
            ee,mm=add(dl,ol),sub(dl,ol)
            term0=mul(sub(ipow(B,2),mul(pt(3),mul(A,C0))),ipow(mm,2))
            term1=mul(sub(mul(pt(9),mul(A,D)),mul(B,C0)),mul(mm,ee))
            term2=mul(sub(ipow(C0,2),mul(pt(3),mul(B,D))),ipow(ee,2))
            test=add(add(term0,term1),term2)
            if test[0]>0 or test[1]<0:
                out["physical_ratio_interval"]=decimal(div(ol,dl),12)
                out["real_critical_count"]=4 if test[0]>0 else 0
                break
        else:raise ArithmeticError("failed to separate bounds")
    return out

def main():
    p=ArgumentParser(description="Exact symbolic critical-regime checker")
    p.add_argument("--simpson-linear",type=Path)
    a=p.parse_args(); o=None
    if a.simpson_linear:
        x=json.loads(a.simpson_linear.read_text())
        if (x["source_tag"],x["ear_source_average"],x["physical_w5_scale"])!=(TAG,EAR,"5/4"):
            raise ValueError("not the physical Simpson-linear receipt")
        o=x["payload"]["full_s1_pi3_pi5_pi7"]
    print(json.dumps(compare_ratio(o),sort_keys=True))
if __name__=="__main__":main()

