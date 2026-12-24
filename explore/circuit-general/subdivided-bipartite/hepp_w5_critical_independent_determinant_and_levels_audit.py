"""Independent exact audit of source-plane critical threshold and unequal levels.

Machin alternative: pi/4=2 atan(1/3)+atan(1/7). Expand the gradient-direction
discriminant symbolically, then enclose numerical thresholds by exact rational
interval operations. No physical computation or input archive is needed.
"""
from fractions import Fraction as F
from math import lcm
import json
import sympy as S

C=tuple(tuple(map(F,line.split())) for line in (
    "4336/10395 -2549/138600 -179/73920",
    "-18383/5775 632/14175 3329/118272",
    "5353451/1403325 -474137/1871100 -4019/295680",
    "-70243/42525 29263/415800 811/84480"))

def arctan(q,N):
    v=sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(N))
    w=v+F((-1)**N,(2*N+1)*q**(2*N+1))
    return min(v,w),max(v,w)
def plus(a,b):return a[0]+b[0],a[1]+b[1]
def times(a,b):
    terms=[x*y for x in a for y in b];return min(terms),max(terms)
def xi(x):return F(x),F(x)
def poly_eval(c,v):
    a=xi(0)
    for x in c:a=plus(times(a,v),xi(x))
    return a
def pi_prior():
    # tan(2 atan(1/3))=3/4, tan(2 atan(1/3)+atan(1/7))=1,
    # and the total angle lies in (0,pi/2).
    return plus(times(xi(8),arctan(3,42)),times(xi(4),arctan(7,42)))
def sgn(box):
    if box[0]>0:return 1
    if box[1]<0:return -1
    raise ArithmeticError("sign not resolved")

def main():
    x,z,r,s,t,ell,m=S.symbols("X z r s t ell m")
    poly=[sum(S.Rational(q)*x**i for i,q in enumerate(v)) for v in C]
    Cst=sum(c*s**(3-j)*t**j for j,c in enumerate(poly))
    # Normalize D-linear=1 and pull back m/ell from L.
    Cgrad=(m*S.diff(Cst,s)-ell*S.diff(Cst,t)).subs({s:1,t:z})
    exam=S.Poly(S.discriminant(Cgrad,z).subs({ell:(1+r)/2,m:(1-r)/2}),r,x)
    g=[S.Poly(exam.as_expr().coeff(r,j),x) for j in range(3)]
    X=times(pi_prior(),pi_prior())
    gb=[poly_eval(list(map(F,p.all_coeffs())),X) for p in g]
    rminus=[F(-735324,10**6),F(-735323,10**6)];rplus=[F(1726421,10**6),F(1726422,10**6)]
    ranges=[poly_eval(g[0].all_coeffs(),X)]  # redundant constant check from exact expression
    def val(a):
        out=xi(0)
        for w in reversed(gb):out=plus(times(out,xi(a)),w)
        return out
    signs=[sgn(val(a)) for a in (*rminus,F(0),*rplus)]
    assert sgn(gb[2])==-1 and signs==[-1,1,1,1,-1]
    assert sgn(ranges[0])==1

    den=lcm(*(q.denominator for v in C for q in v))
    spec=[int(den*c.subs(x,1))%5 for c in poly]
    pr=sum(c*s**(3-j)*t**j for j,c in enumerate(spec))
    border=S.Poly(S.discriminant((m*S.diff(pr,s)-ell*S.diff(pr,t)).subs({s:1,t:z}),z)/4,m,ell,modulus=5)
    assert border.as_expr()==m*m-ell*m+2*ell*ell
    assert all(int(border.eval({m:1,ell:j}))%5 for j in range(5))
    assert int(border.eval({m:0,ell:1}))%5==2

    Q,d0,u,p,q,x0,y0=S.symbols("Q d0 u p q x0 y0")
    f=lambda u:4*u*(Q-2*u)**2
    diff=S.factor(f((Q+d0)/6)-f((Q-d0)/6))
    assert diff==4*d0**3/27
    func=y0*(x0*x0+y0*y0)+p*x0+q*y0
    mat=S.hessian(func,(x0,y0))
    D=S.expand(mat.det()).subs(x0*x0,-q-3*y0*y0)
    assert S.expand(D-(24*y0*y0+4*q))==0
    print(json.dumps({"threshold_brackets":[list(map(str,rminus)),list(map(str,rplus))],
        "threshold_endpoint_signs":signs,"r_quadratic_leading_sign":-1,
        "boundary_mod5":str(border.as_expr()),"critical_level_magnitude_squared_difference":str(diff)},sort_keys=True))
if __name__=="__main__":main()

