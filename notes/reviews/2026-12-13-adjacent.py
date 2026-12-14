"""Check the affine-section divergence and enclose the answer via the alternating Euler sum."""
from fractions import Fraction as Q
from math import prod, comb
import json
from pathlib import Path

from flint import fmpz_mpoly_ctx

SRC=Path(__file__).resolve().parents[2]/'explore/line-defects/4d-cs-crossing/fourth/k4'


def section():
    data=json.loads((SRC/'adjacent-field.json').read_text())
    A=fmpz_mpoly_ctx.get(('x','z','s','v','t'))
    x,z,s,v,t=A.gens()
    y=1-x-v
    a=[x,y,z,s,v,t]
    p=[sum(c*prod(b**d for b,d in zip(a,map(int,k.split()))) for k,c in row.items()) for row in data['terms']]
    fx,fy,fz,fs,fv,ft=p
    field=[p[i]-a[i]*(fx+fy+fv) for i in (0,2,3,4,5)]
    W=s+v+t
    Y=W*(x+z+t)-t*t
    Z=W-v*v
    G=(x+z+t)*Z-W*x*x-2*t*v*x-t*t
    P=s*(v*(x+t+z)+t*x)
    R=z*(x*W+t*v)
    assert G==y*Y+P+R
    target=v*y*((y*Y)**2+3*y*Y*(P+R)+6*P*R)
    div=sum(u.derivative(i) for i,u in enumerate(field))
    def L(B):
        return sum(u*B.derivative(i) for i,u in enumerate(field))
    left=2*G*Y*Z*div-6*Y*Z*L(G)-G*Z*L(Y)-G*Y*L(Z)
    right=data["scale"]*target*G*Z
    assert left==right
    expected=[-54*t*t*v*v*y*y*z,0,0,0,-s*t*t*x*x*(-41*s+8*y)*(x+y),
              -s*v*v*x*(43*s*v*(x+z)+(22*s+4*v)*x*x-18*v*x*z)]
    # On the omitted y=0 face the normal is minus the sum of x and v components.
    restored=[field[0],-field[0]-field[3],*field[1:]]
    for i,m in enumerate(restored):
        assert not (6*m-data["scale"]*expected[i])%a[i]
    return dict(cleared=len(left),faces=len(p))


def euler_bounds(n):
    H=Q()
    coeff=[Q() for i in range(n)]
    for j in range(n):
        for i in range(j+1):
            coeff[i]+=Q((-1)**i*comb(j,i),2**(j+1))
    X=Y=Z=Q()
    for j,w in enumerate(coeff,1):
        H+=Q(1,j)
        X+=w/j**2
        Y+=w/j**3
        Z+=w*H/j**3
    l=sum(Q(1,k*2**k) for k in range(1,n+1))
    drop=Q(1,2**n)
    p0,p1=12*X,12*(X+drop)
    z0,z1=4*Y/3,4*(Y+drop)/3
    def J(a,b,c,d):
        return 91*a*a/576-33*b/64-91*c/96-23*d/6-Q(259,48)
    lo=J(p0,p1,z1,l+drop)-Z-drop
    hi=J(p1,p0,z0,l)-Z
    def mixed(j,x,y,z):
        return j-5*x*x/48-7*z/12+23*y/72+Q(15,2)
    a,b=mixed(lo,p1,p0,z1),mixed(hi,p0,p1,z0)
    intervals=dict(J=(lo,hi),A=(3*a/(32*p1),3*b/(32*p0)),
                   central_path=(-3*hi/(32*p0),-3*lo/(32*p1)))
    out={}
    for key,(x,y) in intervals.items():
        assert x<y and x*10**42//1==y*10**42//1
        out[key]=str(x*10**42//1)
    assert out==json.loads((SRC/'adjacent.json').read_text())['floors_42']
    return out


if __name__=='__main__':
    print(json.dumps(dict(affine=section(),floors=euler_bounds(180)),indent=2))
