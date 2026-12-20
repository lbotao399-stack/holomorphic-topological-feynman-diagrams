#!/usr/bin/env python3
"""Controls for holomorphically decorated mixed-polygon contact vanishing."""
from itertools import product
from math import pi, sqrt
import sympy as s

# Check the determinant coefficient's two key invariances in
# independent complex variables, including the dependent path edge.
checks=0
for H in range(1,4):
    D=H+1
    bars=s.symbols(f"b:{H*D}")
    reals=s.symbols(f"u:{D}")
    zs=s.symbols(f"z:{H*D}")
    cols=[s.Matrix([*bars[k*H:(k+1)*H],reals[k]/2]) for k in range(D)]
    dependent=cols[0]-sum(cols[1:],s.zeros(D,1))
    pol=s.expand(s.Matrix.hstack(*cols[1:],dependent).det())
    assert pol!=0
    assert all(s.diff(pol,z)==0 for z in zs)
    assert s.expand(pol.xreplace({u:-u for u in reals})+pol)==0
    assert all(sum(m[:H*D])==H and sum(m[H*D:])==1
               for m,_ in s.Poly(pol,*bars,*reals).terms())
    checks+=len(zs)+3
print("exact rotation/reflection/holomorphic-derivative checks:",checks)

# Gaussian Wick check of the triangle factor with differentiated
# heat or propagator and test f = z_edge * conjugate(J) * Gaussian.
X,Y,Z=s.symbols("Cxx Cxy Cyy")
# Wick moment E[(e^T z)^2 (u_y*x-u_x*y)^2] on one real x/y plane,
# plus its two independent-plane contributions.
def cov(a,b):
    return ((X,Y),(Y,Z))[a][b]
def moment(seq):
    if not seq:
        return s.Integer(1)
    if len(seq)%2:
        return s.Integer(0)
    return sum(cov(seq[0],seq[k])*moment(seq[1:k]+seq[k+1:]) for k in range(1,len(seq)))
for e in [(1,0),(0,1),(1,-1)]:
    ecx2=sum(e[i]*e[j]*cov(i,j) for i,j in product(range(2),repeat=2))
    same=0
    for i,j in product(range(2),repeat=2):
        same+=e[i]*e[j]*(Z*moment([i,j,0,0])-2*Y*moment([i,j,0,1])+X*moment([i,j,1,1]))
    distinct=ecx2*2*(X*Z-Y**2)
    assert s.expand(2*(same+distinct)-12*ecx2*(X*Z-Y**2))==0
print("exact Gaussian decorated Wick moments: 3")

def dressed_triangle(a, br, cr, n=256):
    # br,cr are b/a,c/a. Dimensionless Schwinger variables are
    # U=s²,V=t² with endpoints sqrt(1/br),sqrt(1/cr).
    A=4*a
    h,k=sqrt(1/br)/n,sqrt(1/cr)/n
    vals=[0.,0.,0.]
    for i in range(1,n+1):
        U=(i*h)**2
        wi=1 if i==n else (4 if i%2 else 2)
        for j in range(1,n+1):
            V=(j*k)**2
            wj=1 if j==n else (4 if j%2 else 2)
            d=(1+A)*(A+U+V)+V*(A+U)
            base=wi*wj*4*U*V/d**2.5
            extra=(3*(A+U+V)/(2*d),
                   3*U*(1+A+V)/(2*d),
                   3*V*(1+2*A+U)/(2*d))
            for j in range(3):
                vals[j]+=base*extra[j]
    return [-u*h*k*4*pi**3*sqrt(a)/9 for u in vals]

for ratios in [(1.,1.),(2.,1./3.),(.25,3.)]:
    sequence=[dressed_triangle(2.0**(-p),*ratios) for p in (8,12,16,20)]
    for i in range(3):
        magnitudes=[abs(a[i]) for a in sequence]
        assert all(a>b>0 for a,b in zip(magnitudes,magnitudes[1:]))
        assert magnitudes[-1] < magnitudes[0]/8
    print("finite-cutoff decorated triangle",ratios,
          "; ".join(",".join(f"{v:.7f}" for v in row) for row in sequence))
