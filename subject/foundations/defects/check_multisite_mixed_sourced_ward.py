"""Exact mixed sourced parity and quantitative lost-anchor witness checks."""
import sympy as S
import math
from itertools import product
Da0,Da1,Fa0,Fa1,Dp,Dm,Fp,Fm=S.symbols("Da0 Da1 Fa0 Fa1 Dp Dm Fp Fm")
reflect={Da0:Da1,Da1:Da0,Fa0:Fa1,Fa1:Fa0,Dp:Dm,Dm:Dp,Fp:-Fm,Fm:-Fp}
for first,second in product((-1,1),repeat=2):
    parity=first*second
    terms=(Da0*(Fp+second*Fm),Fa0*(Dp+second*Dm),
           Fa0*(Fp+second*Fm),Fa0*(Dp-second*Dm))
    proj=(parity,parity,-parity,-parity)
    want=((Da0-first*Da1)/2*(Fp+second*Fm),(Fa0+first*Fa1)/2*(Dp+second*Dm),
          (Fa0+first*Fa1)/2*(Fp+second*Fm),(Fa0+first*Fa1)/2*(Dp-second*Dm))
    for v,s,w in zip(terms,proj,want):
        assert S.expand((v+s*v.xreplace(reflect))/2-w)==0
print("16 exact sourced mixed-BC parity cases; centered anchor gain iff first edge Neumann.")
# Orbit weights and junction/branch source parity at rank three with k=2.
edges=((1,0),(0,2),(2,1),(0,3),(3,1),(0,4),(4,1))
def product_(xs): return math.prod(xs)
for eta_b,eta_a1,eta_d1,eta_a2,eta_d2,etaY in product((-1,1),repeat=6):
    bc=(eta_b,eta_a1,eta_d1,eta_a2,eta_d2,etaY,etaY)
    signs_at_v=(eta_b*eta_d1*eta_d2*etaY,eta_a1*eta_d1,eta_a2*eta_d2,1)
    for s1,s2,s3 in product((-1,1),repeat=3):
        rep=(1,1,s1,1,s2,1,s3)
        ref=product_(b for b,s in zip(bc,rep) if s==-1)
        for q0,q1,q2,q3 in product((-1,1),repeat=4):
            q=(1,q0,q1,q2,q3)
            switched=[s*q[a]*q[b] for s,(a,b) in zip(rep,edges)]
            actual=product_(b for b,s in zip(bc,switched) if s==-1)
            actual*=product_(v for v,s in zip(signs_at_v,q[1:]) if s==-1)
            assert actual==ref
print("8192 exact rank-three mixed sourced folding/weight cases.")
slots=8*8*3
geo=36*2
heat=16*100**2*(math.sqrt(32*math.pi)**6)*32
space=4e3*1e4
C=slots*geo*heat*space
assert C<1e27
W=1e30
assert 1e27/W<2*math.pi**1.5/math.e
print("Lost-anchor all-D branch witness W=10^30: coefficient budget",C,"error bound",1e27/W,
      "target imaginary",-2*math.pi**1.5/math.e)
