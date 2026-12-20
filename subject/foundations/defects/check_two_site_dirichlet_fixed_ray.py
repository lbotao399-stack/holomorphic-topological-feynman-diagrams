"""Exact parity projections for the uniform-Dirichlet fixed-ray estimate."""
import sympy as S
from itertools import product

# The first six symbols are values at +x / +u and their argument-reflected values.
Da0,Da1,Fa0,Fa1,Db0,Db1,Fb0,Fb1,YY,TF,SD,TD,Ha,Hb,Hd = S.symbols(
 "Da0 Da1 Fa0 Fa1 Db0 Db1 Fb0 Fb1 YY TF SD TD Ha Hb Hd")
U=YY*(-Hb*Db0*Fa0*TF-Hd*Fb0*Fa0*SD)
V=YY*(-Ha*Fb0*Da0*TF+Hd*Fb0*Fa0*TD)
def reflect(F,x,u):
    D={}
    if x:
        D.update({Da0:Da1,Da1:Da0,Fa0:Fa1,Fa1:Fa0,TD:-TD})
    if u:
        D.update({Db0:Db1,Db1:Db0,Fb0:Fb1,Fb1:Fb0,YY:-YY,TF:-TF,TD:D.get(TD,TD)*(-1)})
    return F.xreplace(D)
def projection(F,a,b):
    return S.expand(sum(a**x*b**u*reflect(F,x,u) for x,u in product((0,1),repeat=2))/4)
up=YY*((-Hb)*(Db0-Db1)/2*(Fa0-Fa1)/2*TF-Hd*(Fb0+Fb1)/2*(Fa0-Fa1)/2*SD)
vp=YY*((-Ha)*(Fb0+Fb1)/2*(Da0+Da1)/2*TF+Hd*(Fb0+Fb1)/2*(Fa0-Fa1)/2*TD)
assert S.expand(projection(U,-1,-1)-up)==0
assert S.expand(projection(V,1,1)-vp)==0
print("Both exact Dirichlet projected Ward coefficients checked (x-odd/u-odd and x-even/u-even).")
