"""Exact sourced-branch parity and explicit three-plane-wave witness envelope."""
import sympy as S
import math
Dplus,Dminus,Fplus,Fminus,Da1,Da2,Fa1,Fa2=S.symbols("Dplus Dminus Fplus Fminus Da1 Da2 Fa1 Fa2")
def reflect(v):
    return v.xreplace({Dplus:Dminus,Dminus:Dplus,Fplus:-Fminus,Fminus:-Fplus,
                       Da1:Da2,Da2:Da1,Fa1:Fa2,Fa2:Fa1})
even=lambda x:S.expand((x+reflect(x))/2)
odd=lambda x:S.expand((x-reflect(x))/2)
# Undifferentiated branch: interior spatial slot first or second.
assert even(Da1*(Fplus+Fminus))==S.expand((Da1-Da2)/2*(Fplus+Fminus))
assert even(Fa1*(Dplus+Dminus))==S.expand((Fa1+Fa2)/2*(Dplus+Dminus))
# Differentiated branch: junction spatial slot central or its own second edge.
assert odd(Fa1*(Fplus+Fminus))==S.expand((Fa1+Fa2)/2*(Fplus+Fminus))
assert odd(Fa1*(Dplus-Dminus))==S.expand((Fa1+Fa2)/2*(Dplus-Dminus))
print("Four exact image/parity factors, including differentiated branch gain.")
slots=8*8*3
geo=36*2
heat=16*100**2*(math.sqrt(32*math.pi)**6)*32
# 10^6 covers all spatial factors including g' with p=pi/2.
C=slots*geo*heat*1e6
assert C<1e27
q1=1e-40; q2=2e-40
err=1e27*sum(q*(1+abs(math.log(q)))**2 for q in (q1,q2))
assert err<1e-8
print("Conservative coefficient budget:",C)
print("Plane-wave witness q1,q2",q1,q2,"; error bound",err,"; target imaginary",2*math.pi**1.5)
