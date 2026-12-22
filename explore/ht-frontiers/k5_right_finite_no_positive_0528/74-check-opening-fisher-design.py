from fractions import Fraction as Q
ul,uh=Q('.36197131299'),Q('.36197131300')
Rl,Rh=Q('.7807507094'),Q('.7807507097')
def ueq(u):return u**5*(7-3*u)**2-(3-7*u)**2
assert 0<ul<uh<Q(3,7) and ueq(ul)<0<ueq(uh)
def eq(R,u):
 L=1-Q(7,5)*(1+u)*R+Q(7,3)*u*R**2
 return L,L*L-Q(4,225)*R**7*(3-7*u)**2
L,sign=eq(Rl,ul);assert L>0 and sign>0
L,sign=eq(Rh,uh);assert L>0 and sign<0
assert Q('.2826093593')<ul*Rl<uh*Rh<Q('.2826093597')
assert Q('.2192492902')<1-Rh<1-Rl<Q('.2192492908')
print("PASS rigorous opening-only Fisher design level brackets")
