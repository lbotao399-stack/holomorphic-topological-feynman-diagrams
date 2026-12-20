from fractions import Fraction as Q
import sympy as S
z,w=S.symbols("z w")
f=S.Rational(1,2)*(w-1)**3+2-6*w*z-6*z*z-2*z**3
assert S.expand(f)==S.expand(S.Rational(3,2)+S.Rational(3,2)*w+S.Rational(1,2)*w**3-6*(z+w/2)**2-2*z**3)
r=Q(1,8); zh=Q(1,50); k0=Q(3,2);k1=Q(8,5);wh=k1-1+r
assert Q(1,2)*r*(Q(5,2)-r)**2-(6*wh*zh+6*zh**2+2*zh**3)>Q(1,4)
assert Q(3,2)*k0**2-3*k1*r-Q(3,2)*r*r-6*zh>Q(5,2)
assert Q(1,252)-Q(1,1000)>Q(1,504)
assert Q(9,10)**3/Q(756)>Q(1,1100)
assert Q(1,10**8)*1100/ Q(5,2)==Q(44,10**7)
assert Q(5,2)/1100-Q(2,10**8)>Q(2,1000)
print("Exact leaf factor, complex Rouché and divided-difference bounds, bridge/center source margin verified.")
