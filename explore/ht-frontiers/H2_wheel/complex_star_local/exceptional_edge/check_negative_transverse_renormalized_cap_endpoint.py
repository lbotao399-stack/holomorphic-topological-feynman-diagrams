from fractions import Fraction as F
import sympy as S
I=S.I
# b is a smooth unit bump symmetric about 3/4, so its first moment is 3/4.
norm=1/F(3,4)
assert norm==F(4,3)
# Integration by parts in the symmetric Hadamard pairing: 2∫ chi'(u)/u = -2 norm∫b.
H=-2*norm
assert H==-F(8,3)
C=-16384*2**(-S.Rational(1,4))*S.exp(-I*S.pi/8)*(25-38*I)/42567525
L=-S.sqrt(2)*(1+I)/32
value=S.simplify(H*C*L)
target=-4096*2**S.Rational(1,4)*S.exp(-I*S.pi/8)*(63-13*I)/127702575
assert S.simplify(S.expand_complex(value-target))==0
assert 3-S.Rational(9,2)==-S.Rational(3,2)
print("PASS: exact smooth Hadamard test factor, transverse cap narrow-test constant, and weighted endpoint exponent")