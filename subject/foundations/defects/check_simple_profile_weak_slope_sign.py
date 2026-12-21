from fractions import Fraction as Q
import sympy as S
z=S.symbols('z',real=True)
G=(1-S.tanh(z))/2
assert S.simplify(S.diff(S.log(-S.diff(G,z)),z)+2*S.tanh(z))==0
C=2632544610885933595988169242269038258398909242798309053038592000//16**8
assert C*64**16<10**83
assert Q(59*7+83,8)-84*Q(133,160)<-7
assert 6*Q(32,31)**3+Q(12,10**7)<7
assert Q(996,1000)-Q(7,64)>Q(88,100)
assert Q(88,100)/24==Q(11,300)
print("Shift-relative derivative bound and weighted finite-width sign margins verified.")
