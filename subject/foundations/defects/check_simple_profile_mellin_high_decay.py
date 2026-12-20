import sympy as S
beta,w,y,c,d=S.symbols("beta w y c d",real=True)
xi=S.symbols("xi",real=True)
X=c*y+d
phase=S.exp(S.I*xi*S.log(X))
assert S.simplify((X/c)*S.diff(phase,y)-S.I*xi*phase)==0
# Gaussian model obeys the same boundary-free linear-phase IBP identity.
I=S.gamma((1+S.I*xi)/2)
J=2*S.gamma((3+S.I*xi)/2)
assert S.simplify(S.expand_func(J-(1+S.I*xi)*I))==0
j=S.symbols('j',real=True)
assert S.simplify(S.exp(-w*(1-1/w))*w**j - S.E*S.exp(-w)*w**j)==0
E=9
assert max(E-1-d+1 for d in range(1,5))==8
print("IBP operator, Gaussian test, and loss optimization checked exactly.")
