import sympy as S
I=S.I
u,A,B,C,c=S.symbols("u A B C c",real=True)
a=u+I;b=-a/(1+a);Q=(1+u)**2+1
U=a*b*A*B+a*A*C+b*B*C
D=-I*(1+u*u)-a*(A-C)/(1+a)+a*(B-C)
assert S.cancel(U.subs({A:c,B:c,C:c}),extension=I)==0
assert S.cancel(D.subs({A:c,B:c,C:c})+I*(1+u*u),extension=I)==0
ray={A:c+u*Q,B:c+1+u+u*u,C:c}
assert S.cancel(D.subs(ray),extension=I)==0
assert S.cancel(U.subs(ray)+I*(1+u*u)*c-a*b*u*Q*(1+u+u*u),extension=I)==0
assert S.cancel(D.subs({A:0,C:0})-(u*B+I*(B-1-u*u)),extension=I)==0
assert S.simplify(S.im(S.diff(D,A))+1/Q)==0
assert S.simplify(S.im(S.diff(D,C))-1/Q+1)==0
assert S.simplify(-S.sqrt(2)*(1+I)/32*13808*I*S.sqrt(2)*S.pi/567567-863*(1-I)*S.pi/567567)==0
print("PASS: exactly all limiting first-scale rays/axes and companions, and signed complete longitudinal benchmark")