import sympy as S
I=S.I;pi=S.pi
e,s,x,y,z=S.symbols("e s x y z",real=True)
a=I;b=-(1+e)*(1+I)/2
U=lambda x,y,z:a*b*x*y+a*x*z+b*y*z
V=lambda x,y,z:U(1-x,1-y,1-z)
s0=1/(1+e)
assert S.cancel(S.re(U(x,y,z))-(1+e)*y*(x-z)/2)==0
assert S.cancel(S.im(U(x,y,z))-x*z+(1+e)*y*(x+z)/2)==0
assert S.cancel(U(s/2,s0*s/2,s/2),extension=I)==0
assert S.cancel(V(s/2,s0*s/2,s/2)+I*e*(1-s/2),extension=I)==0
assert S.cancel(V(s/2,s0*(s/2+e),s/2),extension=I)==0
assert S.cancel(U(s/2,s0*(s/2+e),s/2)+I*e*s/2,extension=I)==0
tp,tm=pi/2,-pi/2
assert S.exp(2*I*tp)==S.exp(2*I*tm)==-1
assert S.exp(-5*I*(tm-tp)/2)==I
assert S.exp(-2*I*(tm-tp))==1
assert S.simplify(S.expand_complex(-6904*(1+I)*pi*S.exp(-5*I*tm/2)*(1-S.exp(2*I*tm))/567567))==13808*I*S.sqrt(2)*pi/567567
assert S.expand(-pi*pi*(109+181*I)*(S.exp(-2*I*tm)-1)/80640)==pi*pi*(109+181*I)/40320 or S.simplify(S.expand(-pi*pi*(109+181*I)*(S.exp(-2*I*tm)-1)/80640)-pi*pi*(109+181*I)/40320)==0
print("PASS: signed negative benchmark, exact fixed-detuning rays and opposite-star values")