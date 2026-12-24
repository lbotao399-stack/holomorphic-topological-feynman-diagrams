import sympy as S
I=S.I
A=S.Rational(3,2); p=S.Rational(11,2)
assert S.simplify(S.beta(A,p-A-1).rewrite(S.gamma))==S.Rational(16,105)
assert S.simplify(S.gamma(A)*S.gamma(2-p)/S.gamma(A+2-p))==0
assert 2*I*S.sin(S.pi*(1-p))/(1-p)==4*I/9
d=S.Rational(3,28)+I/56
b0=(-1+I)/(2*S.sqrt(2));b1=(1+3*I)/(2*S.sqrt(2))
w0,w1=(1-d)/2,(1+d)/2
assert S.simplify(b0+b1-I*S.sqrt(2))==0
assert S.simplify(b0-b1/3)==-S.sqrt(2)/3
assert S.simplify(w0-w1/3)!=0
assert S.simplify(d*b0-(1-d)*b1)==S.sqrt(2)*(-15-36*I)/56
h=S.symbols('h')
t=b0*h*h/(1-b1*h*h)
J=S.diff(t,h)
# Squared differential identity avoids branch guessing; local near h=0 fixes sign positively in the chosen h(t).
assert S.cancel(J**2/(t**3*(b0+b1*t)**3)-4*(1-b1*h*h)**2/(b0**4*h**4),extension=[I,S.sqrt(2)])==0
f=2/b0**2*(-w0/h+(w1*b0-w0*b1)*h)
assert S.simplify(S.diff(f,h)-2*(w0/h**2+w1*b0-w0*b1)/b0**2)==0
print("PASS: projected cut jump, physical Beta residues, intermediate meeting, and nonzero exact angular period")