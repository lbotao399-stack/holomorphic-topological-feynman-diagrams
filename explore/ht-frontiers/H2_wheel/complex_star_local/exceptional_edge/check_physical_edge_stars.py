import sympy as S
X,t,v,e=S.symbols('X t v epsilon',real=True)
I=S.I
a=I;b=-(1+e)*(1+I)/2
x=X*(1-t)/2;z=X*(1+t)/2;y=e/(1+e)+X*v
U=lambda x,y,z:a*b*x*y+a*x*z+b*y*z
Q=-(1+e)*(t+I)*v/2+I*(1-t*t)/4
p=U(x,y,z);q=U(1-x,1-y,1-z)
assert S.simplify(p-X*(-e*(t+I)/2+X*Q))==0
assert S.simplify(q-X*(t/2+I*((1+e)*v-S.Rational(1,2))+X*Q))==0
z1=S.simplify((q/X).subs({t:1,v:0}))
assert S.simplify(z1-(1-I)/2)==0
print("PASS: exact physical edge stars and off-cut anchor for fixed positive detuning")
