import sympy as s
l,y,p,Y=s.symbols('l y p Y')
T=(1+l)*(1-3*l)/2+(6*l-1)*Y+2*l/(1+l)*Y**2-4*l/(1+l)**2*Y**3
S=(5*l-1)/2+l*l/(1+l)*Y-2*l/(1+l)**2*Y**2
th=(1-4*p)/2+(7*p-1)*y+2*p*y**2-4*p*y**3
sh=(1-p)*(6*p-1)/2+p*p*y-2*p*(1-p)*y*y
Z=lambda t:s.factor((t/(1+l)**2).subs(Y,(1+l)*y).subs(l,p/(1-p)))
assert s.cancel(Z(T)-th)==0 and s.cancel(Z(S)-sh)==0
R=s.Rational
assert s.cancel(sh.subs(y,R(1,4))-((1-p)*(23*p-4)+2*p*p)/8)==0
assert s.cancel(th.subs(y,R(1,4))-(4-3*p)/16)==0
assert th.subs(y,1)==3*p-R(1,2)
assert s.expand((th+sh).subs(y,1))==R(9,2)*p-1
assert s.expand(s.diff(th,y).subs(y,1))==-1-p
br=(1-p)*(6*p-1)/(4*y)+R(3,2)*p*p-5*p*(1-p)*y
assert s.cancel(s.diff(sh,y)+sh/(2*y)-br)==0
assert s.expand(1+p-(1-p)*(6*p-1)/4-R(3,2)*p*p)==(5-3*p)/4
print('exact universal supercritical layer root-comparison identities')
