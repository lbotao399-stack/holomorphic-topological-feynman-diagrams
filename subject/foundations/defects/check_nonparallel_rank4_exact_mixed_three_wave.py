from itertools import product
import sympy as S
A,u,phi,K,C=S.symbols('A u phi K C')
b,c,X,Y,Z=map(S.Rational,[5,7,11,13,17])
def row(n,d):
    r=[0]*n
    for i,x in d.items():r[i]=x
    return r
h=[row(8,{0:X,3:-phi/b,4:phi/X}),row(8,{1:Y,3:-phi/b,5:phi/Y}),
   row(8,{2:Z,3:-phi/b,7:phi/Z}),row(8,{3:phi/b,6:-phi/c})]
for sg,a,d,f in product((-1,1),repeat=4):
    real=[row(9,{0:-1,4:-(A-u)/(2*b)}),
          row(9,{0:-a,5:-(A-a*u)/(2*X)}),
          row(9,{0:-d,6:-(A-d*u)/(2*Y)}),
          row(9,{0:-sg,7:-(A-sg*u)/(2*c)}),
          row(9,{0:-C*f,8:-C*(A-f*u)/(2*Z),3:K})]
    got=S.Matrix([[0]+r for r in h]+real).det(method='domain-ge')
    want=-A*(1-sg)*phi*(A-a*u)*(A-d*u)*(C*(A-f*u)+2*phi*K/Z)/(16*b*c)
    assert S.expand(got-want)==0
print('16 symbolic sign-dependent real/hol minors in split-first chart passed')
s,t,v=S.symbols('s t v')
lam=s+t+v-S.Rational(3,2)
for j,w in [(1,v-S.Rational(1,2)),(2,(v-S.Rational(1,2))**2+S.Rational(1,6))]:
    assert S.expand(S.integrate(lam**j,(s,0,1),(t,0,1))-w)==0
print('exact split moments and original orientation:',(-16)*(-1))
# independent arithmetic of reflection + determinant + heat transforms
rho=S.symbols('rho')
raw=-2*rho/(16)
pref=16/S.sqrt(S.pi)*raw*S.gamma(S.Rational(3,2))**2*S.sqrt(S.pi)**3
assert S.simplify(pref+S.pi**2*rho/2)==0
print('reflected e amplitude multiplier:',pref)
