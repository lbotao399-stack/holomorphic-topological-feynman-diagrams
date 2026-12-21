import sympy as S
a,b,c,d,e,f,z=S.symbols('a b c d e f z',positive=True)
A=a+d+e; E=c+e+f; K=A*E-e**2; P=d*E+e*f
L=S.Matrix([[A,-d,-e],[-d,b+d+f,-f],[-e,-f,E]])
tau=L.det()
u,v,w=L.adjugate()*S.Matrix([0,1,0])/tau
assert S.cancel(v-K/tau)==0 and S.cancel(u-P/tau)==0
H=S.Matrix([[A,-e],[-e,E]])
Sig=H.inv()/2
l=S.Matrix([0,-v]); r=S.Matrix([v-w,u-v])
assert (Sig*l+v*S.Matrix([e,A])/(2*K)).applyfunc(S.cancel)==S.zeros(2,1)
assert (Sig*r-v*S.Matrix([c,-a])/(2*K)).applyfunc(S.cancel)==S.zeros(2,1)
cov=(l.T*Sig*r)[0]
for i,poly in enumerate((a*E-2*e*c,3*a*A)):
 assert S.cancel(cov*Sig[i,i]+2*(Sig*l)[i]*(Sig*r)[i]-v**2*poly/(4*K**2))==0
p=H.inv()*S.Matrix([-a,c])
ls=v-w-v*p[1]; ms=(r.T*p)[0]
assert S.cancel(ls-2*a*e*v/K)==0 and S.cancel(ms+2*a*c*v/K)==0
Hs=S.Matrix([[a+b+c,a,-c],[a,A,-e],[-c,-e,E]])
assert all(k>0 for k in S.Poly(Hs.det()-4*a*e*c,a,b,c,d,e,f).coeffs())
assert S.cancel(tau.diff(a)-(b+d)*(c+e)-f*(b+c+d+e))==0
print('exact mixed Wick insertions, Schur means, triangle bound and reflection slope pass')
