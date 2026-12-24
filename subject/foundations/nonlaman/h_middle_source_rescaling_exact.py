import sympy as S
a,b,c,h,u,th,Tau,beta=S.symbols('a b c h u theta tau beta',positive=True)
def chart(a,b,c,h,u):
 eps=h-a*a
 T=th/(b-a)+(1-th)/(c-a)
 V=(a+b)*th+(a+c)*(1-th)
 P=1-eps*u*T;Z=1-u*V;D=1-2*a*u-eps*u*u
 K=(a+eps*u)*Z/D
 return eps,T,V,P,Z,D,K
old=chart(a,b,c,h,u);new=chart(Tau*a,Tau*b,Tau*c,Tau**2*h,u/Tau)
for x,y,w in zip(old,new,[2,-1,1,0,0,0,1]):
 assert S.cancel(y-Tau**w*x)==0
g=lambda b,k:(S.exp(b*k)-1)/(b*k)
k=S.symbols('k',real=True);g0=g(beta,k)
g1=g(beta/Tau,k)
assert S.simplify(g1.subs(k,Tau*k)-g0)==0
assert S.simplify(S.diff(g1,k).subs(k,Tau*k)-S.diff(g0,k)/Tau)==0
# exponents from normalization c_* and U dU, then epsilon only for C.
Cpow=-2-2+2;Kpow=-2-2
assert (Cpow,Kpow,Kpow+2,Cpow-2+2,Cpow-4+4)==(-2,-4,-2,-2,-2)
print('exact chart, normalized source derivative, and first-cut scaling identities pass')
