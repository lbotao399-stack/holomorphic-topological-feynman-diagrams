
import sympy as S
a,b,c,s,w,v = S.symbols('a b c s w v', positive=True)
L=1+b+c
M=b*(1+c)+L*(a+s)
D=b*c+(b+c)*a
A=c+L*a/b
kap=A+M*w/(b*s)
bet=(D+c*s)/(b*s)
gam=c/b
d0=s*(b*(1+c)+L*a)+M*w
d=d0+M*v
j0=D*s+(D+(b+c)*s)*w
eta=bet+j0/(b*s*v)
pairs=[
 ("d0 normalization", d0-b*s*(kap+1)),
 ("d normalization", d*(eta-bet)-b*s*((kap+1)*eta+kap)),
 ("v dlog", 1/v-S.diff(d,v)/d+S.diff(eta,v)/(eta+kap/(1+kap))),
 ("w dlog", S.diff(d0,w)/d0-S.diff(kap,w)/(kap+1)),
 ("s dlog", 1/s-S.diff(M,s)/M+S.diff(bet,s)/(bet+A/(1+A))),
 ("a dlog", L/(b*(1+c)+L*a)-S.diff(A,a)/(1+A)),
 ("b dlog", 1/b-1/L+S.diff(gam,b)/(gam+c/(1+c))),
]
for label,x in pairs:
 z=S.factor(x)
 print(label,z)
 assert z==0
for obj,x,l,u in [(eta,v,S.oo,bet),(kap,w,A,S.oo),(bet,s,S.oo,gam),(A,a,c,S.oo),(gam,b,S.oo,0)]:
 assert S.simplify(S.limit(obj,x,0,dir='+')-l)==0 if l != S.oo else S.limit(obj,x,0,dir='+')==S.oo
 assert S.simplify(S.limit(obj,x,S.oo)-u)==0 if u != S.oo else S.limit(obj,x,S.oo)==S.oo
print('all physical endpoint limits verified')

