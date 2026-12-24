import sympy as S,json
n=8
t=S.symbols('t'); P=S.Poly(S.legendre(n,t),t)
T=10**16; WS=10**45
def mul(u,v):
 a=[x*y for x in u for y in v];return min(a),max(a)
def sq(u):
 a,b=u;m=max(a*a,b*b);l=0 if a<=0<=b else min(a*a,b*b)
 return l,m
out=[]
for (lo,hi),m in P.intervals(eps=S.Rational(1,10**54)):
 assert m==1 and -1<lo<hi<1
 zx=1+(lo+hi)/20
 xi=int(S.floor(zx*T+S.Rational(1,2))); yy=S.Rational(xi,T)
 assert max(abs(yy-(1+lo/10)),abs(yy-(1+hi/10)))<S.Rational(1,T)
 hh=(0,0)
 for c in P.diff().all_coeffs():
  u,v=mul(hh,(lo,hi));hh=(u+c,v+c)
 u,v=sq((lo,hi)); a,b=mul((1-v,1-u),sq(hh))
 assert a>0
 lower=int(S.floor(WS/(5*b))); upper=int(S.ceiling(WS/(5*a)))
 assert lower>0 and upper-lower<100
 out.append([str(xi),str(lower),str(upper)])
assert len(out)==n
assert sum(int(q[1]) for q in out)<=WS//5<=sum(int(q[2]) for q in out)
print(json.dumps({'T':str(T),'WS':str(WS),'n':n,'rows':out}))
