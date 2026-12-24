import sympy as s
A,B=s.symbols('A B',real=True)
f2=[(9*A*A+6*A*B-15*B*B-19)*s.Rational(2,27),(9*A**3-9*A*A*B-9*A*B*B+33*A+9*B**3+9*B)*s.Rational(2,27)]
f3=[-(216*A**4-288*A**3*B-432*A*A*B*B+297*A*A+864*A*B**3-378*A*B-360*B**4+81*B*B+469)/108,
 -(216*A**5-648*A**4*B+432*A**3*B*B+297*A**3+432*A*A*B**3-873*A*A*B-648*A*B**4+855*A*B*B-311*A+216*B**5-279*B**3-527*B)/108]


zD=-(81*A**6-270*A**5*B+135*A**4*B**2+243*A**4+540*A**3*B**3-972*A**3*B-945*A**2*B**4-774*A**2*B**2+3075*A**2+594*A*B**5+1476*A*B**3+1122*A*B-135*B**6+27*B**4-669*B**2-1055)/486-(768*A*A+384*B*B+1280)/3888
zE=-(27*A**7-135*A**6*B+243*A**5*B**2+81*A**5-135*A**4*B**3-387*A**4*B-135*A**3*B**4+522*A**3*B**2-255*A**3+243*A**2*B**5-198*A**2*B**3-897*A**2*B-135*A*B**6-27*A*B**4+327*A*B**2+971*A+27*B**7+9*B**5+9*B**3+27*B)/162

ZD0=(5760*A**6-19200*A**5*B+9600*A**4*B**2+12240*A**4+38400*A**3*B**3-31680*A**3*B-67200*A*A*B**4+21600*A*A*B*B+7515*A*A+42240*A*B**5+2880*A*B**3-12270*A*B-9600*B**6-5040*B**4+4755*B*B+43)/576+s.Rational(513,3888)
ZE0=(5760*A**7-28800*A**6*B+51840*A**5*B*B+12240*A**5-28800*A**4*B**3-52080*A**4*B-28800*A**3*B**4+85920*A**3*B*B+7515*A**3+51840*A*A*B**5-67680*A*A*B**3-24795*A*A*B-28800*A*B**6+24720*A*B**4+27045*A*B*B+2003*A+5760*B**7-3120*B**5-9765*B**3-757*B)/576-s.Rational(432,3888)*(A+B)
r,v=s.symbols('r v',real=True)
def rp(f):
 g=s.Poly(s.expand(f.subs(A,r*B)),B)
 assert all(i%2==0 for (i,),c in g.terms())
 return s.factor(sum(c*v**(i//2) for (i,),c in g.terms()))
def m(g,h):return s.factor(g[0]*h[1]-g[1]*h[0])

F,C0,C2=[rp(s.cancel(m(f2,g)/B)) for g in [f3,[ZD0,ZE0],[zD,zE]]]
fp=s.Poly(F,v);fa,fb,fc=fp.all_coeffs()
for w,ex in zip(fp.all_coeffs(),[
 16*(r-1)**3*(r+1)*(13*r+3)/27,
 32*(r-1)*(117*r*r-8*r+43)/243,
 16*(299*r-181)/729]):assert s.factor(w-ex)==0
branches=[(-1,-s.Rational(3,13)),(s.Rational(181,299),1)]
tops=[C2,C0+C2]
for Q in tops:
 R=s.rem(Q,F,v)
 n,dd=s.fraction(s.factor(R))
 L,M=s.Poly(n,v).all_coeffs()
 P=s.Poly(s.fraction(s.factor(fa*M*M-fb*M*L+fc*L*L))[0],r).sqf_part()
 for a,b in branches:
  for r0 in [a,b]:
   if P.eval(r0)==0:P=P.exquo(s.Poly(r-r0,r))
  assert s.Poly(dd,r).count_roots(a,b)==sum(s.Poly(dd,r).eval(x)==0 for x in [a,b])
  for (x,y),mult in P.intervals(eps=s.Rational(1,10**6),inf=a,sup=b):
   assert a<x<y<b
   assert s.Poly(L,r).count_roots(x,y)==0
   assert s.Poly(M,r).count_roots(x,y)==0
   r0=(x+y)/2
   assert L.subs(r,r0)*M.subs(r,r0)>0
result=[]
for r0 in [-s.Rational(1,2),s.Rational(2,3)]:
 roots=s.Poly(F.subs(r,r0),v).intervals(eps=s.Rational(1,10**6),inf=0)
 assert len(roots)==1
 (a,b),ex=roots[0]
 assert 0<a<b
 signs=[]
 for Q in tops:
  R=s.rem(Q,F,v).subs(r,r0)
  l,g=s.sign(R.subs(v,a)),s.sign(R.subs(v,b))
  assert l==g!=0
  signs.append(int(l))
 assert signs[0]==signs[1]
 result.append(signs)
print('exact positive-v branch signs for det(S2,C2) and det(S2,C0+C2) after dividing by B:',result)
