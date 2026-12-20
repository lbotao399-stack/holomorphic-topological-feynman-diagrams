import sympy as s
import mpmath as m
t=s.symbols('t',positive=True); Q=s.Rational
a=(-3*t**4+t**2-1+3/t**2)/16
b=(-3*t**4-t**2-1-3/t**2)/8
def both(f):return s.expand(f+f.subs(t,1/t)/t**2)
om=s.log((1+t)/(1-t))
cases=[
 (a,b,(-3/t+3/t**5)/4,-t**2/30-Q(16,15)*s.log(t)+Q(8,15)*s.log(1+t*t)-Q(3,20)/t**4,-Q(11,60)+Q(8,15)*s.log(2),Q(227,900),-Q(16,15)),
 (t*t*a,-t*t*b,(3*t**5-3*t)/4,3*t**6/28-Q(187,420)*t**2+Q(64,105)*s.log(t)-Q(32,105)*s.log(1+t*t)+Q(1,70)/t**4,-Q(34,105)-Q(32,105)*s.log(2),-Q(7904,11025),Q(64,105))]
for a,b,c,R,end0,start0,log0 in cases:
 pa=s.integrate(both(a),t);pa-=pa.subs(t,1)
 pb=s.integrate(both(b),t)
 assert s.cancel(s.diff(R,t)-c+pa*2/(1-t*t)+pb/(1+t*t))==0
 F=pa*om+pb*s.atan(t)+R
 assert s.simplify(pb.subs(t,1)*s.pi/4+R.subs(t,1)-end0)==0
 assert s.simplify(s.limit(F-log0*s.log(t),t,0,dir='+')-start0)==0
print('exact rational IBP, endpoint expansions and finite parts passed')
m.mp.dps=35
def f(a,b):
 if a==0:return m.mpf(0)
 d=a*a-b*b
 if d==0:return 4*a/(15*abs(a)**3)
 B=abs(b)
 if d>0:
  v=m.sqrt(d); j=(m.atan(v/B) if B else m.pi/2)/v
 else:
  v=m.sqrt(-d); j=m.asinh(v/abs(a))/v
 return a*((a*a+2*b*b)*j-3*B)/(d*d)
def H(u,sign):return f(1-u,1+u)+sign*f(1+u,1-u)
for x in [m.mpf('0.2'),m.mpf(1),m.mpf(5)]:
 for sign in [-1,1]:
  a,b=1-x,1+x
  raw=m.quad(lambda h:h*(a/m.sqrt(a*a+h)+sign*b/m.sqrt(b*b+h))/((a*a+h)*(b*b+h))**m.mpf('1.5'),[0,1,m.inf])
  assert abs(raw-H(x,sign))<m.mpf('1e-18')
R=m.mpf(1000)
for sign,ex,ref in [
 (-1,1,8*m.log(2)/15-m.mpf(98)/225),(1,2,m.mpf(4334)/11025-32*m.log(2)/105)]:
 finite=m.quad(lambda u:u**ex*H(u,sign),[m.mpf('1e-7'),1,2,8,64,R])+ (m.mpf(8)/15 if sign==-1 else -m.mpf(32)/105)*m.log(R)
 assert abs(finite-ref)<m.mpf('1e-5')
 print(sign,'raw finite-part approximation',float(finite),'exact',float(ref))

