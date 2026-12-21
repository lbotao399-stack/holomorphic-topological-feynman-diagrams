
import sympy as s
z,x,y=s.symbols('z x y',real=True);i=s.I
def top(a,b,d,k):
 vars=s.Matrix([x,y]);q=vars.dot(vars)
 out=[]
 for group,I in [((a,b,-b),b),((b,a,-a),a)]:
  H=-2*d.dot(vars)*I.dot(vars)/(q*(q+4))
  val=0
  for c in group:
   den=s.prod((c[0]-p[0])-i*z*(p-c).dot(p-c)/2 for p in group if p!=c)
   R=H.subs({x:-i-z*c[0],y:-z*c[1]})/den
   val+=-2*s.re(s.expand(s.series(R,z,0,k+1).removeO()).coeff(z,k))
  out.append(s.factor(val))
 J=q+4;xx=a.dot(vars);yy=b.dot(vars);u=z*z
 Pa=(J+u*a.dot(a))**2-4*u*xx*xx;Pb=(J+u*b.dot(b))**2-4*u*yy*yy
 H2=-8*d.dot(vars)*((J+u*a.dot(a))*yy+(J+u*b.dot(b))*xx)/(Pa*Pb*(q+9))
 out.append(8*s.expand(s.series(H2.subs({x:-i,y:0}),z,0,k-1).removeO()).coeff(z,k-2))
 return out
ans=[]
for X,Y in [(1,2),(2,-1)]:
 a=s.Matrix([4*X+Y,-4*Y+X]);b=s.Matrix([4*X-Y,-4*Y-X]);d=s.Matrix([Y,X])
 v=top(a,b,d,4)
 print('square',X,Y,v,flush=True);ans.append(sum(v))
print('square sum',s.factor(sum(ans)),flush=True)
ans=[]
for X,Y in [(1,3),(4,-2),(5,1)]:
 a=s.Matrix([s.Rational(5*X+Y,2),(X-15*Y)/(2*s.sqrt(3))])
 b=s.Matrix([s.Rational(5*X-Y,2),(-X-15*Y)/(2*s.sqrt(3))])
 d=s.Matrix([s.Rational(3*Y,2),s.sqrt(3)*X/2])
 v=top(a,b,d,6)
 print('hex',X,Y,v,flush=True);ans.append(sum(v))
print('hex sum',s.factor(sum(ans)),flush=True)

