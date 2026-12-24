from fractions import Fraction as F
from math import factorial,prod
import sympy as S
from hepp_w5_full_mode_certificate import mul_lin

def reconstruct_with_infinity(v, A, B=None, endpoint_tight=True, contour_tight=True, pole_nodes=None, endpoint_derivative=None, leading_k=6, pole_derivatives=None, extra_zero_orders=None, extra_top_taylor=None):
 """Independent exact inverse-mode coefficients A/x^6 and B/x^8; x=n+15/2."""
 A=F(A); B=None if B is None else F(B)
 D0=480*prod(range(1,16,2))**5*2**14*factorial(14)
 tight={0:2}|{a*a:(7 if a%2==0 else 3) for a in range(1,15)}
 if contour_tight:
  tight.update({a*a:5 for a in range(2,15,2)})
 elif endpoint_tight:
  tight.update({a*a:6 for a in range(2,13,2)})
  tight[196]=5
 X=S.Symbol("y")
 d=S.Poly(prod((X-r)**k for r,k in tight.items()),X)
 assert leading_k>=4
 loss=leading_k-3
 top=d.degree()-loss
 assert d.degree()==(58 if contour_tight else 64 if endpoint_tight else 72)
 ca=4**loss*D0*A
 cb=None if B is None else 4**(loss+1)*D0*B+ca*int(d.nth(d.degree()-1))
 assert ca.denominator==1 and (cb is None or cb.denominator==1)
 p=ca*X**top+(0 if cb is None else cb*X**(top-1))
 L=top if cb is None else top-1
 pole_nodes={} if pole_nodes is None else pole_nodes
 derivatives={} if pole_derivatives is None else dict(pole_derivatives)
 if endpoint_derivative is not None:
  assert 196 not in derivatives or derivatives[196]==endpoint_derivative
  derivatives[196]=endpoint_derivative
 assert set(derivatives)<=set(pole_nodes)<=set(tight)
 extra={} if extra_zero_orders is None else dict(extra_zero_orders)
 assert set(extra)<=set(derivatives) and all(2<=o<=tight[y] for y,o in extra.items())
 assert all(pole_nodes[y]==derivatives[y]==0 for y,o in extra.items() if o>2)
 top_taylor={} if extra_top_taylor is None else dict(extra_top_taylor)
 assert set(top_taylor)<=set(extra)
 N=L-len(pole_nodes)-len(derivatives)-sum(o-2 for o in extra.values())-len(top_taylor)
 ids=sorted(v)
 assert N>0 and len(ids)>=N and min(ids)>=0
 # Subtract the exact Hermite remainder through finite pole data.
 def jet(co,y,n=1):
  a=[F(0)]*(n+1)
  for c in reversed(co):
   for j in range(n,0,-1):a[j]=a[j]*y+a[j-1]
   a[0]=a[0]*y+c
  return a
 RM=[F(0)];WM=[F(1)]
 def add_step(y,c):
  nonlocal RM,WM
  RM += [F(0)]*(len(WM)-len(RM))
  for i,w in enumerate(WM):RM[i]+=c*w
  WM=mul_lin(WM,y)
 for y,value in sorted(pole_nodes.items()):
  value0=F(value)-F(p.subs(X,y))
  add_step(y,(value0-jet(RM,y)[0])/jet(WM,y)[0])
  if y in derivatives:
   value1=F(derivatives[y])-F(p.diff(X).subs(X,y))
   add_step(y,(value1-jet(RM,y)[1])/jet(WM,y)[1])
  for j in range(2,extra.get(y,2)):
   value=-F(p.diff(X,j).subs(X,y))/factorial(j)
   add_step(y,(value-jet(RM,y,j)[j])/jet(WM,y,j)[j])
  if y in top_taylor:
   j=extra[y]
   value=F(top_taylor[y])-F(p.diff(X,j).subs(X,y))/factorial(j)
   add_step(y,(value-jet(RM,y,j)[j])/jet(WM,y,j)[j])
 assert all(w.denominator==1 for w in RM) and all(w.denominator==1 for w in WM)
 ys=[(2*i+15)**2 for i in ids[:N]]
 Q=[(F(v[i])*D0*int(d.eval(y))-F(p.subs(X,y))-jet(RM,y)[0])/jet(WM,y)[0] for i,y in zip(ids[:N],ys)]
 assert len(Q)==N and all(q.denominator==1 for q in Q)
 for j in range(1,N):
  for i in reversed(range(j,N)):
   Q[i]=(Q[i]-Q[i-1])/(ys[i]-ys[i-j])
 V=[Q[-1]]
 for i in reversed(range(N-1)):
  V=mul_lin(V,ys[i]);V[0]+=Q[i]
 assert all(q.denominator==1 for q in V)
 ToP=lambda co:sum(x*X**j for j,x in enumerate(co))
 P=S.Poly(p+ToP(RM)+ToP(WM)*ToP(V),X)
 for y in pole_nodes:assert int(P.eval(y))==pole_nodes[y]
 for y in derivatives:assert P.diff().eval(y)==derivatives[y]
 for y,o in extra.items():
  for j in range(2,o):assert P.diff((X,j)).eval(y)==0
  if y in top_taylor:assert P.diff((X,o)).eval(y)==factorial(o)*top_taylor[y]
 for i in ids:
  y=(2*i+15)**2
  assert F(int(P.eval(y)),D0*int(d.eval(y)))==v[i],i
 g=S.gcd(P,d)
 return P.exquo(g),d.exquo(g),N

