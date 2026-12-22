from check40_48 import *
def bern(b,x):
 d=len(b)-1
 return sum(y*comb(d,i)*x**i*(1-x)**(d-i) for i,y in enumerate(b))
def lift(q):return [x+y for x,y in zip(left(q),right(q))]
for j in (0,1,2,3,10,30,91):
 b=modes_bern(j); d=len(b)-1; U=F(1,32);c=[b[k]*comb(d,k) for k in range(d+1) if b[k]]
 local=[sum(c[k]*U**(d-k)*F(comb(k,i-d+k),comb(d,i))*(1-U)**(i-d+k) for k in range(max(0,d-i),len(c))) for i in range(d+1)][::-1]
 def Xmul(q):return [U*x+(1-U)*y for x,y in zip(right(q),lift(q))]
 B=[U*v for v in left(local)]
 V=[y-2*x+z for y,x,z in zip(B,Xmul(local),Xmul(left(derivative(local))))]
 B0=left(b)
 V0=[y-2*x+z for y,x,z in zip(B0,right(b),right(left(derivative(b))))]
 for v in map(F,['0','1/3','1/2','2/3','1']):
  X=1-U+U*v
  assert bern(local,v)==bern(b,X)
  assert bern(B,v)==bern(B0,X) and bern(V,v)==bern(V0,X)
  assert bern(derivative(B),v)==U*bern(derivative(B0),X)
  assert bern(derivative(V),v)==U*bern(derivative(V0),X)
 print('PASS exact restriction and derivative scale',j,flush=True)
