from oldbase import *
f=lru_cache(None)(f)
def modes_bern(j):
 d=j+1; N=2*j+3; A=[1]
 for r in range(d):
  a,rem=divmod((3*r+d+8)*A[r]-(2*r+2*d+6)*(A[r-1] if r else 0),r+1)
  assert rem==0;A.append(a)
 def a(r):return A[r] if r>=0 else 0
 def b(r):return a(r)-2*a(r-1)
 def w(p,l):
  if not l:return F(1)
  lo=p+l+1;hi=p+2*l-1
  if lo>hi:prod=1
  elif lo>0:prod=f(hi)//f(lo-1)
  elif hi<0:prod=(-1)**(l-1)*f(-lo)//f(-hi-1) if l%2 else - (f(-lo)//f(-hi-1))
  else:prod=0
  # explicit parity after integer ratio, not floor of a signed noninteger
  if lo<=hi<0:prod=(-1)**(l-1)*(f(-lo)//f(-hi-1))
  return F(p*prod,4**l*f(l))
 pre=[F(f(2*(j-l)+3),6*4**(j-l)*f(j-l)*f(j-l+1)) for l in range(j+1)]
 def v(p):return sum(w(p,l)*((p+F(1,2))*pre[l]+j-l+1) for l in range(j+1))
 vs=[v(-i) for i in range(d+1)]
 c=[]
 for k in range(d+1):
  r=d-k;gamma=F(k*(a(r)+b(r))+a(r-1)+2*b(r-1),2*4**j*f(k))
  assert gamma>0 and gamma==sum((-1)**i*comb(k,i)*vs[i] for i in range(k+1))/f(k)
  c.append(F(48,5)*f(2*j)*gamma/f(N-k))
 d=N-2
 b=[c[k]/comb(d,k) if k<len(c) else F(0) for k in range(d+1)]
 mass=sum(c[k]*F(f(k)*f(N-k),f(N+1)) for k in range(len(c)))
 assert mass==F(48,5)*f(2*j)*v(1)/f(2*j+4)
 if j==0:assert b==[F(12,5),F(24,5)]
 if j==1:assert mass==F(17,100)
 if j<=3:
  raw=[(i+1)*v for i,v in enumerate(density(j)[1:])];q=[]
  for i,r in enumerate(raw):q.append(r+(2*q[-1] if i else 0)-(q[-2] if i>=2 else 0))
  assert q[-2:]==[0,0];q=q[:-2]
  old=[sum(q[k]*F(comb(i,k),comb(d,k)) for k in range(i+1)) for i in range(d+1)]
  assert old==b
 return b
