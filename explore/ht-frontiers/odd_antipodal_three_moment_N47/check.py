from fractions import Fraction as Q
from math import comb, factorial
def I(a,b=None):
  return (Q(a),Q(a if b is None else b))
def add(x,y):return(x[0]+y[0],x[1]+y[1])
def neg(x):return(-x[1],-x[0])
def sub(x,y):return add(x,neg(y))
def mul(x,y):
  rr=[a*b for a in x for b in y];return min(rr),max(rr)
def sc(a,x):return mul(I(a),x)
def pw(x,k):
  y=I(1)
  for _ in range(k):y=mul(y,x)
  return y
def sm(seq):
  x=I(0)
  for y in seq:x=add(x,y)
  return x
def amounts(M,h):
  m=add(I(20),sc(Q(1,2),M));u=sub(m,sc(Q(1,2),h))
  ss=[None]+[add(pw(u,j),sc(Q(1,2),pw(h,j))) for j in range(1,8)]
  tt=[None]+[add(I(20),sc(Q(1,2),pw(M,j))) for j in range(1,8)]
  return m,ss,tt
def C(M,h):
  m,ss,tt=amounts(M,h)
  return sub(add(ss[3],sc(2,mul(m,ss[2]))),add(sc(6,mul(m,tt[2])),sc(5,tt[3])))
def gam(s):
  x=[I(1)]
  for j in range(1,8):
    x.append(sm(sc(comb(j-1,i-1)*factorial(i-1),mul(s[i],x[j-i])) for i in range(1,j+1)))
  return x
def F(M,h,weights):
  _,ss,tt=amounts(M,h); X,Y=gam(ss),gam(tt); n=len(weights)-1
  return sm(sc(w,mul(X[j],Y[n-j])) for j,w in enumerate(weights))
ml,mr=Q(2043,100),Q(2044,100)
for m,hl,hr,fl,fr in [(ml,744984,744985,1200000,1230000),(mr,743034,743035,-630000,-590000)]:
 hl,hr=Q(hl,100000),Q(hr,100000)
 assert C(I(m),I(hl))[0]>0 and C(I(m),I(hr))[1]<0
 q=F(I(m),I(hl,hr),[63,-35,-10,-6,-5,-7])
 assert fl<q[0] and q[1]<fr
h=I(Q(743034,100000),Q(744985,100000))
q=F(I(ml,mr),h,[Q(i,16) for i in [429,-231,-63,-35,-25,-21,-21,-33]])
assert q[1]<-20000000000000
print('PASS exact cubic brackets, opposite fifth signs, uniform negative seventh')

def coeff(n):
  from fractions import Fraction
  def prod(seq):
    a=Fraction(1)
    for u in seq:a*=u
    return a
  out=[Fraction(0) for _ in range(n+1)]
  for h in range(1,n+1):
    k=h//2
    w=prod(Fraction(2*l+1,2) for l in range(k))/factorial(k)*comb(n-1,h-1)
    for a in range(h+1):
      for b in range(n-h+1):
        out[a+b]+=w*(-1)**a*comb(h,a)*comb(n-h,b)
  return out
assert [8*c for c in coeff(5)]==[63,-35,-10,-6,-5,-7]
assert [16*c for c in coeff(7)]==[429,-231,-63,-35,-25,-21,-21,-33]
print('PASS direct expansion of the physical odd coefficient rows')
