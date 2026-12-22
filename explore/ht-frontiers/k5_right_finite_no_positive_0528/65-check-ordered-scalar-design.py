from fractions import Fraction as Q
from math import comb
def add(a,b):return tuple((a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b))))
def neg(a):return tuple(-x for x in a)
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 v=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):v[i+j]+=x*y
 return tuple(v)
def powp(a,n):
 r=(1,)
 for _ in range(n):r=mul(r,a)
 return r
def sc(c,a):return tuple(c*x for x in a)
def diff(a):return tuple(i*a[i] for i in range(1,len(a)))
def zero(a):return all(x==0 for x in a)
def muls(*a):
 out=(1,)
 for x in a:out=mul(out,x)
 return out
w=(0,1);omw=(1,-1);P=(63,-90,35);A=(21,-18,5);B=(99,-110,35);C=(33,-22,5)
def integ(j):return tuple(Q((-1)**i*comb(j,i),1)/(Q(5,2)+i) for i in range(j+1))
I2,I3=integ(2),integ(3)
assert zero(sub(I2,sc(Q(2,315),P)))
def ratdiff(n,d):return sub(mul(diff(n),d),mul(n,diff(d))),mul(d,d)
def eql(a,b):return zero(sub(mul(a[0],b[1]),mul(b[0],a[1])))
dd=ratdiff(powp(omw,3),mul(w,I2));md=ratdiff(I3,I2)
assert eql(dd,(sc(-945,muls(powp(omw,2),A)),sc(2,muls(w,w,P,P))))
assert eql(md,(sc(-315,muls(powp(omw,2),B)),sc(11,mul(P,P))))
rat=(sc(2,muls(w,w,B)),sc(33,A))
assert eql(rat,(mul(md[0],dd[1]),mul(md[1],dd[0])))
assert eql(ratdiff(*rat),(sc(4,muls(w,C,P)),sc(33,mul(A,A))))
for p,lower,upper in ((P,8,63),(A,8,21),(B,24,99),(C,16,33)):
 assert p[1]<0 and p[1]+2*p[2]<0
 assert sum(p)==lower and p[0]==upper
print("PASS exact ordered cutoff design concavity and elementary margin constants")
