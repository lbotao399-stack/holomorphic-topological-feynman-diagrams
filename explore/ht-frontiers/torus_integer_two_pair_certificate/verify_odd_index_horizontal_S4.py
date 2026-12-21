from fractions import Fraction as Q
def p(r): return ((5153*r-4085)*r-568)*r+588
a,b=Q(-366,1000),Q(-365,1000)
for _ in range(20):
 m=(a+b)/2
 if p(m)<0:a=m
 else:b=m
I=(a,b)
assert p(a)<0<p(b)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def mul(a,b):v=[x*y for x in a for y in b];return min(v),max(v)
def div(a,b):assert not b[0]<=0<=b[1];return mul(a,(1/b[1],1/b[0]))
def scale(a,x):return mul(a,(Q(x),Q(x)))
def poly(coeff): 
 v=(Q(0),Q(0))
 for c in coeff:v=add(mul(v,I),(Q(c),Q(c)))
 return v
rr1=poly([9613,44537,-234732,109324,62576,-19152,-4032]);rr0=poly([3869605,-7596720,3891669,357826,-590532,82488])
x2=poly([1,-2]);x3=mul(mul(x2,x2),x2)
s2=mul(poly([5,3]),poly([5,3]))
den1=scale(mul(mul(x3,poly([1,-1])),s2),81)
den0=scale(mul(x3,s2),9)
L1=div(scale(rr1,-8),den1);L0=div(neg(rr0),den0)
def atan_bounds(d,N):
 a=sum((Q((-1)**n,(2*n+1)*d**(2*n+1)) for n in range(N)),Q(0))
 b=a+Q((-1)**N,(2*N+1)*d**(2*N+1))
 return min(a,b),max(a,b)
piI=add(scale(atan_bounds(5,12),16),scale(atan_bounds(239,5),-4))
V=add(L0,mul(L1,scale(mul(piI,piI),4)))
assert Q(-264371,1000)<V[0] <= V[1]<Q(-264370,1000)
assert L0[1]<0 and L1[1]<0
# For arbitrary covector at this same shape, S2 is alpha times a negative coefficient.
N=poly([19,32,-23])
D=scale(mul(poly([1,-2]),poly([5,3])),9)
s2a=div(scale(N,-8),D)
assert s2a[1]<0
print('top',tuple(float(a) for a in L1),'constant',tuple(float(a) for a in L0),'sum',tuple(float(a) for a in V),'uniform',V[0]>-8000,V[1]<8000)
assert -287<V[0]<=V[1]<-252
