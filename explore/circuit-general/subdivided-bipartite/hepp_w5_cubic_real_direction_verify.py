"""Exact interval certificate for the projective real zero of the physical cubic."""
from fractions import Fraction as F
from pathlib import Path
import json,sys

def add(a,b): return a[0]+b[0], a[1]+b[1]
def mul(a,b):
 x=[q*r for q in a for r in b];return min(x),max(x)
def cn(x): return F(x),F(x)
def prod(*ts):
 a=cn(1)
 for b in ts:a=mul(a,b)
 return a
def powi(x,n):return prod(*([x]*n))
def sum_i(*ts):
 a=cn(0)
 for b in ts:a=add(a,b)
 return a
def tan_inv_bounds(d,n):
 s=sum((F((-1)**j,(2*j+1)*d**(2*j+1)) for j in range(n)),F(0))
 u=s+F((-1)**n,(2*n+1)*d**(2*n+1))
 return min(s,u),max(s,u)
pib=add(mul(cn(16),tan_inv_bounds(5,75)),mul(cn(-4),tan_inv_bounds(239,30)))
data=json.loads(Path(sys.argv[1]).read_text())
def cc(k):
 return sum_i(*[mul(cn(q),powi(pib,p)) for q,p in zip(data[k],(3,5,7))])
a,b,c,d=map(cc,("V","UV_st2","UV_s2t","U"))
assert all(x[1]<0 for x in (a,b,c,d))
disc=sum_i(prod(cn(18),a,b,c,d),prod(cn(-4),powi(b,3),d),prod(powi(b,2),powi(c,2)),prod(cn(-4),a,powi(c,3)),prod(cn(-27),powi(a,2),powi(d,2)))
assert disc[1]<0
x0=F("-0.378094351934027");x1=F("-0.378094351934026")
def val(x):return sum_i(prod(a,cn(x**3)),prod(b,cn(x*x)),prod(c,cn(x)),d)
assert val(x0)[0]>0 and val(x1)[1]<0
assert F("-0.000559056885314")<disc[0]<disc[1]<F("-0.000559056885313")
print("4 negative coefficients; discriminant strictly negative; unique projective slope in",float(x0),float(x1))
