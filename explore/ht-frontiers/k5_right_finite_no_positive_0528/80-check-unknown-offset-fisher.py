from fractions import Fraction as Q
a,b=Q('.7966650766433'),Q('.7966650766434')
f=lambda r:Q(3,7)**3*Q(4,7)**4*r**7-(1-r)**4
assert 0<a<b<1 and f(a)<0<f(b)
e0=(1-b)**2/2;e1=(1-a)**2/2
assert Q('.0206725455282')<e0<e1<Q('.0206725455283')
print("PASS unknown-offset exact Fisher nodes")
