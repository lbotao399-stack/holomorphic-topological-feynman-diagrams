from fractions import Fraction as Q
l,h=Q('.5214571628655'),Q('.5214571628657')
def f(x):return (3-5*x)**2-4*x**5
assert 0<l<h<Q(3,5) and f(l)>0>f(h)
print("PASS calibrated-opening two-cap design exact node bracket")
