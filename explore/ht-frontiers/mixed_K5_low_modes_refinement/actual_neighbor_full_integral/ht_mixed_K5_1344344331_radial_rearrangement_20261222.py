from fractions import Fraction as F
lo=F('3.141592653589793')
hi=F('3.141592653589794')
root_hi=F('1.772453850905517')
v=F('1.807')
assert root_hi**2>hi
assert (v*v+1/(v*v))/2>1+hi/4
A=(v+1/(3*v**3)-F(4,3))/(lo/4)
upper=hi**3*root_hi*A*A
assert upper<F('25.1')
print('whole J/4 < 25.1')
