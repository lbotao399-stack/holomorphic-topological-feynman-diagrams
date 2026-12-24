from fractions import Fraction as F
lo,hi=map(F,['3.141592653589793','3.141592653589794'])
u=F('1.772453850905517')
v=F('1.807')
assert u*u>hi and (v*v+v**-2)/2>1+hi/4
A=(v+v**-3/3-F(4,3))/(lo/4)
assert F('.529')<A*lo/4<A*hi/4<F('.532')
s=F('.37')
assert (s+1/s)/2>1+F('.532')
ratio=((1-s)/2-(1-s**3)/6)/F('.529')
assert ratio<F('.298')
bound=hi**3*u*A*A*(hi/4+(1-hi/4)*F('.298'))
assert bound<F('21.4')
print('whole J/4 < 21.4')
