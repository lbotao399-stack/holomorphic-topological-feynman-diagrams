import sympy as s
n,j,A,B,z,x,y=s.symbols('n j A B z x y',real=True)
I=s.I
a=s.Matrix([n,A]);b=s.Matrix([j,B]);w=s.Matrix([-I-z*n,-z*A])
qa=s.expand(w.dot(w))
D=lambda c:(a[0]-c[0])-I*z*(c-a).dot(c-a)/2
E=lambda c:1+(w+z*c).dot(w+z*c)
for c in [b,-b,-a]:
 assert s.expand(E(c)-2*I*z*D(c))==0
Z=s.expand(b.dot(w)*E(-a)+a.dot(w)*(E(b)+E(-b)))
V=s.expand(2*(b.dot(w)*(1+z*z*a.dot(a))+a.dot(w)*(1+z*z*b.dot(b))))
assert s.rem(Z-V,qa,z)==0
for sign in [-1,1]:
 alpha=n+sign*I*A;beta=j+sign*I*B;zr=-I/alpha
 assert s.cancel(qa.subs(z,zr))==0
 assert s.cancel((w[1]-sign*I*w[0]).subs(z,zr))==0
 U=alpha+beta
 assert s.cancel(alpha*(beta*(1+zr*zr*a.dot(a))+alpha*(1+zr*zr*b.dot(b)))-(alpha*U-beta*s.conjugate(U)))==0
print('pole-center sign, common numerator, and null-line complex identities verified')
