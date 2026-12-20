import sympy as S
from itertools import product
A,u,w,z,x,U,W,Z,X=S.symbols('A u w z x U W Z X')
b,c,e,f,a,d,h,k=map(S.Rational,[2,3,5,7,11,13,17,19])
def row(sp,tm):
 v=[0]*12
 for i,t in sp.items():v[i]=t
 for i,t in tm.items():v[4+i]=t
 return v
hol=[row({},{0:-U/b,2:U/e}),row({},{1:-W/c,3:W/f}),
row({},{0:U/b,4:-(U-Z)/a,6:-X/h,7:(X-Z)/k}),
row({},{1:W/c,5:-(W-Z)/d,6:-X/h,7:(X-Z)/k})]
for se,sf,sa,sd in product([-1,1],repeat=4):
 rr=[row({0:-1},{0:-(A-u)/(2*b)}),row({1:-1},{1:-(A-w)/(2*c)}),row({0:-se},{2:-(A-se*u)/(2*e)}),row({1:-sf},{3:-(A-sf*w)/(2*f)}),row({0:1,2:-sa},{4:-(u-sa*z)/(2*a)}),row({1:1,2:-sd},{5:-(w-sd*z)/(2*d)}),row({3:-1},{6:-(A-x)/(2*h)}),row({3:1,2:-1},{7:-(x-z)/(2*k)})]
 P=z*(U-W)+sa*u*(W-Z)+sd*w*(Z-U)
 want=-sa*sd*(1-se)*(1-sf)*A*A*U*W*(X*(A-z)-Z*(A-x))*P/(16*b*c*e*f*a*d*h*k)
 got=S.Matrix(hol+rr).det(method='domain-ge')
 assert S.expand(got-want)==0
G=S.Matrix([[-1,0,0,0],[0,-1,0,0],[-1,0,0,0],[0,-1,0,0],[1,0,-1,0],[0,1,-1,0],[0,0,0,-1],[0,0,-1,1]])
C=S.Matrix([[-1,0,1,0,0,0,0,0],[0,-1,0,1,0,0,0,0],[1,0,0,0,1,0,-1,-1],[0,1,0,0,0,1,-1,-1]])
I=[2,3,4,5]
assert G.row_join(S.eye(8)[:,I]).det()==-1 and C[:,I].det()==1
B=lambda a,b:S.gamma(a)*S.gamma(b)/S.gamma(a+b)
assert S.simplify(-B(S.Rational(1),S.Rational(3,2))*S.pi/2)==-S.pi/3
assert S.simplify(16/S.pi**2*B(S.Rational(3,2),S.Rational(3,2))**2)==S.Rational(1,4)
print('16 symbolic determinant gates, outer orientation, rank2 direct sign and beta prefactor passed')
