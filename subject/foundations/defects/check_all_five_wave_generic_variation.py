import sympy as S
from itertools import product
A,u,w,U,W,Cy,Cz,Ky,Kz=S.symbols('A u w U W Cy Cz Ky Kz')
b,L,Y,c,e,Z=map(S.Rational,[2,3,5,7,11,13])
def row(n,d):
 out=[0]*n
 for i,x in d.items():out[i]=x
 return out
h=[row(10,{2:Y,4:-U/b,6:U/Y}),row(10,{3:Z,7:-W/c,9:W/Z}),
   row(10,{4:-U/b,5:U/L}),row(10,{4:U/b,7:-W/c,8:-(U-W)/e})]
for sl,sy,se,sz in product([-1,1],repeat=4):
 dy=A-sy*u;dz=A-sz*w;dc=A-w
 re=[row(10,{0:-1,4:-(A-u)/(2*b)}),row(10,{0:-sl,5:-(A-sl*u)/(2*L)}),
     row(10,{0:-sy*Cy,2:Ky,6:-Cy*dy/(2*Y)}),row(10,{1:-1,7:-dc/(2*c)}),
     row(10,{0:1,1:-se,8:-(u-se*w)/(2*e)}),row(10,{1:-sz*Cz,3:Kz,9:-Cz*dz/(2*Z)})]
 d=S.Matrix(h+re).det(method='domain-ge')
 want=A*(1-sl)*(Y*Cy*dy+2*Ky*U)*(Z*Cz*dz+2*Kz*W)*U*(se*U*dc+W*(u-se*A))/(16*b*L*Y*c*e*Z)
 assert S.expand(d-want)==0
print('all 16 symbolic weighted image determinants passed, both real splits retained')
R=S.symbols('R',positive=True); H=S.Function('H')
I=-S.sin(R)/(2*R**2)+S.Rational(3,2)*R**2*H(R)
dR=S.diff(I,R).subs(S.Derivative(H(R),R),-S.sin(R)/R**5)
assert S.simplify(dR-2*I/R+S.cos(R)/(2*R**2)-S.sin(R)/(2*R**3))==0
print('exact derivative identity for node slope passed')
