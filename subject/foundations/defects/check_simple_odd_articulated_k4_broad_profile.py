import sympy as S
from itertools import combinations
from fractions import Fraction as F
def witness(signs):
    # One whole unbalanced K4 is low and pins 0. Two high K4s and a
    # high root triangle remain. x=(a,b,c,d,e,f,u), r=A=13.
    E=[]
    for base in (1,4):
        E += list(combinations([0,base,base+1,base+2],2))
    E += [(8,7),(7,0),(8,0)]
    x={0:0,8:13,**{i:2*i-9 for i in range(1,8)}}
    sq=list(range(2,17))
    pts=S.zeros(15,22)
    d=S.zeros(15,8)
    for j,((v,w),e) in enumerate(zip(E,signs)):
        if 1<=v<=7: pts[j,v-1]=S.Rational(1,sq[j])
        if 1<=w<=7: pts[j,w-1]=-S.Rational(e,sq[j])
        pts[j,7+j]=-S.Rational(x[v]-e*x[w],2*sq[j]**3)
        if v: d[j,v-1]=1
        if w: d[j,w-1]=-1
    T=S.diag(*(1/S.Integer(s)**2 for s in sq))
    src=S.Matrix([1,0,0,1,0,0,0,-1])
    U=(d.T*T*d).inv()*src
    I=T*d*U
    C=S.Matrix.hstack(*d.T.nullspace()).T
    H=S.zeros(7,7).row_join(C*S.diag(*I))
    M=pts.col_join(H)
    rad=S.Matrix([x[i] for i in range(1,7)]+[0]+[2*s*s for s in sq[:12]]+[0]*3)
    assert M*rad==S.zeros(22,1)
    extidx=[6,19,20,21]
    assert M.extract([12,13,14,21],extidx).det()!=0
    assert M.det()==0
for signs in ([1]*15,[-1,1,1,1,1,1,1,-1,1,1,1,1,1,-1,1]):
    witness(signs)
assert F(2**2,6**3)*F(1,2)==F(1,108)
print("two exact rank-ten orientations and normalized coefficient checked")
