#!/usr/bin/env python3
import json,itertools as I,sympy as S
CINPUT="{\"edges\":[[0,4],[0,6],[0,8],[1,2],[1,5],[1,7],[1,9],[2,3],[2,6],[3,5],[4,7],[4,9],[5,6],[5,8],[6,7],[8,9],[3,4]],\"C\":[[0,0,0,-1,1,0,0,-1,0,-1,0,0,0,0,0,0,0],[1,-1,0,1,0,-1,0,0,1,0,1,0,0,0,0,0,0],[1,-1,0,1,0,0,-1,0,1,0,0,1,0,0,0,0,0],[0,0,0,-1,1,0,0,0,-1,0,0,0,1,0,0,0,0],[0,1,-1,-1,1,0,0,0,-1,0,0,0,0,1,0,0,0],[0,0,0,1,0,-1,0,0,1,0,0,0,0,0,1,0,0],[0,-1,1,1,0,0,-1,0,1,0,0,0,0,0,0,1,0],[-1,1,0,0,0,0,0,1,-1,0,0,0,0,0,0,0,1]],\"I\":[2,3,6,7,10,12,14,15]}"
D=json.loads(CINPUT); C=S.Matrix(D['C']); E=D['edges'];A=[E.index(list(t)) for t in [(0,8),(1,2),(2,3),(5,6),(0,4)]]
B=S.zeros(8)
for j in range(17):
 if j not in A:
    v=C[:,j];B+=(1000 if j in D['I'] or j==16 else 1)*v*v.T
assert B.is_positive_definite
X,Y,Z,W,R=S.symbols('X Y Z W R')
v=[C[:,j] for j in A];q=[k*k.T for k in v];P=0;h=0
for b in I.product([0,1],repeat=3):
 V=B+sum((t*q[j] for j,t in enumerate(b)),S.zeros(8))
 p0=V.det();a1=(V+q[3]).det()-p0;d0=(V+q[4]).det()-p0;d1=(V+q[3]+q[4]).det()-p0-a1-d0
 hh=(v[3].T*V.inv()*v[4])[0]*p0
 assert a1*d0-p0*d1==hh**2
 mon=S.prod(x if t else 1-x for x,t in zip((X,Y,Z),b))
 P+=mon*(p0+a1*W+d0*R+d1*W*R);h+=mon*hh
P=S.expand(P);h=S.expand(h);a0=P.subs({W:0,R:0});d1=P.coeff(R).coeff(W)
a1=P.coeff(W).subs(R,0);d0=P.coeff(R).subs(W,0)
assert S.expand(a1*d0-a0*d1-h*h)==0
K={s:[p.subs(Z,0),p.coeff(Z)] for s,p in [('h',h),('a0',a0),('d1',d1)]}
q={}
for s,p in K.items():
 q[s]=[S.Poly(t,(X,Y)).terms() for t in p]
h0,h1=K['h'];A,B=K['a0'];C,D=K['d1']
F={'d1_h_numerator':C*h1-D*h0,'a0_h_numerator':A*h1-B*h0,'Delta_numerator':C*B-D*A}
for k,v in F.items():q[k]=S.Poly(v,(X,Y)).terms()

for s,p in K.items():
 for t in p: assert all(c>0 for c in S.Poly(t,X,Y).coeffs())
for name,v in F.items():assert all(c>0 for c in S.Poly(v,X,Y).coeffs())
def ratio(a,b,vs):
 p=S.Poly(a,vs);q=S.Poly(b,vs);dd=p.as_dict();ee=q.as_dict()
 assert dd.keys()==ee.keys() and all(v>0 for v in dd.values()) and all(v>0 for v in ee.values())
 vv=[dd[k]/ee[k] for k in dd]
 w0,w1=min(vv),max(vv)
 return [str(w0),str(w1),float(w0),float(w1)]
checks={
"q0_D_h0_over_C_h1":ratio(D*h0,C*h1,(X,Y)),
"kappa_h_sq_over_a0_d1":ratio(h*h,a0*d1,(X,Y,Z)),
"a0_h_rel":ratio(A*h1-B*h0,A*h1,(X,Y)),
"Delta_rel":ratio(C*B-D*A,C*B,(X,Y))
}
for k,b in checks.items():print(k,b)
