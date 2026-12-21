import sys,pickle
from fractions import Fraction as F
rows=pickle.load(open(sys.argv[1],'rb')); V=[[] for _ in range(8)]
for i,j,k,l,m,n,p,q,r,s in rows:
    A=min(r+s,F(9,2)); E=2*i+2*j+k+3*p+2*q+A-F(43,2); H=i+j+p+q-8; K=i+j+p-F(7,2)
    if E: V[0].append(E-max(H,0))
    else: assert (H,q)==(-3,0)
    if q>=5: V[1].append(E-q+F(9,2)-max(K,0))
    for g in range(3):
        v=min(g,1)
        h=2*(i+j)+g*k+(2+g)*p+v*q+A+4+g-F(11,2)*(2+g+v)
        V[g+2].append(h-max(K,0))
    V[5].append(2*(i+j+k)+4*p+q+A-F(43,2)-max(i+j+k+2*p-8,0))
    for g in (0,1):
        h=i+j+g*k+(1+g)*p+g*q+A+2+g-F(11,2)*(1+2*g)
        V[6+g].append(h)
assert list(map(min,V))==[F(1),F(9,2),F(3,2),F(2),F(1,2),F(2),F(3,2),F(2)]
print("PASS: all eight second-to-first scale exact margins")