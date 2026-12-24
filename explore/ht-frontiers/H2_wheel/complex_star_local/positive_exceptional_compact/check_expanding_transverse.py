import sys,pickle
from fractions import Fraction as F
rows=pickle.load(open(sys.argv[1],'rb')); A=F(3,4)
minima=[[],[],[],[],[],[]]; lead=[]
for i,j,k,l,m,n,p,q,r,s in rows:
    angle=min(r+s,F(9,2))
    E=2*i+2*j+k+3*p+2*q+angle-F(43,2)
    H=i+j+p+q-8
    K=i+j+p-F(7,2)
    if E==0: lead.append((H,q))
    else: minima[0].append(E-A*max(H,0))
    if q>=5: minima[1].append(E-q+F(9,2)-A*max(K,0))
    for g in range(3):
        v=min(g,1)
        Fg=2*(i+j)+g*k+(2+g)*p+v*q+angle+4+g-F(11,2)*(2+g+v)
        minima[g+2].append(Fg-A*max(K,0))
    G=2*(i+j+k)+4*p+q+angle-F(43,2)
    minima[5].append(G-A*max(i+j+k+2*p-8,0))
assert len(lead)==74 and set(lead)=={(-3,0)}
assert list(map(min,minima))==[F(1),F(39,8),F(15,8),F(19,8),F(9,8),F(9,4)]
print("PASS: all six exact growth margins and all 74 leading-row S weights")