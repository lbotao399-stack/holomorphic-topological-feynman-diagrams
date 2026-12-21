import sys,pickle
from fractions import Fraction as F
from collections import Counter
import sympy as S
R=pickle.load(open(sys.argv[1],'rb'))
central=[];large=[];small=[];poly=[[] for _ in range(5)];first=[[],[]]
lead=Counter()
for i,j,k,l,m,n,p,q,r,s in R:
    A=min(r+s,F(9,2));E=i+2*j+2*k+3*p+2*q+A-F(43,2);H=j+k+p+q-8;K=j+k+p-F(7,2)
    if E==1: lead[H,q]+=1
    central.append(E-max(H,0))
    if q>=5: large.append(E-q+F(9,2)-max(K,0))
    small.append(2*(i+j+k)+4*p+q+A-F(43,2)-max(i+j+k+2*p-8,0))
    for at,(L,g) in zip(poly,[(0,0),(0,1),(0,2),(1,0),(1,1)]):
        h=min(g,1)
        at.append(2*(j+k)+g*i+(2+g)*p+h*q+A+4+g-F(11,2)*(2+g+h)-L*K)
    for g in (0,1):
        first[g].append(j+k+g*i+(1+g)*p+g*q+A+2+g-F(11,2)*(1+2*g))
assert lead=={(-2,0):23,(-1,2):9}
assert [min(central),min(large),min(small)]==[1,F(9,2),2]
assert list(map(min,poly))==[4,F(7,2),3,F(5,2),2]
assert list(map(min,first))==[F(5,2),2]
assert S.expand(-(109+181*S.I)*(-S.I-1))==-72+290*S.I
print("PASS: quarter-phase signed source, coupled shell margins, and finite tangent benchmark")