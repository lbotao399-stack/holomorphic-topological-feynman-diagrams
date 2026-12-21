"""Fractions-only Fourier replay for the physically normalized K^-7 term."""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
from collections import defaultdict
from math import comb
p=Path(__file__).resolve().parent/'ht_mixed_K5_higher_modes_exact_tail_constant_elementary_20261221.py'
b=p.read_bytes()
assert sha256(b).hexdigest()=='f38c76c10e81f211bb1c546825b082c11be5af620e3b314952366ff51b41660c'
ctx={};exec(compile(b.decode().split('p=(1,5,-5,-1)')[0],str(p),'exec'),ctx)
pair=ctx['pair'];mul=ctx['mul']

# Independent elementary signed Fermi density moments; pi factors cancel.
J=F(3,8)*(F(4,3)+3*F(4,15))+F(1,8)*F(16,15)
assert J==F(14,15)
m03=(F(3,8)*(F(16,15)+3*F(16,105))+F(1,8)*F(32,35))/4/J
m05=(F(5,16)*(F(4,3)+6*F(4,15)+F(4,35))
     +F(2,16)*(F(16,15)+3*F(16,105))+F(1,16)*F(32,35))/4/J
assert (m03,m05)==(F(9,49),F(9,28))
G=[[F(1),1-8*m03,1-4*m05],[1-8*m03,F(1),1-4*m05],[1-4*m05,1-4*m05,F(1)]]
gx=(F(3,2),F(1,2),F(1));gy=(F(3,2),F(1),F(1))
dot=lambda a,b:sum(a[i]*b[j]*G[i][j] for i in range(3) for j in range(3))
mx,my,mxy=dot(gx,gx),dot(gy,gy),dot(gx,gy)
assert (mx,my,mxy)==(F(81,49),F(277,196),F(69,49))
a2=F(1,6)-F(3,4)+mx/4
b2=F(1,6)-F(7,8)+my/4+mxy/4
assert (a2,b2)==(-F(25,147),-F(1,336))

# q^2 polynomial bookkeeping; rho=(1−q²)/2.
def add(a,b):
    c=defaultdict(F,a)
    for j,k in b.items():c[j]+=k
    return c
def scale(a,x):return {j:v*x for j,v in a.items()}
def power(a,n):
    b={0:F(1)}
    for _ in range(n):b=mul(b,a)
    return b
r={0:F(1,2),1:-F(1,2)};s={0:F(1,2),1:F(1,2)}
P={0:F(1),1:F(5),2:F(-5),3:F(-1)}
PA=scale(mul(r,add(scale(power(s,4),8),scale(power(r,4),-3))),F(1,2))
PE=scale(mul(mul(power(r,3),s),{1:F(1)}),F(2,3))
terms=[
 (scale(P,F(15,4)),0,3),
 (scale(PA,30*a2),0,5),
 (scale(mul(P,add(scale(power(r,2),b2+F(1,12)),{0:-F(1,24)})),30),0,5),
 (scale(mul(P,s),-F(5,2)),1,4),
 (scale(PE,-240),0,6),
]
V=[]
for poly,a,b in terms: # P(q²) t^a(1−t)^b times common sqrt(t[1−q²(1−t)])
    row=[F(0),F(0)]
    for j,v in poly.items():
        if not v: continue
        assert j<=b
        for h in range(a+1):
            h0,h1=pair(b-j+h,j)
            w=2*v*(-1)**h*comb(a,h)
            row[0]+=w*h0;row[1]+=w*h1
    V.append(tuple(row))
assert V==[(F(1,2),F(0)),(-F(20,441),F(0)),(-F(41,1470),-F(65,16384)),
           (-F(8,105),F(65,16384)),(-F(8,315),F(0))]
S=tuple(sum(v[j] for v in V) for j in range(2))
assert S==(F(239,735),F(0))
assert F(7,10)*S[0]==F(239,1050)
print('independent physical site moments',m03,m05,'gradient moments',mx,my,mxy)
for row in V:print('second correction 1 and pi^2 channel',row)
print('sum',S,'physical K^-7 coefficient / sqrt(pi):',F(7,10)*S[0])
