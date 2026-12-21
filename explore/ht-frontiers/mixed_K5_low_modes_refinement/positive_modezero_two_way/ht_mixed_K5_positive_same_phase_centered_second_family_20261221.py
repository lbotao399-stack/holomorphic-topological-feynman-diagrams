"""Universal centered second coefficient for the positive paired three-anchor family."""
from pathlib import Path
from hashlib import sha256
from collections import defaultdict
from fractions import Fraction as F
p=Path(__file__).resolve().parent/'ht_mixed_K5_higher_modes_exact_tail_constant_elementary_20261221.py'
b=p.read_bytes();assert sha256(b).hexdigest()=='f38c76c10e81f211bb1c546825b082c11be5af620e3b314952366ff51b41660c'
ctx={};exec(compile(b.decode().split('p=(1,5,-5,-1)')[0],str(p),'exec'),ctx)
pair,mul=ctx['pair'],ctx['mul']
def add(a,b):
    c=defaultdict(F,a)
    for j,k in b.items():c[j]+=k
    return c
def scale(a,v):return {j:k*v for j,k in a.items()}
def power(a,n):
    b={0:F(1)}
    for i in range(n):b=mul(b,a)
    return b
rho={0:F(1,2),1:-F(1,2)};om={0:F(1,2),1:F(1,2)}
P={0:F(1),1:F(5),2:F(-5),3:F(-1)}
PA=scale(mul(rho,add(scale(power(om,4),8),scale(power(rho,4),-3))),F(1,2))
PE=scale(mul(mul(power(rho,3),om),{1:F(1)}),F(2,3))
def integ(P,a,b):
    z=[F(0),F(0)];assert a in [0,1]
    for j,v in P.items():
        assert j<=b
        for l in range(a+1):
            for k,x in enumerate(pair(b-j+l,j)):z[k]+=2*v*(-1)**l*x
    return tuple(z)
JA=integ(scale(PA,30),0,5)
JB=integ(scale(mul(P,power(rho,2)),30),0,5)
c1=integ(scale(mul(P,add(scale(power(rho,2),F(1,12)),{0:-F(1,24)})),30),0,5)
c2=integ(scale(mul(P,om),-F(5,2)),1,4)
c3=integ(scale(PE,-240),0,6)
JC=tuple(c1[i]+c2[i]+c3[i] for i in range(2))
assert (JA,JB,JC)==((F(4,15),0),(F(32,105),0),(-F(9,70),0))
print('universal centered compact coefficient: ',JA[0],'*A2 +',JB[0],'*B2 +',JC[0])

def sample(D,x,y,c0):
    # Gamma recurrence ratios of the exact positive star.
    m03=(D+1)*(D-F(3,2))/(4*D*D)
    m05=(D+1)/(4*D)
    G=[[F(1),1-8*m03,1-4*m05],[1-8*m03,F(1),1-4*m05],[1-4*m05,1-4*m05,F(1)]]
    dot=lambda a,b:sum(a[i]*b[j]*G[i][j] for i in range(3) for j in range(3))
    X=F(1,6)-sum(x)/4+dot(x,x)/4
    Y=F(1,6)-sum(y)/4+dot(y,y)/4+dot(x,y)/4
    ratio=2*X+F(16,7)*Y-F(27,28)
    return m03,m05,X,Y,ratio,c0*ratio
a=sample(F(7,2),(F(3,2),F(1,2),F(1)),(F(3,2),F(1),F(1)),F(7,75))
b=sample(F(3),(F(1),)*3,(F(1),)*3,F(3,40))
assert a==(F(9,49),F(9,28),-F(25,147),-F(1,336),-F(257,196),-F(257,2100))
assert b==(F(1,6),F(1,3),-F(1,3),-F(1,12),-F(51,28),-F(153,1120))
for name,z in (('canonical (sqrt(pi) scale)',a),('analytic d=1 (pi^(3/2) scale)',b)):
    print(name,z)
