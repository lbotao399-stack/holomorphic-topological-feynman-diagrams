"""Exact strict cuts, actual projected powers, Gamma normalization and coefficients."""
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
from math import factorial
E=list(combinations(range(5),2))
old=[int(x) for x in '2244343341']
b=[5-x for x in old]
move={(0,2):-1,(2,4):1,(0,3):1,(3,4):-1}
B={e:z+move.get(e,0) for e,z in zip(E,b)}
a=[5-B[e] for e in E]
assert ''.join(map(str,a))=='2334343332' and sum(a)==30 and min(a)>0
assert Counter(a)!=Counter(old)
assert all(sum(z for e,z in B.items() if v in e)==8 for v in range(5))
B.update({(v,5):2 for v in range(5)})
assert all(sum(z for e,z in B.items() if v in e)==10 for v in range(6))
assert ''.join(str(B[e]) for e in combinations(range(1,6),2))=='2122222322'
mover=(2,1,3); anchors=(0,4,5)
W=[[F(B[tuple(sorted((i,j)))],2) for j in anchors] for i in mover]
assert W==[[1,1,1],[F(3,2),1,1],[1,F(3,2),1]]
assert [B[tuple(sorted(e))] for e in combinations(mover,2)]==[2,2,1]
qcuts=[]
for mask in range(1,1023):
 p=list(range(5))
 def f(v):
  while p[v]!=v:v=p[v]
  return v
 subset=[i for i in range(10) if (mask>>i)&1]
 for i in subset:
  u,v=E[i];p[f(u)]=f(v)
 h=len(subset)-5+len({f(v) for v in range(5)})
 qcuts.append(sum(a[i] for i in subset)-5*h)
vcuts=[5*(r-1)-sum(B[e] for e in combinations(S,2)) for r in (2,3,4)
       for S in combinations(range(6),r)]
assert len(qcuts)==1022 and min(qcuts)==1 and len(vcuts)==50 and min(vcuts)==2

def gamma(z):
 z=F(z);assert z>0
 if z.denominator==1:return F(factorial(int(z)-1)),0
 assert z.denominator==2
 c=F(1)
 while z>F(1,2):z-=1;c*=z
 return c,1
def norm(aa):
 g,p=gamma(F(5,2));r,n=1/g,-p
 for x in aa:
  c,k=gamma(F(5-x,2));r*=c;n+=k
 return r,n # power of sqrt(pi)
assert norm(old)==(F(1,3),5) and norm(a)==(F(1,3),3)
# Collision U-site moment coefficient uses sum of the powers at each anchor.
assert [sum(row[k] for row in W) for k in range(3)]==[F(7,2),F(7,2),F(3)]
D=F(7,2);m=(D+1)*(D-F(3,2))/(4*D*D);n=(D+1)/(4*D)
G=[[1,1-8*m,1-4*n],[1-8*m,1,1-4*n],[1-4*n,1-4*n,1]]
x,y=W[:2]
dot=lambda a,b:sum(a[i]*b[j]*G[i][j] for i in range(3) for j in range(3))
assert (dot(x,x),dot(y,y),dot(x,y))==(F(45,49),F(277,196),F(51,49))
A2=F(1,6)-sum(x)/4+dot(x,x)/4
B2=F(1,6)-sum(y)/4+(dot(y,y)+dot(x,y))/4
relative=2*A2+F(16,7)*B2-F(27,28)
assert relative==-F(2591,1372) and F(7,75)*relative==-F(2591,14700)
assert F('.0000003207092108447623')*(1-F(13,80))>F(268,10**9)
mass=192*F(1,40)**2*F(268,10**9)/72**4
assert mass==F(67,55987200000000000)
print('strict Schwinger cuts',len(qcuts),'margin',min(qcuts))
print('strict completed position cuts',len(vcuts),'margin',min(vcuts))
print('projected site powers',W,'position key','2122222322','normalization (1/3)*pi^(3/2)')
print('J/4 full physical spectral centered c0,c2 / sqrt(pi)',F(7,75),F(7,75)*relative)
print('integrated positive J/4 mode1 slice lower',mass)
