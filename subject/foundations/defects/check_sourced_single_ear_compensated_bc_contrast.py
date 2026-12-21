from fractions import Fraction as F
from itertools import combinations
E=list(combinations(range(4),2))+[(0,4),(4,1),(6,5),(5,0),(6,0)]
for ch in ((-1,-1,1,-1,-1,1),(-1,1,-1,1,1,1)):
 for isD in (False,True):
  core=list(ch)
  ear=[1,1]
  if isD: core[0]=+1;ear=[-1,-1]
  assert core[3:]==list(ch[3:])
  chi=core+ear+[1,1,-1]
  for v in range(6):
   w=1
   for e,z in zip(E,chi):
    if v in e: w*=z
   assert w==(-1)**(1+sum(p[0]==v for p in E))
assert (F(1,7)-F(3,7))/(F(1,7)+F(3,7))==-F(1,2)
assert F(25,3024)+F(25,6048)==F(25,2016)
print('compensated actual BC labels and exact contrast pass')
