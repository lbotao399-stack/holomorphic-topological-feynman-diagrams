from itertools import product
from fractions import Fraction as Q
from collections import Counter
edges=((0,1),(0,3),(3,1),(0,4),(4,1),(0,2),(1,2),(0,5),(5,2))
def swaps(labels):
    b,ax,dx,ay,dy,c,e,az,dz=labels
    return (dx==b,ax==b,dy==b,ay==b,dz==c,az==c,c==e,b==c,c==e)
def parity(v,labels):
    from math import prod
    return (-1)**(1+sum(i==v for i,j in edges))*prod(t for t,(i,j) in zip(labels,edges) if v in (i,j))
dist=Counter()
for labels in product((-1,1),repeat=9):
    sw=swaps(labels)
    dist[sum(sw)]+=1
    assert all(sw)==(len(set(labels))==1)
    for v in range(1,6):
        assert parity(v,labels) in (-1,1)
print("label-preserving swap count distribution",sorted(dist.items()))
for B in (-1,1):
    C=-B
    labels=(B,)*5+(C,)*4
    assert swaps(labels)==(True,True,True,True,True,True,True,False,True)
    assert tuple(parity(v,labels) for v in range(1,6))==(-1,-C,1,1,1)
    assert -Q(3,2)+3*Q(1,2)==0
    normal_switch=(-1 if C==1 else 1)
    assert normal_switch**2==1
    pieces=(-Q(1,9),-B*C*Q(1,3),-B*C*Q(1,3),-B*B*Q(1,3))
    assert sum(pieces)==Q(2,9)
    print("B,C=",B,C,"corner coefficients / pi^2:",pieces,"sum",sum(pieces))
