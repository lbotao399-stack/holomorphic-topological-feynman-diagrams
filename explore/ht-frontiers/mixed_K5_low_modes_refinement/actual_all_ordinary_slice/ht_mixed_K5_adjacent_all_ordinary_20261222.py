from itertools import combinations,permutations
from fractions import Fraction as F
from math import factorial
E=list(combinations(range(5),2))
b=dict(zip(E,[5-int(x) for x in '2244343341']))
for e,d in [((1,3),1),((0,4),1),((0,1),-1),((3,4),-1)]: b[e]+=d
a=[5-b[e] for e in E]
assert ''.join(map(str,a))=='3243333342'
assert [b[e] for e in [(1,2),(2,3),(1,3)]]==[2,2,2]
assert all(sum(v for e,v in b.items() if i in e)==8 for i in range(5))
def margin(mask):
    p=list(range(5))
    def find(x):
        while p[x]!=x:x=p[x]
        return x
    inds=[i for i in range(10) if mask>>i&1]
    for i in inds:
        x,y=E[i];p[find(x)]=find(y)
    loops=len(inds)-5+len(set(map(find,range(5))))
    return sum(a[i] for i in inds)-5*loops
assert min(map(margin,range(1,1023)))==1
b.update({(i,5):2 for i in range(5)})
assert min(5*(k-1)-sum(b[e] for e in combinations(S,2))
           for k in (2,3,4) for S in combinations(range(6),k))==2
def g(z):
    if z.denominator==1:return F(factorial(z.numerator-1)),0
    v=F(1)
    while z>F(1,2):z-=1;v*=z
    return v,1
r,t=g(F(5,2));r,t=1/r,-t
for x in a:
    h,p=g(F(5-x,2));r*=h;t+=p
assert (r,t)==(F(1,3),3)
print('3243333342 strict Schwinger/position margins (1,2), Gamma π^(3/2)/3')
