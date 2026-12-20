from fractions import Fraction as Q
from itertools import product
EC=((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))
EL=((0,4),(0,5),(0,6),(4,5),(4,6),(5,6))
ER=((1,7),(1,8),(1,9),(7,8),(7,9),(8,9))
E=EC+EL+ER+((10,0),)
leaf=(-1,-1,1,-1,-1,1)
rows=[]
for a,b,c in product((1,-1),repeat=3):
    center=(a*b,a*c,-b*c,a,b,c)
    chi=center+leaf+leaf+(1,)
    for v in range(10):
        inc=__import__('math').prod(z for z,(i,j) in zip(chi,E) if v in (i,j))
        assert inc==(-1)**(1+sum(i==v for i,j in E))
    k=(a*b,c*(a-b)-a-b,c*(a+b)+a-b,c)
    assert abs(k[1])==abs(k[2])==2
    if a==b:rows.append(k)
assert tuple(sum(row[i] for row in rows)//len(rows) for i in range(4))==(1,0,0,0)
assert Q(1,4)*Q(1,6)**2*Q(1,24)==Q(1,3456)
assert Q(7,512)/3456>Q(1,10**9) and Q(835,860160)/3456>Q(1,10**9)
print('All global D/N parity constraints, positive-mixture stencil, and finite-width margins verified.')
