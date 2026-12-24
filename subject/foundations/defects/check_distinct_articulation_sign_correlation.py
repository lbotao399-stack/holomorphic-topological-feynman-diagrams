from fractions import Fraction as Q
from itertools import product
# Directions choose which endpoint receives the sign in each edge expansion.
def allocations(k,edges):
    out=[]
    for choices in product((0,1),repeat=len(edges)):
        marked=[0]*k
        for e,j in zip(edges,choices):marked[e[j]]+=1
        if all(not(m%2) for m in marked):out.append(marked)
    return out
for k in range(1,10):
    path=[(i,i+1) for i in range(k-1)]
    star=[(0,i)for i in range(1,k)]
    assert len(allocations(k,path))==(k%2)
    assert len(allocations(k,star))==(k%2)
assert allocations(3,[(0,1),(1,2)])==[[0,2,0]]
endpoint_signed=Q(1,3)-4*Q(5,96)
assert endpoint_signed==Q(1,8)
assert endpoint_signed/Q(1,3)==Q(3,8)
assert Q(1,4)*Q(3,8)*Q(1,9)**3==Q(1,7776)
assert Q(1,7776)>Q(1,10**6)
print("Tree allocation parity, exact K4 endpoint moment, and rank-nine witness verified.")
