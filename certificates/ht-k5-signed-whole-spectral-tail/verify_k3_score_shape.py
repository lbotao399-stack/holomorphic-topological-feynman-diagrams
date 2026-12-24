"""Exact positive K5 score supplier replay, standalone."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from sys import argv

root = Path(argv[1])
for name, expected in {
    "retained_jacobian_angular_finite_prefix.py": "e380b897667b3bb692d885c72cff6d6c8c17c063e4451319049d2a33f40fe304",
    "whole_k1_refined_Haar_sides.py": "31a67092c990b6fd231a2e5a50e7d3c16802f95be9705e2a76b3920d1d14d886",
}.items():
    src = root / ("ht_mixed_K5_EA_" + name)
    assert sha256(src.read_bytes()).hexdigest() == expected
assert sha256(Path(__file__).with_name("ANGULAR_JACOBIAN_TAIL.md").read_bytes()).hexdigest() == (
    "55ebb81c3a1a6779488290a294723e7b44dc8925527f715c6e6c0814dc2ddf3c"
)
X = F(1773,1000)*F(45,112)*F(22,7)
haar, angle = F(817,1000), F(76,165)
scale = haar*F(4,9)*angle
def supplier(k,b):
    return scale*F(9,32)*F(8,15)*X/120*(k+1)**5*(
        F(40,(2*k+1)*(2*k+3))/b**6*(2*b+1)/(2*b+7)
        + F(60,2*k+1)/b**7*(2*b+1)/(2*b+8)
    )

N = 8
w = [F(1,2*N) if i in (0,N) else F(1,N) for i in range(N+1)]
c = [sum(w[i]*w[j] for i in range(N+1) for j in range(N+1) if i+j == z)
     for z in range(2*N+1)]
assert all(t > 0 for t in c) and sum(c)==1
def old(k): return supplier(k,F(k)-F(1,2))
def new(k): return sum(cj*supplier(k,F(k)-F(1,2)+F(j,4*N)) for j,cj in enumerate(c))

gain3 = old(3)-new(3)
assert F(".002098545") < new(3) < F(".002098546")
old_hi = F(".011290")
assert 0 < old_hi-gain3 < F(".009659")
for k in range(3,7):
    print(k, "old, revised, saving", *(float(x) for x in (old(k),new(k),old(k)-new(k))))
M = 256
far = scale*X/40*(F(M+1)/(M-F(1,2)))**5/(M-1)**2
old_tail = sum(old(k) for k in range(7,M))+far
new_tail = sum(new(k) for k in range(7,M))+far
assert 0 < new_tail < old_tail < F(".000355081")
g_fin = sum(old(k)-new(k) for k in range(3,7))
hi = old_hi-g_fin-(old_tail-new_tail)
assert 0 < hi < F(".009659")
print("tail old, revised, saving", *(float(x) for x in (old_tail,new_tail,old_tail-new_tail)))
print("recomposed upper using k3 only, k3-6, k3-6 plus tail", *(float(x) for x in (
    old_hi-gain3, old_hi-g_fin, hi)))
