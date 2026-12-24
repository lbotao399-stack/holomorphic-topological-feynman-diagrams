from fractions import Fraction as Q
M=[[Q(i,5)**k for k in (0,3,5,7,9)] for i in range(1,6)]
d=Q(1)
for j in range(5):
    p=M[j][j]
    assert p>0
    d*=p
    for i in range(j+1,5):
        f=M[i][j]/p
        for k in range(j,5): M[i][k]-=f*M[j][k]
assert d==Q(68014743552,2384185791015625)
# Cκ=λ^1.5-2κ λ^2.5+(11/7)κ² λ^3.5-(4/9)κ³ λ^4.5.
assert tuple(Q(3+2*i,2)*b for i,b in enumerate((1,-2,Q(11,7),-Q(4,9)))) == (Q(3,2),-5,Q(11,2),-2)
# Those coefficients are exactly the expansion of (1-κλ)^2 (3/2-2κλ).
print("PASS exact five-level power determinant and moving-cap derivative")
