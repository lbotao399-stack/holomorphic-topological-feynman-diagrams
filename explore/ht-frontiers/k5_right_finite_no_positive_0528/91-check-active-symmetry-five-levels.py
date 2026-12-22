from fractions import Fraction as Q
M=[[Q(i,5)**k for k in (0,1,3,5,7)] for i in range(1,6)]
d=Q(1)
for j in range(5):
    p=M[j][j]
    assert p>0
    d*=p
    for i in range(j+1,5):
        f=M[i][j]/p
        for k in range(j,5):
            M[i][k]-=f*M[j][k]
assert d==Q(2032128,6103515625)
print("PASS exact active symmetry five-cap matrix")
