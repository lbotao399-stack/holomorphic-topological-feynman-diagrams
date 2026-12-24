from fractions import Fraction as F
from math import comb, factorial

def moment(p,j):
    out=F(0)
    for a,b,c,d in [(F(134,100),F(-68,100),F(0),F(1,2)),
                    (F(125,100),F(-50,100),F(1,2),F(1))]:
        out+=sum(F(comb(p,k))*a**(p-k)*b**k
                 *(d**(j+k+1)-c**(j+k+1))/(j+k+1) for k in range(p+1))
    return out

for p,row in [(4,[F('1.282'),F('.413'),F('.217')]),
              (3,[F('1.160'),F('.420'),F('.236')])]:
    assert all(moment(p,j)<b for j,b in enumerate(row))
A,D,U=F('1.282'),F('1.36')*F('1.160'),F('1.01')
H1,H2=F('1.56')/F('.99'),2/F('.99')**2
L0,L1=F('.413')*H1,F('1.36')*(F('.420')+F('1.160')*U)
J0,J1=F('.217')*H2/2,F('1.36')*(F('.236')*H1/2+F('.420'))
G=[F(4,7)*factorial(j) for j in range(4)]
EX32=F(12,5)*(F(2,5)-F(2,7)-F(2,9)+F(2,11))
P=F(64,21)*EX32*(A*G[1]+D*U*G[2])
Q=F(16,7)*F(256,525)*(J0*G[0]+J1*G[1]+F(2,11)*(L0*G[1]+L1*G[2])
    +A*G[1]+D*U*G[2]+F(246,143)*(A*G[2]+D*U*G[3]))
fourth=F(8,189)*2*257*(F(11,10)*A*4/F(21,8)+F(5,4)*D*U*32/(7*F(21,8)))
assert F(8,189)*(P+Q)<F(4,5) and fourth<125
assert (F(4,5)+F(125,2600))/2600<F(7,21120)
print('strict rational cubic, quartic, and tuned window margins verified')
