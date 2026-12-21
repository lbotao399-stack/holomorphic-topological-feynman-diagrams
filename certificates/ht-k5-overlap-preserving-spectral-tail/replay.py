from fractions import Fraction as F
P=F(1773,1000)
assert P*P > F(22,7)
def B(k):
    b=F(k-4)
    g=F(7,4)
    c=1-7*g/b+56*g*g/b**2
    return F(9,32)*F(8,15)*P/120*(k+1)**5*(F(40,(2*k+1)*(2*k+3))/b**6+F(60,2*k+1)/b**7*c)
M=256
r=sum(B(k) for k in range(32,M))+P/40*F(M+1,M-4)**5/(M-F(9,2))**2
assert r < F(782,10**7)
print('tail k>=32 in W/120 strictly less than 0.0000782; exact diagnostic=',float(r))
