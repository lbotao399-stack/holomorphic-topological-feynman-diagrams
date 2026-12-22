from fractions import Fraction as F
from math import prod
Q=2**96
nd=[F(x,100000000) for x in [0,1703709,6698730,14644661,25000000,37059048,50000000,62940952,75000000,85355339,93301270,98296291,100000000]]
den=[abs(prod(t-v for j,v in enumerate(nd) if i!=j)) for i,t in enumerate(nd)]
L=max(sum(prod(max(abs(F(k,1024)-v),abs(F(k+1,1024)-v)) for j,v in enumerate(nd) if i!=j)/den[i] for i in range(13)) for k in range(1024))
Lcap=F(206544550422990271960906896750,Q)
assert L <= Lcap
rho=F(1,40)
E0=2*10**12*rho**13/(1-rho)
dev=F(29058455812824397434822,Q)
ma=F((-18044432446693536940410466-18018375215329872315046669)//2,Q)
mb=F((43928797121387518596589355+43954841992956299931227775)//2,Q)
err=Lcap*dev+(1+Lcap)*E0
left=F(145,1000)+F(1,1000)*(-ma-err)/(mb-ma)
right=F(145,1000)+F(1,1000)*(-ma+err)/(mb-ma)
out=[(left*Q).__floor__(),(right*Q).__ceil__()]
assert 11511037412105815457039129502<=out[0] and out[1]<=11511233337755405660140497138
print("PASS exact second N4 zero localization",out)
