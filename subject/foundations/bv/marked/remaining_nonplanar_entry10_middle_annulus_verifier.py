from fractions import Fraction as F
import math
p=F(91859319735862503476970325776510516839957,3028013341153189434839468921189674726195200000)
q=F(-6513557955637343081811147829631,17739021963946062064842084943134720000)
m=30
lo=sum((F(6,(2*i+1)*3**(2*i+1)) for i in range(m+1)),F(0))
hi=lo+F(6,(2*m+3)*3**(2*m+3))/F(8,9)
A,B=sorted([p+q*lo,p+q*hi])
err=F(4*1792*112,32*64)*hi*F(1,4)**11/F(13)/F(3,4)
print('strict error',math.nextafter(float(err),math.inf))
print('full annular',math.nextafter(float(A-err),-math.inf),math.nextafter(float(B+err),math.inf))
assert A-err>0
