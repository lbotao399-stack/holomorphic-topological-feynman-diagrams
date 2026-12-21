from fractions import Fraction as F
rt=F('1.772453850905517')
assert rt*rt>F('3.141592653589794')
assert F(9,16)*F(8,15)*(F(20,2)+F(120,2))==21
def bd(N):
 return F(7,80)*rt*(1+F(23,4)/(N-F(19,4)))**5/(N-F(21,4))**2
for N,target in [(32,'.000580'),(64,'.000073'),(100,'.000024')]:
 assert bd(N)<F(target)
print('refined true-perimeter tail caps exact; no finite prefix evaluated')
