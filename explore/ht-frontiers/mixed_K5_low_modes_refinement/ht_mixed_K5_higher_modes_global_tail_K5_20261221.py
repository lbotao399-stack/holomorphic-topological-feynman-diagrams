"""Small Fraction-only constants/replay for the globally paired tail."""
from fractions import Fraction as F
from argparse import ArgumentParser
p=ArgumentParser();p.add_argument('K',nargs='?',type=int,default=12);K=p.parse_args().K
assert K>=2
# π<22/7 by the standard rational inequality; compare squares.
assert F(22,7)<F(16,9)**2
assert F(9,8)+F(9,8)+F(5,4)==F(7,2)
q=16*F(22,7)*F(16,9)/((2*K+1)*(K*K-1)**2)
n=(q.numerator*10**18+q.denominator-1)//q.denominator
print('K',K,'strict rational physical tail upper',q,'outward decimal',f'{n//10**18}.{n%10**18:018d}')
if K==12:assert q==F(5632,32207175)<F(175,10**6)
# Check slice data/rational independent geometric ratio.
X=(F(17,145),F(432,725),F(576,725));Y=(F(-15,113),F(-336,565),F(448,565))
H=(1-X[0]*Y[0]-X[1]*Y[1])/(X[2]*Y[2])
assert H==F(137,63)>F(17,8)
n0=F(1,4)*F(64,63)*F(273,1000)**2
assert n0<F(19,1000)
print('strict signed-slice n upper',n0)
