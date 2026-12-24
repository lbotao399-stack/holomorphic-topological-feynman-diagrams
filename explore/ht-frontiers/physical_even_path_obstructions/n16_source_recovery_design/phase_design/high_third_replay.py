from fractions import Fraction as F
from math import comb
from pathlib import Path
import json,sys
sys.set_int_max_str_digits(0)
p=Path(__file__).resolve().parents[1]/'high_interval_preflight/preflight.json'
data=json.loads(p.read_text())['channels']
C=[tuple(map(F,data[str(k)]['box'])) for k in range(3,8)]
# Coarse outward decimals keep replay small but still rational.
outer=[('21.7574','21.8397'),('1.4487','1.5894'),('-8.2126','-7.8805'),('22.3187','22.4198'),('-2.9584','-2.8618')]
A=[]
for k,((l,u),(a,b)) in enumerate(zip(outer,C),3):
 l,u=F(l),F(u);assert l<a<=b<u; A.append((l*k*(k-1)*(k-2),u*k*(k-1)*(k-2)))
def ev(z,i):
 return sum(a[i]*z**k for k,a in enumerate(A))
h=F(7,2)
for l in [F(j,4) for j in range(14)]:
 u=l+F(1,4)
 for i in range(5):
  b=sum(A[k][0]*sum(F(comb(k,j)*comb(i,j),comb(4,j))*l**(k-j)*(u-l)**j for j in range(min(i,k)+1)) for k in range(5))
  assert b>0
shift=[sum(k*A[k][1]*comb(k-1,j)*h**(k-1-j) for k in range(j+1,5)) for j in range(4)]
assert max(shift)<0
assert ev(F(4),0)>0 and ev(F(9,2),1)<0
print('positive P-third through 7/2 and decreasing thereafter; positive at 4, negative at 9/2')
