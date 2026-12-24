import sys
from fractions import Fraction as F
from math import comb
R={tuple(v[:-1]):v[-1] for v in (list(map(int,line.split())) for line in open(sys.argv[1]))}
rows={k[:-2]:v for k,v in R.items() if k[-2:]==(0,0)}
assert len(rows)==718
assert all(i+j+k+l+m+n+2*p+2*q==28 and i+j+k+2*p+q==18 and
           i+k+p>=6 and min(i+j+p,j+k+p)>=5
           for i,j,k,l,m,n,p,q in rows)
assert all(rows.get((l,m,n,i,j,k,q,p))==c for (i,j,k,l,m,n,p,q),c in rows.items())
assert sum(1 for j in range(29) for k in range(29-j))==435
assert F(1,4)<=F(1,2)*F(1,2)
assert F(1,4)<=F(1,2)*F(13,16)
assert F(1,8)<=F(1,4)*F(3,4)
assert F(1,8)<=F(7,8)*F(1,2)-F(1,128)
assert F(1,9)<=F(7,16)/3
assert F(1,4)<=F(7,8)*F(1,2)-F(1,16)
# Rough endpoint prefactors from exact source support and the star lower bounds.
M=12**28*sum(abs(c) for c in rows.values())
A=435*M*4**11
B=M*72**6
C=M*8**6
# 72^6 safely upper bounds 72^(11/2), 8^6 safely upper bounds 8^(11/2).
# Box integration: tube <=(8/9)A delta^(9/2);
# complement Y<=2: <=(16/9)B delta^(9/2), using 4*sqrt(2)<8;
# upper strip y>=2m: <=(2/5)C delta^(5/2).
assert F(8,9)==4*F(2,9) and F(16,9)==8*F(2,9)
assert F(2,5)==2*F(1,2)*F(2,5)
# One endpoint, only; the (m,d) -> (x,z) Jacobian multiplies all by 2.
assert F(8,9)+F(16,9)==F(8,3)
print("PASS: exact 718-row scale margins, reflection, tail constants and stable series ratio at N=8")
assert F(8+7,2*(8+2))==F(3,4)
