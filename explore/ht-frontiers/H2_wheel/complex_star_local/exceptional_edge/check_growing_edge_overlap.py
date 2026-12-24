import pickle,sys
from fractions import Fraction as F
rows=pickle.load(open(sys.argv[1],'rb')); assert len(rows)==15842
assert min(k[0]+k[2]+k[6] for k in rows)==5
assert min(k[0]+k[2]+k[6]+k[7] for k in rows)==6
lead=[k for k in rows if k[0]+k[2]+k[6]+k[7]==6]
assert len(lead)==48 and all(k[7]==0 for k in lead)
# Integrating X^(-3+j) v^(-p_j) from v=X^-alpha to infinity and then from X=0 to delta.
a=F(1,2); p=[F(11,2),F(7,2),F(5,2)]
powers=[j-2+a*(pj-1) for j,pj in enumerate(p)]
assert powers==[F(1,4),F(1,4),F(3,4)]
assert a*(F(11,2)-1)>2 and F(4,9)*(F(11,2)-1)==2
# Taylor remainder X^3 times tail v^(-3/2), with radial density X^-3.
assert 1+a*F(1,2)==F(5,4)
print("PASS: exact negative-edge row minima, degree-six tail improvement, and growing-window rate")