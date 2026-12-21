from fractions import Fraction as F
from math import factorial
from pathlib import Path
import runpy
src=runpy.run_path(str(Path(__file__).resolve().parent/'ht_mixed_K5_directional_rational_gram_20261222.py'))
add,mul,scl,S,I=(src[k] for k in ('add','mul','scl','S','I'))
U={(1,0,0):F(1),(0,1,0):F(1),(0,0,1):F(1)}
def controls(col,v):
    p=add(*(scl(s,row[col]*v) for s,row in zip(S,I)))
    out={}
    for k,v in p.items():
        term={k:v}
        for _ in range(3-sum(k)):term=mul(term,U)
        out=add(out,term)
    return {k:v*F(factorial(k[0])*factorial(k[1])*factorial(k[2]),6)
            for k,v in out.items()}
X=controls(0,-F(11,48*31))
Y=controls(2,F(203,7150*127))
o=(0,0,3)
assert X[o]==F(3434779205,474253376) and Y[o]==F(45998379,63911480)
assert set(X)==set(Y)
assert all(X[k]<=X[o] and X[k]+Y[k]<=X[o]+Y[o] for k in X)
M=lambda R:X[o]/R**5+Y[o]/R**7
assert M(F('1.4987'))>1>M(F('1.4988'))
assert M(F(3,2))<F(249,250)
assert M(F(2))<F(29,125)
print('exact maximal cubic; critical R in (1.4987,1.4988); R=3/2 and R=2 certified')
