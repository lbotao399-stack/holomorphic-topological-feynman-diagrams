from fractions import Fraction as F
from runpy import run_path
from pathlib import Path
X=F(1773,1000)*F(45,112)*F(22,7)
assert F(1773,1000)**2>F(22,7)
def per_mode(k):
    b=k-F(1,2)
    return F(9,32)*F(8,15)*X/120*(k+1)**5*(F(40,(2*k+1)*(2*k+3))/b**6+F(60,2*k+1)/b**7)
def cap(N,M=256):
    return sum(per_mode(k) for k in range(N,M))+X/40*(F(M+1)/(M-F(1,2)))**5/(M-1)**2
for N,b in [(7,'.002899'),(8,'.001960'),(12,'.000658'),(32,'.0000662')]:
    c=cap(N);assert c<F(b)
    print(N,float(c))
old=run_path(str(Path(__file__).resolve().parent/'ht_mixed_K5_EA_prefix_mode1_owner_sharpen_20261222.py'))
L=old['s']['L']-cap(7); U=old['U']+cap(7)
assert L>F('-.276763') and U<F('.069176')
print('global actual regular interval in',float(L),float(U))
