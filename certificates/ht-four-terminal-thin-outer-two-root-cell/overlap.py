from pathlib import Path
from fractions import Fraction as F
import hashlib
root=Path(__file__).with_name('source-parent')
src=root/'source.py'
assert hashlib.sha256(src.read_bytes()).hexdigest()=='91fa883562a6a1dd048c817000690198af2031cbcd7e8f6625856b94d5dd4e72'
s=src.read_text()
assert 'F(49,100),F(1,2)' in s and '(F(25,26),F(1))' in s
assert '*F(8,5)*F(2,91)' in s and 'assert corner>loss' in s
assert hashlib.sha256((root/'cold_replay.log').read_bytes()).hexdigest()=='406ddccd142991b48480219369c891d87d66f62d9257729b2abe433c925794d1'
L=(root/'cold_replay.log').read_text().splitlines()
assert L.count('scaled third-time moving positive witness passes')==1
assert any(line.startswith('positive moving witness slab 49/100 1/2 ') for line in L)
assert 'SOURCE_STAGE_OK' in L and L[-1].startswith('EXIT 0 TEE 0')
dl,dh=F(7,400),F(1,40)
tl,th=F(1,3),F(1,3)+F(1,3000)
zl,zh=1-dh,1-dl
ql,qh=(1+zl)*tl/(1+tl),(1+zh)*th/(1+th)
assert F(25,26)<=zl<=zh<=1
assert F(49,100)<=ql<=qh<=F(1,2)
assert th<F(3,8) and F(7,4)/dh==70>45
assert F(4,7)*F(1,26)==F(2,91) and F(4,7)*dh<F(2,91)
print('PASS exact moving-source containment with no new polynomial replay.')
