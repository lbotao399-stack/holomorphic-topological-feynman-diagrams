from pathlib import Path
import hashlib,struct,sys
import period_diagonal_modular_oneside_replay as one
import period_diagonal_modular_block_replay as two
p=Path(__file__).with_name('column15.bin').read_bytes()
assert hashlib.sha256(p).hexdigest()=='77d3c73da0e253ac36aed5c06d3f408dbdec33d40f4812013c9c1a0d015c7ac0'
P={tuple((w>>i)&1 for i in range(14,-1,-1)):c for w,c in struct.iter_unpack('<II',p)}
assert len(P)==4096
def proj(q):
 assert q==15
 return P
module={'one':one,'two':two}[sys.argv[1]]
module.projection=proj
lo,hi=map(int,sys.argv[2:4])
v=module.evaluate_four(8,True,15,lo,hi)
print('OFFLINE',sys.argv[1],lo,hi,v,flush=True)
if len(sys.argv)>4:assert v==int(sys.argv[4])
