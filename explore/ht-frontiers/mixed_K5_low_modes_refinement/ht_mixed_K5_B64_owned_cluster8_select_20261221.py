"""Durable exact-support B64 parent/child code extraction, no dense launch."""
from pathlib import Path
from hashlib import sha256
from sys import argv
P=Path(__file__).resolve().parent
a=(P/'ht_mixed_K5_mode_zero_B68_rowstream_20261221.cjs').read_bytes()
assert sha256(a).hexdigest()=='10b918dd4760d2f44fe43483e7480a55aec3d46638d38f2f5e2ce0b59d04fa65'
s=a.decode()
edits=[
('function site(B0,J0,p,q,nm,refine) {','function site(B0,J0,p,q,nm,refine,siteIndex) {'),
('  let sum=Array(10*nm).fill(Z);','  const [i0,j0]=[[30,39],[26,17],[52,28]][siteIndex];\n  const stride=B0/64;\n  if(a<i0*stride||a>=(i0+8)*stride||b<j0*stride||b>=(j0+8)*stride)continue;\n  let sum=Array(10*nm).fill(Z);'),
('site(B0,J0,p,q,NM,a===siteRef?refine:0)','site(B0,J0,p,q,NM,a===siteRef?refine:0,a)'),
('      row[ib]=g;','      row[ib]=g;\n      console.error("entry",fi,ia,ib,g.toPrecision(17));'),
('if(refine<0||B0*B0+3*refine>4700', 'if(refine!==0'),
('NM!==1||B0>68||B0*J0>816','NM!==1||!(B0===64||B0===128)||B0*J0!==768'),
]
for u,v in edits:
 assert s.count(u)==1,u
 s=s.replace(u,v)
Path(argv[1]).write_text(s)
