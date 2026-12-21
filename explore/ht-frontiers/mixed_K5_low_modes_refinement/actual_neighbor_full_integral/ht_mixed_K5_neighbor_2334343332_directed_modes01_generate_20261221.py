"""Exact neighboring site labels; same physical angular mode integrand and no analytic base."""
from pathlib import Path
from hashlib import sha256
import sys
P=Path(__file__).resolve().parent
base=P/'ht_mixed_K5_directed_spectral_lower_exact_beta_weighted_20261221.cjs'
b=base.read_bytes()
assert sha256(b).hexdigest()=='4bdfae984ec0fa76ae7ed6fdf49010c837535574c16890b957b468fbd294eda0'
s=b.decode()
changes={
 '[[3,1],[3,2],[1,4]]':'[[2,2],[3,2],[2,3]]',
 'const res=A(M(C(4),M(rt(pi),A(O,V(m(pi),C(6))))),M(C(256),M(M(pi,rt(pi)),C(total))));':'const res=M(C(256),M(M(pi,rt(pi)),C(total)));',
 'NM<1||B0>36||B0*J0>480||NM>4':'NM!==2||B0>28||B0*J0>320',
}
for a,c in changes.items():assert s.count(a)==1;s=s.replace(a,c)
Path(sys.argv[1]).write_text(s)
