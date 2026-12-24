import sys,hashlib
from pathlib import Path
base=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(base).hexdigest()=='ab7d4ab54ad8e8484f6e29d47c852a8ad55f4c1c309ea7e92b9d8bb167c5d225'
exec(base.decode())
eta=s.symbols('eta')
assert s.factor(Z.subs({bs:1,t:1}))==0
V=(s.diff(Z,bs)-2*eta*s.diff(Z,t)).subs({bs:1,t:1})
assert s.factor(V-32*x*(6*eta-1)*(x-1)**5)==0
print('PASS full first homogeneous density-derivative jet')
