import sys,hashlib,json
from pathlib import Path
base=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(base).hexdigest()=='ab7d4ab54ad8e8484f6e29d47c852a8ad55f4c1c309ea7e92b9d8bb167c5d225'
exec(base.decode())
eta=s.symbols('eta')
assert s.factor(Z.subs({bs:1,t:1}))==0
p0=s.factor(Z.subs(x,0));p1=s.factor(s.diff(Z,x).subs(x,0))
assert s.factor(p0-32*bs**4*(bs-1)*(1-t)*(1+t)**2)==0
assert s.factor((s.diff(p1,bs)-2*eta*s.diff(p1,t)).subs({bs:1,t:1})-(32-192*eta))==0
assert s.factor(p1.subs({bs:1,t:1}))==0
q=(bs+1)*t/(bs*(1+t))
assert s.factor((s.diff(den,x)/den+s.diff((1-x)*L,x)/(2*(1-x)*L)).subs(x,0)+(7+5*q)/2)==0
z,k=s.symbols('z k')
raw=Path(sys.argv[2]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
P=sum(s.Rational(n,m)*z**j*k**l for ((i,j,l),n,m) in json.loads(raw)[3])
assert s.factor(P+8*(k-1)**2*(2*k-1)*(z-1)**3*((z+1)*k-1)**2)==0
print('PASS D0 regularized derivative jets and normalizer anchor')
