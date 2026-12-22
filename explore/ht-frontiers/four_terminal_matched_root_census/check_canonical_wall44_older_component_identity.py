"""Verify the common ordinary source and the entire certified wall-44 inclusion.

Arguments: old_public_replay.py scaled_u.json canonical_seed_table.json
First input is the immutable public older verifier, normalized to one terminal LF.
The second/third supplied inputs are authenticated by hash; no rows are emitted.
"""
import ast, hashlib, json, sys
from pathlib import Path
from fractions import Fraction as F
import sympy as sp

def SHA(a): return hashlib.sha256(a).hexdigest()

src = Path(sys.argv[1]).read_bytes().rstrip() + b'\n'
assert SHA(src) == '40fc7b105ba2306ad087deb488bda3282da321d3b660e1a0e6e3a7f9e434f310'
old = ast.parse(src.decode())
front = next(i for i,x in enumerate(old.body) if isinstance(x,ast.FunctionDef) and x.name=='transf')
scope = {}
exec(compile(ast.Module(body=old.body[:front],type_ignores=[]),'<pinned source algebra only>','exec'),scope)
raw = Path(sys.argv[2]).read_bytes()
assert SHA(raw)=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
new = json.loads(raw)
assert len(new)==len(scope['U'])==4
for j,(o,v) in enumerate(zip(scope['U'],new)):
    d = {tuple(p):sp.Rational(n,q) for p,n,q in v}
    assert len(d)==len(v) and dict(o.terms())==d
print('PASS exact equality of the four ordinary signed physical numerator polynomials')

table=Path(sys.argv[3]).read_bytes()
assert SHA(table)=='5029e3f26370fcc6d3497d0150bcf67269753cea8fdb3acc1dde1eaa499bf33f'
rows=json.loads(table)
assert len(rows)==175
eta,z,x=map(F,rows[44])
assert eta==F(5868419,26100000)
def C(x):
    a=F(x); return a,a
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
    p=[x*y for x in a for y in b]
    return min(p),max(p)
def poly(a,K):
    out=C(0)
    for v in a[::-1]:out=add(mul(out,K),C(v))
    return out
def center(zlo,zhi,A,K):
    s=add(C((F(zlo)+F(zhi))/2),mul(C((F(zhi)-F(zlo))/2),K))
    return add(s,mul(sub(C(1),mul(K,K)),poly(A,K)))

a,b=F('.9935'),F('.99615')
ka,kb=a/(1+a),b/(1+b)
zr,xr=F('.00000003'),F('.000015')
ZZ=(z-zr,z+zr)
KK=sub(C(F(1,2)),mul(C(eta/2),sub(C(1),ZZ)))
K=mul(C(1/(kb-ka)),sub(mul(C(2),KK),C(ka+kb)))
assert -1<K[0]<=K[1]<1
Z=center('.985510','.99105',['-.00004775','-.000002044','.000000144','-.000000013','.000001867'],K)
X=center('-22.1413','-30.4471',['.97795','.23720','.05844','.01535','.00359'],K)
assert max(map(abs,sub(ZZ,Z)))<F(1,10**6)<F('.000004')
assert max(map(abs,sub((x-xr,x+xr),X)))<F(1,10**4)<F('.025')
print('PASS exact whole-box inclusion in the older moving fold fence, at its corresponding physical t')
