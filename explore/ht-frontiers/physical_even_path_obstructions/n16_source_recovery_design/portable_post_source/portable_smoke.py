"""Synthetic/translation-only: no numerical evaluator or R4 post is invoked."""
import ast,hashlib,re,subprocess,sys,tempfile
from pathlib import Path
from stage_directed import transform,BASELINE_PATTERN,REPLACEMENT

here=Path(__file__).resolve().parent
source=Path(sys.argv[1]).read_bytes()
new=transform(source)
items=list(re.finditer(BASELINE_PATTERN,source.decode()))
assert len(items)==1
a,b=items[0].span()
text=source.decode()
assert new.decode()==text[:a]+REPLACEMENT+text[b:]
ast.parse(new)
for f in here.glob('*.py'):ast.parse(f.read_bytes())
try:transform(source+b'\n')
except ValueError:pass
else:raise AssertionError('changed predecessor accepted')
subprocess.run(['bash','-n',str(here/'prepare_post4.sh')],check=True)
with tempfile.TemporaryDirectory() as d:
    dst=Path(d)/'different/place/evaluator.py'
    dst.parent.mkdir(parents=True)
    subprocess.run([sys.executable,str(here/'stage_directed.py'),sys.argv[1],str(dst)],check=True)
    assert dst.read_bytes()==new
    assert d.encode() not in new
print('Portable source translation PASS; exact predecessor pin, one baseline-only replacement, deterministic staging')
print(hashlib.sha256(new).hexdigest())
