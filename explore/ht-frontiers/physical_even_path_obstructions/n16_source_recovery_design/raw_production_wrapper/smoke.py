import ast
from pathlib import Path
import tempfile
import run_grid4 as g
ast.parse(Path('run_grid4.py').read_text())
with tempfile.TemporaryDirectory() as path:
 out=Path(path); h=g.tileinfo(2,2,3,'fixture')
 st,cl,se,n,done=g.initialize(out,h)
 assert not n and not done
 def row(j):
  return dict(index=j,X=[str(j//3**i%3) for i in (3,2,1,0)],a='1',d='2',q=[['-1']*7]*3)
 with st.open('ab') as f:f.write(g.rowbytes(row(2))+b'{"interrupted')
 assert g.initialize(out,h)[3]==1
 with st.open('ab') as f:f.write(g.rowbytes(row(3)))
 # Model interruption after writing seal but before renaming the stage.
 sha=g.digest(st.read_bytes()); g.atomic(se,(sha+'\n').encode())
 assert g.initialize(out,h)[3]==2
 assert g.finish(st,cl,se,h)==sha and g.initialize(out,h)[3:]==(2,True)
 # A syntactically valid changed coefficient must fail closed.
 cl.write_bytes(cl.read_bytes().replace(b'"-1"',b'"-2"',1))
 try:g.initialize(out,h)
 except ValueError:pass
 else:raise AssertionError('mutation accepted')
print('PASS: miniature codec, torn append recovery, interrupted seal recovery and corruption rejection')
