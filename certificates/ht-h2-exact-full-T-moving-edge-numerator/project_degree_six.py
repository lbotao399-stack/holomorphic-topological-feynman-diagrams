"""Extract the complete degree-six support from the canonical full-T literal TSV."""
import hashlib,sys
from pathlib import Path
full=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(full).hexdigest()=='9b59041716ee799325247f7e348585701ac9048d8d49357ddce509d3879bab75'
header,*rows=full.decode('ascii').splitlines(keepends=True)
assert len(rows)==15842
out=[]
for line in rows:
 i,j,k,l,m,n,p,q,r,s,c=map(int,line.split())
 d=i+k+p+q
 assert d>=6
 if d==6:out.append(line)
assert len(out)==48
data=(header+''.join(out)).encode('ascii')
Path(sys.argv[2]).write_bytes(data)
print(hashlib.sha256(data).hexdigest())
