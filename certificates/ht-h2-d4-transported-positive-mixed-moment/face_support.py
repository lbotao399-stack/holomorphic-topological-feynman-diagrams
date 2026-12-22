from pathlib import Path
from hashlib import sha256

b = Path('rows.tsv').read_bytes()
assert sha256(b).hexdigest() == '9b59041716ee799325247f7e348585701ac9048d8d49357ddce509d3879bab75'
l = b.decode().splitlines()
assert l[0].split() == ['i','j','k','l','m','n','p','q','r','s','c']
rows = [tuple(map(int, line.split())) for line in l[1:]]
assert len(rows) == 15842 and all(len(a) == 11 and a[-1] for a in rows)
assert all(min(a[:-1]) >= 0 and max(a[8:10]) <= 4 for a in rows)
for start in (0, 3):
    p = 6 + start//3
    assert min(sum(a[start:start+3]) + 2*a[p] for a in rows) == 9
    assert all(min(sum(a[start:start+3])-a[start+j]+a[p] for a in rows) == 5 for j in range(3))
print('PASS exact support guards for both stars and all six axes')
