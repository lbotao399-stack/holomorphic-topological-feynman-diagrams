"""The (7,5,5) relation before and after antisymmetric substitution."""

from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "kernel"))
from characters import char, extra, schur_lie  # noqa: E402
from transport import keep  # noqa: E402

columns = (here / "columns.txt").read_text().splitlines()
basis = {}
for line in columns:
    q, shape, actions, descendants, *data = line.split()
    key = (int(q), tuple(map(int, shape)))
    assert key not in basis and len(data) == int(actions) + int(descendants)
    basis[key] = (int(actions), int(descendants))

for q in (17, 18, 19, 20):
    rel = char(lambda p: extra((7, 5, 5), p), q)
    if q == 20:
        assert not any(keep(k) for k in rel)
        print(q, len(rel), "relation shapes, none on scalar support")
        continue
    adj = char(lambda p: schur_lie((8, 4, 4), p[1:]) if p[0] == 1 else 0, q)
    print(q, len(rel), sum(adj[k] for k in rel), sum(rel.values()))
    if q == 17:
        assert rel == {(7, 5, 5): 1} and not adj[7, 5, 5]
        continue
    for k, m in rel.items():
        assert basis.pop((q, k)) == (adj[k], m)
assert not basis
