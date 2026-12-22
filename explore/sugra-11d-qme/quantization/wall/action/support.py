"""Multiplicity of the letter action on the scalar transport support."""

from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path[:0] = [str(here.parent / "kernel"), str(here.parent)]
from characters import char, schur_lie  # noqa: E402
from transport import keep  # noqa: E402

required = {}
for q, slot in [(19, (6, 6)), (20, (6, 6)), (20, (10, 4))]:
    source = char(
        lambda p, slot=slot: schur_lie(slot, p[1:]) if p[0] == 1 else 0, q
    )
    on_support = {k: m for k, m in source.items() if keep(k)}
    print(q, slot, len(on_support), sum(on_support.values()))
    for k, m in on_support.items():
        name = "".join("0123456789abcdefghijk"[i] for i in k)
        required[q, *slot, name] = m
for line in (here / "support.txt").read_text().splitlines():
    q, a, b, name, total, rank, *fixed = line.split()
    assert required.pop((int(q), int(a), int(b), name)) == int(total) == int(rank)
    assert len(fixed) == int(rank)
assert not required
