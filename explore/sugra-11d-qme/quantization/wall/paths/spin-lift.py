"""The f=7 extension of the spinor-kernel calculation."""

import importlib.util
import tempfile
from pathlib import Path

here = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("spin", here / "spin-rank.py")
spin = importlib.util.module_from_spec(spec)
spec.loader.exec_module(spin)
pairrank = spin.pairrank


def cases():
    profiles = {}
    for m in (7, 8):
        for h in range(20):
            for item in spin.distributions(m, h):
                if spin.retain(item, h, m - 7):
                    print("m h order profile", m, h, m - 7, *item)
                    profiles.setdefault((m, h), []).append(item)
    assert set(profiles) == {(7, 3), (7, 4), (7, 5), (8, 4)}
    return profiles[7, 4]


def five(folder):
    ss = pairrank.shifts(5)
    dims = {}
    for mu in sorted(spin.column((3, 3, 2, 2, 1), 3)):
        lam = tuple(8 - i for i in reversed(mu))
        dims[lam] = pairrank.size(lam, ss, 5)
    data = "".join(" ".join(map(str, (*k, d))) + "\n" for k, d in dims.items())
    (out,) = spin.run(folder, here / "spin-six-vector.cpp", [([], data)])
    print("C5 prime 1009 weight dimension columns rank")
    for t in out:
        v = tuple(map(int, t.split()))
        assert v[-1] == v[-3] == dims.pop(v[:5])
        print(t)
    assert not dims


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        spin.four(folder, cases())
        five(folder)
