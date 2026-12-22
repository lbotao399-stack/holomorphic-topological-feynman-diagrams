"""The eight-current projection. See spin-eight.md."""

import importlib.util
import tempfile
from pathlib import Path

here = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("spin", here / "spin-rank.py")
spin = importlib.util.module_from_spec(spec)
spec.loader.exec_module(spin)
pairrank = spin.pairrank


def kernel():
    frozen = {}
    for m in range(9):
        for h in range(6, 20):
            distributions = list(spin.distributions(m, h))
            for order in range((m + 1) % 2, 9 + h, 2):
                if m - order > 5:
                    continue
                for item in distributions:
                    if spin.retain(item, h, order):
                        frozen.setdefault((m, h, item), []).append(order)
    only = (6, 6, ((0, 0), (5, 5, 0), ((3, 1, 1),), 0))
    assert frozen == {only: list(range(1, 12, 2))}
    print("K m h profile orders", *only, *frozen[only])


def symbols(total, high):
    for h in range(total - 1):
        q = total - h - 2
        for x in range(6 if high else 1):
            for b in range(11):
                for c in range(2):
                    m = x + b + c
                    for r in range(q // 4 + 1):
                        left = q - x - 3 * b - 5 * c - 4 * r
                        if left < 0 or left % 2:
                            continue
                        s = left // 2
                        for order in range(max(m - 6, 0) if high else 1):
                            if not (m - order) % 2 or 2 * (s + r) + m + order < 11:
                                continue
                            strips = s + r + h + bool(order)
                            width = bool(x) + b + c + s + r + h
                            if strips < 5 and width < 8 + h:
                                continue
                            yield h, m, order, x, b, c, s, r


def candidates():
    # det(E) times exterior square of the three-letter paths, then two hooks.
    for u in range(22):
        for v in range(u, 22 - u):
            for mu in pairrank.hook((3, 3, 2, 2, 1), u):
                if len(mu) > 5:
                    continue
                for nu in pairrank.hook(mu, v):
                    if len(nu) > 5:
                        continue
                    lam = tuple(8 - i for i in reversed(nu))
                    if lam[-1] > 0 or -sum(min(i, 0) for i in lam) > 4 or sum(lam) < 4:
                        continue
                    yield lam


def four(path):
    tasks = {}
    ss = pairrank.shifts(4)
    for lam in sorted(set(candidates())):
        d = pairrank.size(lam, ss, 4)
        if not d:
            continue
        pos = tuple(i for i in lam if i > 0)
        neg = tuple(-i for i in reversed(lam) if i < 0)
        assert len(neg) <= 2 and len(pos) <= 4 and pos[0] >= 4
        k = pos + (0,) * (4 - len(pos)) + neg + (0,) * (2 - len(neg))
        assert k not in tasks
        tasks[k] = d
    data = "".join(" ".join(map(str, k + (d,))) + "\n" for k, d in tasks.items())
    src = (spin.wall / "pairrank.cpp").read_text()
    marker = "mode <= (e2 > 0)"
    assert src.count(marker) == 1
    tmp = path / "four.cpp"
    tmp.write_text(src.replace(marker, "mode <= (e2 > 0 || (N == 4 && e1 > 0))"))
    (lines,) = spin.run(path, tmp, [([], data)])
    total = incoming = outgoing = 0
    for line in lines:
        row = tuple(map(int, line.split()))
        d, a, b, gap = row[6:]
        assert tasks.pop(row[:6]) == d == a + b and not gap
        total += d
        incoming += a
        outgoing += b
    assert not tasks
    print(
        "C4 prime 127 sectors dimension rank3 rank4",
        len(lines),
        total,
        incoming,
        outgoing,
    )


if __name__ == "__main__":
    kernel()
    for total, high in [(21, True), (20, False)]:
        print("total", total, "high f" if high else "no singles")
        print("h m order singles triples quintuples two-forms four-forms")
        for t in sorted(symbols(total, high)):
            print(*t)
    with tempfile.TemporaryDirectory() as tmp:
        four(Path(tmp))
