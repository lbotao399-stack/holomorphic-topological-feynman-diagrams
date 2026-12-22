"""Seven-current projection. See spin-seven.md."""

import importlib.util
from pathlib import Path

path = Path(__file__).resolve().with_name("spin-eight.py")
spec = importlib.util.spec_from_file_location("eight", path)
eight = importlib.util.module_from_spec(spec)
spec.loader.exec_module(eight)


def pure():
    for h in range(0, 21, 2):
        for r in range(1, 6):
            s = (20 - h - 4 * r) // 2
            if s < 0 or h == 0 or (h, s, r) == (2, 7, 1):
                continue
            same = s + r + 1 if r == 1 else 0
            different = s + r - 1 if r <= 2 else 0
            if max(same, different) >= 7:
                yield h, s, r, same, different


def boundary():
    for h in range(19):
        for x in range(6):
            for b in range(11):
                for c in range(2):
                    m = x + b + c
                    for r in range(5):
                        rest = 18 - h - x - 3 * b - 5 * c - 4 * r
                        if rest < 0 or rest % 2:
                            continue
                        s = rest // 2
                        order = 9 - 2 * (s + r) - m
                        if order < 0 or m - order >= 7:
                            continue
                        # Seven nonempty traces in the scalar Clifford part.
                        if s + r + (m + 5) // 2 < 7:
                            continue
                        assert order == 0
                        if b + c + r:
                            continue
                        assert x in (1, 3, 5) and h == 9
                        yield h, x, s


if __name__ == "__main__":
    eight.kernel()
    print("Skew cut h s r upper bounds same different")
    print(*pure(), sep="\n")
    print("Spin L>=11 without four-forms h m l x b c s r")
    for row in sorted(eight.symbols(20, False)):
        if row[-1] == 0:
            print(*row)
    print("Spin L=9 after the saturated trace test h x s")
    print(*boundary(), sep="\n")
