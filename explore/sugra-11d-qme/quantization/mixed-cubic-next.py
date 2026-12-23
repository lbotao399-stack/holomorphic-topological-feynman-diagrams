"""Additional three-slot exclusions at T=23,25."""

from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

slots = run_path(str(Path(__file__).resolve().with_name("mixed-cubic-slots.py")))
test, lower = slots["test"], slots["Lower"]


def main():
    for v in range(49, 59):
        c = 23 if v <= 53 else 24
        assert test(v, (v + c + 5) // 6, v // 3) == 0
    for v in range(64, 79):
        c = 62 if v <= 66 else (63 if v <= 71 else (69 if v <= 73 else 70))
        pivots, n = slots["symbol"]["pairs"](v, (v + c + 5) // 6)
        assert len(pivots) == n
    for w in (70, 75):
        assert test(w, w // 5 + 7, w - 64) == 0
    for w, d0, m in (
        (55, 10, 18),
        (60, 11, 20),
        (70, 19, 1),
        (75, 20, 4),
        (75, 22, 1),
        (80, 23, 1),
    ):
        want = int(d0 == w // 5 - 1)
        assert test(w, d0 + 2, m, lower(w, d0)) == want
        slots["bj"].cache_clear()


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        slots["build"](tmp)
        main()
