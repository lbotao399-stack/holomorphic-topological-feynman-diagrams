"""The one-tail complexes with five transverse arguments."""

from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
tr = run_path(str(here / "transfer.py"))
base = tr["base"]
old = tr["old"]
check = tr["check"]


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    for w in range(39):
        for q in range(7):
            base["hom"](q, w)
        base["solve"].cache_clear()
        base["hom"].cache_clear()
    print("Positive Witt bracket through weight 38 and degrees zero to six")
    prefix = old["pair"]["operations"]()
    with TemporaryDirectory() as td:
        path = Path(td)
        print(
            "n singletons tails d pair-degree q D dim in out insertion-gain kernel-upper"
        )
        for n, v in (
            [(2, 0), (3, 0), (4, 0)]
            + [(2, v) for v in range(2, 20, 2)]
            + [(3, v) for v in range(2, 36, 2)]
        ):
            k = 5 - n - 2 * int(bool(v))
            for d in range((n - 1) * (n - 2) // 2 + 1):
                if (
                    n == 3
                    and v
                    and not old["prior"]["chars"]["forms"](38 - v - 3 - 2 * d)
                ):
                    continue
                if n == 2 and not v:
                    r, g = check(n, k - 1, 1, d, v, path, prefix, 1, True)
                    r2, g2 = check(n, k, 1, d, v, path, prefix, 0)
                    assert r2 == g == 1
                elif n == 3 and not v or n == 2:
                    r, g = check(n, k - 1, 1, d, v, path, prefix, crosscheck=v <= 2)
                    r2, g2 = check(n, k, 1, d, v, path, prefix, crosscheck=v <= 2)
                    assert r2 - g2 == g
                else:
                    r, g = check(n, k, 1, d, v, path, prefix, crosscheck=v <= 2)
                    assert r == g


if __name__ == "__main__":
    main()
