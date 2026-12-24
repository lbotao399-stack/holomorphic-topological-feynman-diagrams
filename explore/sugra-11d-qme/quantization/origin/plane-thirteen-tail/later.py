"""Additional multiple-singleton ranks at two and three tails."""

from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
lib = run_path(str(here / "one.py"))
tr = lib["tr"]
old = lib["old"]
check = lib["check"]


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    prefix = old["pair"]["operations"]()
    with TemporaryDirectory() as td:
        path = Path(td)
        print(
            "n singletons tails d pair-degree q D dim in out insertion-gain kernel-upper"
        )
        for s in (2, 3):
            systems = [(3, 0), (4, 0)]
            if s == 3:
                systems += [(2, v) for v in range(2, 21, 2)]
            systems += [(3, v) for v in range(2, 38, 2)]
            for n, v in systems:
                k = 5 - n - 2 * int(bool(v))
                for d in range((n - 1) * (n - 2) // 2 + 1):
                    if (
                        n == 3
                        and v
                        and not old["prior"]["chars"]["forms"](37 + s - v - 3 - 2 * d)
                    ):
                        continue
                    if k:
                        r, g = check(
                            n, k - 1, s, d, v, path, prefix, crosscheck=v == 0 or v == 2
                        )
                        need = 0 if n == 2 or n == 3 and d == 1 else None
                        r2, g2 = check(
                            n,
                            k,
                            s,
                            d,
                            v,
                            path,
                            prefix,
                            need=need,
                            crosscheck=v == 0 or v == 2,
                        )
                        assert r2 - g2 == g
                    else:
                        r, g = check(n, k, s, d, v, path, prefix, crosscheck=v == 2)
                        assert r == g


if __name__ == "__main__":
    main()
