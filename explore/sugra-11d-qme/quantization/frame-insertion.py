"""Six-slot tests for frame insertions of the fifth and sixth interactions."""

import importlib.util
import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

FOLDER = (
    Path(__file__).resolve().parents[1]
    / "curvature-coupling"
    / "third-order"
    / "uniqueness"
)


def test(t):
    spec = importlib.util.spec_from_file_location("six", FOLDER / "six.py")
    six = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(six)
    group = six.group
    encode = six.encode
    delta = (t - 3) // 2

    def signed(w):
        for perm, sign in group(w):
            yield perm, sign * six.sign(perm) ** delta

    def adjusted(w, points, scalar):
        det, _ = six.inverse([p for p, _ in points[:5]])
        assert det % six.P
        return encode(w, points, scalar * pow(det, delta, six.P) % six.P)

    six.group = signed
    six.encode = adjusted
    for w in (1, 3, 5):
        data = six.run(w)
        print("T", t, "exponent", (t + 2 + w) // 2, "prime", six.P, data)
        assert data["dimension"] == data["rank"]


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    with TemporaryDirectory() as tmp:
        binary = Path(tmp) / "six"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++17",
                "-O3",
                "-ftrapv",
                str(FOLDER / "six.cpp"),
                "-o",
                str(binary),
            ],
            check=True,
        )
        sys.argv = [str(FOLDER / "six.py"), str(binary)]
        for t in (7, 9, 13):
            test(t)
    for k in (5, 6, 7):
        m = 2 * k + 3 + int(k == 7)
        print(
            "order", k, "integrated lengths at 3 5 7 9", *(m - h for h in (3, 5, 7, 9))
        )
    assert 13 not in {9 - 11 + a for a in (0, 7, 9, 16)}


if __name__ == "__main__":
    main()
