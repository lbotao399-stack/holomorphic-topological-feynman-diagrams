"""Compare the endpoint ranks for a whole interval and signed-length transfer."""

import subprocess
import sys
from pathlib import Path


def run(executable, args):
    return subprocess.check_output([executable, *map(str, args)], text=True)


def profile(text):
    result = {}
    for line in text.splitlines():
        if line.startswith("level "):
            length, size, left, right, gap = map(int, line.split()[1:])
            assert size == left + right + gap and min(left, right, gap) >= 0
            if size:
                result[length] = (size, left, right, gap)
    return result


def main(flat, transport):
    for t, n, h in [(3, 5, 6), (5, 5, 2), (3, 6, 5), (5, 3, 4)]:
        interval = [t, n, h, -12, 12]
        data = [1, 40, 0, 64]
        tail = [1000000, 0, 1, 1, 0, 20, 256, 1]
        expected = profile(run(flat, interval + data + [0] + tail))
        for mode in [1, 2]:
            assert profile(run(flat, interval + data + [mode] + tail)) == expected
        for side, column in [(1, 1), (-1, 2)]:
            args = interval + [64, 1000000]
            raw = run(transport, args + [5, side, 256])
            assert raw == run(transport, args + [17, side, 256])
            actual = profile(raw)
            assert set(actual) == set(expected)
            for length, row in actual.items():
                assert row[0] == expected[length][0]
                assert row[column] == expected[length][column]
        print(t, n, h, len(expected), sum(row[0] for row in expected.values()))


if __name__ == "__main__":
    main(*(str(Path(name).resolve()) for name in sys.argv[1:]))
