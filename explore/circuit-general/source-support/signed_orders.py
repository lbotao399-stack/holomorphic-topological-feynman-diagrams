"""Ordered level-two Euler bounds for nonplanar six-loop graphs."""

import json
from collections import Counter
from pathlib import Path

from orders import ORDERS, certificate, check

SIGNED = {
    4: (3, 9, 10, 2, 0, 1, 5, 7, 6, 4, 8),
    14: (2, 9, 10, 3, 11, 0, 1, 5, 7, 6, 4, 8),
    15: (2, 7, 9, 1, 0, 6, 3, 11, 4, 10, 5, 8),
    32: (1, 4, 7, 0, 2, 9, 3, 11, 10, 6, 8, 5, 12),
    42: (1, 4, 7, 0, 2, 5, 3, 6, 9, 8, 10, 11, 12),
}


def run():
    changing = json.loads(Path(__file__).with_name("changing.json").read_bytes())["rows"]
    for i, order in SIGNED.items():
        check(i not in ORDERS and not changing[i]["weight"], "New graph")
        a = certificate(i, order, signed=True)
        doubles = []
        for j, step in enumerate(a["steps"]):
            groups = Counter(s for s, sign, n in step["scales"])
            doubles.extend((j, s) for s, size in groups.items() if size == 2)
        a["mixed"] = doubles
        yield a


if __name__ == "__main__":
    print(json.dumps(list(run()), indent=1, sort_keys=True))
