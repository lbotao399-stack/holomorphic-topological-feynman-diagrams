"""Small full-spin pole certificates for the last possible spin-eleven arrows."""

import json
from level_eleven_all import check
from pure_three_rank import block
from pure_three_four_complete import degree_zero, polar


def main():
    source = list(polar(6, 5))
    target = list(polar(4, 7))
    assert len(source) == 68 and len(target) == 535
    results = {
        "source": check(block(source, 1), 23),
        "target": check(block(target, 0), 297),
        "two": check(block(source, 1, True) + block(target, 0), 321),
    }
    high = list(degree_zero(8, 3))
    assert len(high) == 5 and len(list(polar(8, 3))) == 3
    results["eight"] = check(block(high, 0), 3)
    assert all(not list(polar(a, 11-a)) for a in (9, 10, 11))
    return results


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
