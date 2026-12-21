"""Compare the block formulas with the existing ordered cyclic disk calculation."""

import sys
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, pairwise
from math import factorial
from pathlib import Path


def source_module():
    path = (
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).resolve().parents[4] / "type-i" / "descendant_disk.py"
    )
    spec = spec_from_file_location("disk", path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def block_coefficients(k, level):
    m = k + 2 * level
    answer = {}
    for divergence in range(1 + bool(k)):
        for subset in combinations(range(m), k - divergence):
            limits = (-1, *subset, m)
            gaps = [j - i - 1 for i, j in pairwise(limits)]
            odd = [i for i, gap in enumerate(gaps) if gap % 2]
            if len(odd) != divergence:
                continue
            if not divergence:
                answer[subset] = Fraction(factorial(level), factorial(m))
            else:
                (h,) = odd
                answer[(-1, *subset)] = Fraction(
                    (-1) ** h * ((gaps[h] + 1) // 2) * factorial(level),
                    factorial(m + 1),
                )
    return answer


def rank_one():
    # All of c, x=X(c), and L=lambda are odd. Move L out to the left.
    # Three odd factors inside the trace have positive cyclic sign.
    word = "cLx"
    open_coeff = 0
    for slot, letter in enumerate(word):
        for replacement in {"c": ["cc"], "x": ["xc", "cx"], "L": []}[letter]:
            varied = word[:slot] + replacement + word[slot + 1 :]
            sign = -((-1) ** (slot + varied.index("L")))
            assert varied.replace("L", "") in ("ccx", "cxc", "xcc")
            open_coeff += sign
    assert open_coeff == 1
    open_final = -Fraction(open_coeff, 2 * 3)
    # c phi cc, with Q phi = -L div X. The variation and the move to the left
    # each cross one c, and the scalar simplex times cyclic factor is 1/6.
    closed_final = Fraction((-1) ** 1 * (-1) * (-1) ** 1, 2 * 3)
    assert open_final == closed_final == -Fraction(1, 6)
    print("rank-one integrated open and free coefficients", open_final, closed_final)


def main():
    disk = source_module()
    count = 0
    for level in range(5):
        for k in range(6):
            table = block_coefficients(k, level)
            assert table == disk.operation(k, level)
            assert table == disk.cyclic_average(k, level)
            disk.verify(k, level)
            count += 1
    print(count, "ordered simplex tables, cyclic shifts and Hochschild equations PASS")
    rank_one()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
