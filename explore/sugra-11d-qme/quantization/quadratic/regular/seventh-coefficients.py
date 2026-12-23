"""Combine proven leading ranks by signed length, separately on each side."""

from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent


def combine(name):
    runs = []
    for line in (HERE / (name + ".log")).read_text().splitlines():
        if line.startswith(("T=", "case ")):
            runs.append({})
        elif line.startswith("level "):
            level, dim, left, right, rem = map(int, line.split()[1:])
            assert dim == left + right + rem
            assert min(left, right, rem) >= 0
            # Streamed results are cumulative. Use the final profile per run.
            runs[-1][level] = dim, left, right
    profiles = defaultdict(list)
    for run in runs:
        for level, row in run.items():
            profiles[level].append(row)
    totals = [0, 0, 0]
    for level, rows in sorted(profiles.items()):
        (dim,) = {r[0] for r in rows}
        left = max(r[1] for r in rows)
        right = max(r[2] for r in rows)
        assert left + right == dim
        print(level, dim, left, right)
        for j, v in enumerate((dim, left, right)):
            totals[j] += v
    print("total", *totals)
    return runs, totals


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print("n=9, h=6: signed length, dimension, incoming, outgoing")
    cases, total = combine("seventh-nine")
    assert len(cases) == 3 and total == [4818836, 3331352, 1487484]
    assert cases[0][5] == (291829, 166028, 125800)
    assert cases[0][6] == (41170, 22518, 18650)
    assert cases[2][5][-1] == 125801 and cases[2][6][-1] == 18652
    print("n=11, h=8: signed length, dimension, incoming, outgoing")
    cases, total = combine("seventh-eleven")
    assert len(cases) == 7 and total == [3556401, 3001739, 554662]
    print("n=7, h=8: signed length, dimension, incoming, outgoing")
    cases, total = combine("seventh-seven")
    assert len(cases) == 4 and total == [7216319, 3042824, 4173495]
    forward, back, fifth, last = cases
    assert set(forward) == set(range(-1, 5)) and set(back) == set(range(-7, 1))
    assert set(fifth) == {5} and set(last) == {6, 7}
    assert forward[0] == (815671, 380165, 435307)
    assert back[0] == (815671, 380364, 434771)
    assert forward[-1] == (576879, 317111, 259282)
    assert back[-1] == (576879, 317597, 259259)
    assert forward[1][-1] == 635906 and forward[2][-1] == 969116
