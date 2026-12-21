"""The two- and four-slot reverse tests and forward test with four spectator forms."""

import json
import sys
from pathlib import Path

root = (
    Path(sys.argv[1]).resolve()
    if len(sys.argv) > 1
    else Path(__file__).resolve().parents[2]
)
source = root / "third-order/constant-forms"
sys.path.insert(0, str(source))

import injection
import reverse


def main():
    if not __debug__:
        raise RuntimeError("enable exact assertions")
    f = injection.main()
    assert json.loads(json.dumps(f)) == json.loads(
        (source / "injection.json").read_text()
    )
    for row in f["systems"]:
        if row["slots"] in (2, 4):
            assert row["rank"] == row["columns"]
            print("forward slots", row["slots"], "rank", row["rank"])
    assert f["combined_rank"] == f["combined_columns"] == 73728
    print("forward six slots, three matching systems", f["combined_rank"])
    record = json.loads((source / "reverse.json").read_text())
    for m in (2, 4):
        response, a = reverse.kernel(m)
        if m == 4:
            a["paired_rank"] = reverse.four_test(response)
            assert a["paired_rank"] == 2 * len(response) == 4
        else:
            assert a["rank"] == a["columns"]
        assert a == record[str(m)]
        print(
            "reverse slots",
            m,
            "rank",
            a["rank"],
            "paired rank",
            a.get("paired_rank", 0),
        )
    assert [12 - w + 1 for w in (7, 9, 11)] == [6, 4, 2]
    assert [w + 1 for w in (3, 1)] == [4, 2]
    for j in (1, 3, 5):
        t = (7 - j) // 2
        assert 11 + 2 * t + j - 13 == 5
        print("marked heat at five forms, J count", j, "cubic form vertices", t)


if __name__ == "__main__":
    main()
