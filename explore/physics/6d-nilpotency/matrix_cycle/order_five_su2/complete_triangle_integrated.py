"""Replay the unchanged full physical functional with exact triangle transfer."""

from argparse import ArgumentParser
import json
from pathlib import Path

import calculate
from suffix_triangle_integrated import antisymmetric_integral

HERE = Path(__file__).resolve().parent


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, choices=(4, 5), default=5)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    calculate.antisymmetric_integral = antisymmetric_integral
    result = calculate.calculate(args.order)
    path = HERE / f"order{args.order}_triangle_integrated.json"
    if args.order == 4:
        assert result == json.loads((HERE / "order4.json").read_text())
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(path.read_text())


if __name__ == "__main__":
    main()
