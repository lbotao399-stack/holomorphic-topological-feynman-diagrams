"""Two-star first tensors with the direct edge at either end of the source list."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
import json, sys
from z5_end import collect, main, preparation
from z5_blocked import blocked
import z5_squares


def evaluate(index, folder, worker):
    if worker:
        z5_squares.star = blocked
        main(index, folder, worker)
        return
    _, _, slots = preparation(index)
    for key in ["scalar", *slots]:
        if key == "scalar" or not (folder / f"{key}.done.json").exists():
            run(
                [
                    sys.executable,
                    "-B",
                    __file__,
                    str(index),
                    "--archive",
                    str(folder),
                    "--worker",
                    str(key),
                ],
                check=True,
            )
    print(json.dumps(collect(index, folder), indent=1))


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("index", type=int, choices=(109, 130, 135, 146, 148, 151, 154))
    p.add_argument("--archive", type=Path, required=True)
    p.add_argument("--worker")
    a = p.parse_args()
    evaluate(a.index, a.archive, a.worker)
