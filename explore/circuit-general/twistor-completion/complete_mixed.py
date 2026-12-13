"""Continue original exact kernels with the optional 378-node cubature.

The archived case schema and every original mathematical inspection remain
unchanged. Only the separately verified rational cubature used to generate
modular interpolation samples is selected here. Existing case files are
never recomputed by this driver.
"""
from argparse import ArgumentParser
import json
from pathlib import Path
import re
import tempfile

import complete
from mixed_orbit_cubature import MixedOrbitSampler


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--family", choices=("W4", "W5", "all"), default="W5")
    parser.add_argument("--reverse", action="store_true")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--threads-file", type=Path)
    parser.add_argument("--stop-file", type=Path)
    parser.add_argument("--ascending-log", type=Path)
    parser.add_argument("--ascending-buffer", type=int, default=3)
    parser.add_argument("--checkpoint", type=Path,
                        default=Path(tempfile.gettempdir()) / "htk-twistor-mixed-orbit")
    args = parser.parse_args()
    if args.ascending_log is not None and not args.reverse:
        parser.error("A concurrent ascending run requires --reverse.")
    if args.ascending_buffer < 1:
        parser.error("The concurrent-run buffer must be positive.")
    rows, previous = complete.census()
    cases = {index: (graph, sources) for family, index, graph, sources in complete.input_cases()
             if family == "twistor"}
    selected = [index for index, row in enumerate(rows)
                if index not in previous and (args.family == "all" or row["core"] == args.family)]
    complete.VectorSampler = MixedOrbitSampler
    while True:
        if args.stop_file is not None and args.stop_file.exists():
            print("Stopped after the last complete, checked original case.", flush=True)
            return
        indices = [index for index in selected
                   if not (complete.HERE / "cases" / f"case_{index:03}.json").exists()]
        if args.ascending_log is not None:
            text = args.ascending_log.read_text()
            starts = re.findall(r"^Beginning ([0-9]+) " + args.family
                                + r"(?: mixed-orbit threads [1-8])?$", text, re.MULTILINE)
            if not starts:
                raise ArithmeticError("The concurrent run's exact current case is unavailable.")
            current = int(starts[-1])
            position = selected.index(current)
            lower = selected[min(position + args.ascending_buffer, len(selected) - 1)]
            indices = [index for index in indices if index > lower]
        if not indices:
            print("No remaining unclaimed original case in this driver's scope.", flush=True)
            return
        index = max(indices) if args.reverse else min(indices)
        threads = args.threads
        if args.threads_file is not None and args.threads_file.exists():
            value = json.loads(args.threads_file.read_text())
            threads = value["threads"]
        if isinstance(threads, bool) or not isinstance(threads, int) or not 1 <= threads <= 8:
            raise ValueError("The exact sampler needs between one and eight worker threads.")
        print("Beginning", index, rows[index]["core"], "mixed-orbit", "threads", threads, flush=True)
        complete.case(index, *cases[index], recompute=True, threads=threads,
                      checkpoint=args.checkpoint, total_degree_denominator=True)


if __name__ == "__main__":
    main()
