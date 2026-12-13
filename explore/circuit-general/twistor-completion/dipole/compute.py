"""Exact physical source deformations of twistor graph 435, outside the census."""
import argparse
import gzip
import json
from pathlib import Path
import sys
from tempfile import gettempdir

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import complete
from geometric_interpolation import reconstruct
from joint_denominator import coefficient_certificate
from mixed_orbit_cubature import MixedOrbitSampler


def inputs():
    return next((graph, sources) for family, index, graph, sources in complete.input_cases()
                if (family, index) == ("twistor", 435))


def reduced(graph, sources, shift):
    data = [list(row) for row in sources]
    data[5][0] += shift
    data[6][0] -= shift
    return complete.SeriesReduction(graph, data)


def paths(shift):
    path = (HERE / f"shift_{shift}.json" if shift else
            HERE.parent / "cases/case_435.json")
    return path, path.with_suffix(".txt.gz")


def run(shift, graph, sources, write, threads):
    reduction = reduced(graph, sources, shift)
    path, packed = paths(shift)
    if write and shift:
        complete.VectorSampler = MixedOrbitSampler
        certificate = coefficient_certificate(reduction)
        integers, primes = reconstruct(reduction, certificate, threads=threads,
                                       checkpoint=Path(gettempdir()) / "htf-435-pencil")
    else:
        row = json.loads(path.read_text())
        certificate, primes = row["height_certificate"], row["primes"]
        integers = list(map(int, gzip.decompress(packed.read_bytes()).splitlines()))
    record = complete.inspect(435, reduction, integers, primes, certificate=certificate)
    if write and shift:
        packed.write_bytes(gzip.compress(complete.encode(integers), mtime=0))
        path.write_text(json.dumps(record, indent=2) + "\n")
    elif record != json.loads(path.read_text()):
        raise ArithmeticError(f"Original inspection disagrees at shift {shift}")
    print(shift, record["channels"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("shifts", type=int, nargs="*")
    args = parser.parse_args()
    graph, sources = inputs()
    for shift in args.shifts or [0, 1, -1, 2, -2, 3, -3]:
        run(shift, graph, sources, args.write, args.threads)
