"""First-transfer evaluation on V7_0 and V7_2 with one or no direct edge."""

from argparse import ArgumentParser
from pathlib import Path
import json, sys, resource
import z5_end as end
import z5_squares as sq
from z5_blocked import blocked
from z5_first import HERE, TARGETS, SKEL


class Terms:
    """One coefficient at a time in the integer minor."""

    def __init__(self, p):
        self.p = p

    def __len__(self):
        return len(self.p)

    def terms(self):
        for j in range(len(self)):
            yield self.p.monomial(j), self.p.coefficient(j)


class IntegerEngine(end.SparseEngine):
    """Avoid a second copy of the full numerator on graph 181."""

    def __init__(self, row, *, tree):
        from bulk3_periods import Graph, tree_flow, current_minor
        from fractions import Fraction
        from types import SimpleNamespace
        from math import lcm

        self.G = Graph(row["nv"], row["edges"])
        assert self.G.loops == 5 and self.G.ne == 16 and row["S0"] == [8, 9, 10, 11]
        self.sources = [
            [Fraction((i == j + 8) - (i == 11)) for j in range(3)]
            for i in range(self.G.nv)
        ]
        self.tree = tuple(tree)
        self.C = self.G.cycle_matrix(self.tree)
        self.flow = tree_flow(self.G, self.sources, self.tree)
        self.max_terms = 3000000
        self._chains = None
        self._chain_data()
        obj = SimpleNamespace(n=5, N=16, C=self.C)
        p = current_minor.numerator(
            obj,
            self.sources,
            [[int(y) for y in a] for a in self.flow],
            determinant=self._determinant,
        )
        for test in select(row["index"])[0]["density_checks"]:
            args = list(map(Fraction, test["resistances"]))
            h = lcm(*(t.denominator for t in args))
            assert (
                int(p(*(int(t * h) for t in args)))
                == Fraction(test["complete_numerator"]) * h**24
            )
        self._bare = Terms(p)


def select(index):
    (ref,) = (
        r
        for r in json.loads((HERE / "path_bare.json").read_bytes())["rows"]
        if r["index"] == index
    )
    route = ref["route"].copy()
    target = route["core"]
    assert (target, route["centers"]) in (("V7_2", [5]), ("V7_2", [2]), ("V7_0", [0]))
    route["edges"] = tuple(map(tuple, route["edges"]))
    TARGETS.setdefault(target, (target, False, SKEL[target]))
    return ref, route


def main(index, folder, job):
    end.select = select
    if index == 181:
        end.SparseEngine = IntegerEngine
    sq.star = blocked
    assert end.ROWS[index]["edges"][15] == (
        {181: [7, 11], 152: [8, 9], 169: [9, 10]}.get(index, [10, 11])
    )
    folder.mkdir(exist_ok=True, parents=True)
    if job == "batch":
        if index in (81, 152, 169, 196):
            import paired_basis

            paired_basis.r.sum_products = paired_basis.total
        for k in end.preparation(index)[2]:
            if (folder / f"{k}.done.json").exists():
                continue
            from matrix_product import prepare

            prepare(folder, k)
            end.integrate(folder, k)
            if resource.getrusage(resource.RUSAGE_SELF).ru_maxrss > 285000:
                sys.exit(76)
        print(json.dumps(end.collect(index, folder), indent=1))
    elif job == "check":
        print(json.dumps(end.collect(index, folder), indent=1))
    elif job == "scalar":
        end.generate(index, folder, end.preparation(index)[2])
    else:
        from subprocess import run

        run(
            [
                sys.executable,
                "-B",
                __file__,
                str(index),
                "--archive",
                str(folder),
                "--worker",
                "scalar",
            ],
            check=True,
        )
        while True:
            process = run(
                [
                    sys.executable,
                    "-B",
                    __file__,
                    str(index),
                    "--archive",
                    str(folder),
                    "--worker",
                    "batch",
                ]
            )
            if process.returncode != 76:
                process.check_returncode()
                break


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("index", type=int, choices=(81, 152, 169, 171, 181, 182, 187, 196))
    p.add_argument("--archive", type=Path, required=True)
    p.add_argument("--worker", choices=("scalar", "batch", "check"))
    args = p.parse_args()
    main(args.index, args.archive, args.worker)
