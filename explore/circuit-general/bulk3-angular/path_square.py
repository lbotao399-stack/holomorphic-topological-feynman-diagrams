"""The direct square for graphs 152, 182 and 196 through the two-path terminal."""

from argparse import ArgumentParser
from pathlib import Path
import json

import z5_end as end
import z5_one_unit as unit
from path_few import select
from matrix_product import prepare


def main(root, worker, index=182):
    end.select = select
    unit.sq.select = select
    folder = root / f"htfsq{index}"
    folder.mkdir(exist_ok=True, parents=True)
    if worker == "scalar":
        unit.direct(index, folder)
    elif worker == "angular":
        if index in (152, 196):
            import paired_basis

            paired_basis.r.sum_products = paired_basis.total
        slot = unit.jobs(index)[0]
        prepare(folder, slot)
        end.integrate(folder, slot)
    else:
        print(json.dumps(unit.receipt(index, folder), indent=1))


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("--index", type=int, choices=(152, 182, 196), default=182)
    p.add_argument("--archive", type=Path, required=True)
    p.add_argument("--worker", choices=("scalar", "angular"))
    a = p.parse_args()
    main(a.archive, a.worker, a.index)
