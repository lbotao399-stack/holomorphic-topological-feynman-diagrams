"""The direct square for graph 182 through the two-path terminal."""

from argparse import ArgumentParser
from pathlib import Path
import json

import z5_end as end
import z5_one_unit as unit
from path_few import select
from matrix_product import prepare


def main(root, worker):
    end.select = select
    unit.sq.select = select
    folder = root / "htfsq182"
    folder.mkdir(exist_ok=True, parents=True)
    if worker == "scalar":
        unit.direct(182, folder)
    elif worker == "angular":
        prepare(folder, "00")
        end.integrate(folder, "00")
    else:
        print(json.dumps(unit.receipt(182, folder), indent=1))


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("--archive", type=Path, required=True)
    p.add_argument("--worker", choices=("scalar", "angular"))
    a = p.parse_args()
    main(a.archive, a.worker)
