"""Complete five-shape result on the second transverse test, with control."""

from fractions import Fraction
import json
from subprocess import check_output
import sys


# Shape, inverse raw scalar coefficient after dividing by pi, symmetry.
SHAPES = (("166", 158400, 4), ("256", 285120, 2), ("346", 332640, 2),
          ("355", 798336, 4), ("445", 997920, 4))


def run(exe):
    rows = []
    totals = []
    for y, planar in [(3, 2880), (4, 14160)]:
        total = Fraction()
        for shape, raw, symmetry in SHAPES:
            result = check_output([exe, shape, str(y)], text=True).split()
            g, t, possible, live, controls, passed, value = result
            assert g == shape and int(t) == y
            ratio = Fraction(value)/(raw*symmetry)
            if y == 4:
                old = next(r for r in rows if r["shape"] == shape)
                assert ratio*2880 == Fraction(old["weighted"])*planar
            total += ratio
            rows.append(dict(shape=shape, y=y, planar=planar,
                             nonzero_planar_minor=int(possible),
                             nonzero_transfer=int(live),
                             raw_control_words=90*int(controls),
                             nonzero_control_sums=int(passed),
                             numerator_mean=value, scalar_denominator=raw,
                             symmetry=symmetry, weighted=str(ratio)))
        assert total == Fraction(323, 333590400)*planar*72
        totals.append(dict(y=y, weighted=str(total), heat=str(-total/4096)))
    return dict(rows=rows, totals=totals, heat_coefficient=str(-Fraction(323, 333590400*4096)))


if __name__ == "__main__":
    print(json.dumps(run(sys.argv[1]), indent=2))
