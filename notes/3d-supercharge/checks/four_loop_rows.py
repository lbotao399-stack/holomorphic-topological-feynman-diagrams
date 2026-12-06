"""Two independent rational Ward rows from one ordered five-letter input."""
from pathlib import Path
from fractions import Fraction
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "explore/physics/3dN2-supercharge"))
from fanengine import ShapeEngine, fan_kval, tad_kval
from ht3d import Engine, load_kernels, mono, pstr, psum
from theories import gl_theory


def main():
    theory = gl_theory(2, 1, 0)
    engine = Engine(theory, load_kernels(4))
    fan = ShapeEngine(theory, 4, "fan", fan_kval(4, Fraction(1,180)))
    tad = ShapeEngine(theory, 4, "tad", tad_kval(4, Fraction(1)))
    source = mono(theory.A, ("B",0,0), ("B",1,0), ("B",3,0), ("B",3,0), ("c",3,0))
    classical = engine.Q0(source)
    terms = (engine.Q2(engine.Q2(source)), psum(engine.Q0(fan(source)), fan(classical)),
             psum(engine.Q0(tad(source)), tad(classical)))
    rows = []
    for word in sorted(set().union(*terms)):
        values = tuple(p.get(word, 0) for p in terms)
        square, first, second = values
        assert square + first + Fraction(second,630) == 0
        if not rows or rows[0][1][1]*second != rows[0][1][2]*first:
            rows.append((word,values))
        if len(rows)==2:
            break
    assert len(rows)==2
    print("Input",pstr(source))
    for word,values in rows:
        print(pstr({word:1}),*(str(v) for v in values))
    print("Unique weights u=1, v=1/630")


if __name__ == "__main__":
    main()
