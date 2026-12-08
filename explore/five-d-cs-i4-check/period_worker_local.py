"""In-process copy of code/htk/_bulk_period_worker.py (read-only lookup) with a switch:
FORCE_THREE_POINT=True replaces every prism/K33 table lookup by the direct three-point
position integral (odd_three_point.integrate), i.e. no archived table and no FORCER data."""
FORCE_THREE_POINT = False
PERIOD_CACHE = {}   # (edges, powers, q) -> exact period; values are pure functions of the key
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "explore/circuit-general/fiveloop"),
               str(ROOT / "explore/circuit-general/cores")]
import per5
import cores
import gutil
import halfq
import half_wheel
import odd_three_point
import prop
import laurent
import vac


class MissingPeriod(Exception):
    pass


old_five_table = per5.table
per5.table = lambda name, q, build=True, verbose=False: old_five_table(name, q, build=False, verbose=False)


class ThreePointPeriods:
    """On-demand scalar values in the legacy core lookup's label convention."""
    evaluations = 0

    def __init__(self, name, q):
        self.name = name
        self.q = q

    def __getitem__(self, powers):
        values = odd_three_point.integrate(self.name, powers, self.q)
        ThreePointPeriods.evaluations += 1
        return {(("sqrtpi", 4+4*i),): v for i, v in enumerate(values) if v}


original_wheel_cut = halfq.wheel_value


def half_wheel_value(spokes, rims, q):
    if (len(spokes) == 3 and Fraction(q).denominator == 2 and
            sum(Fraction(a).denominator == 2 for a in (*spokes, *rims)) == 1):
        values = odd_three_point.tetrahedron(spokes, rims, q)
        ThreePointPeriods.evaluations += 1
        return {(("sqrtpi", 2+4*i),): v for i, v in enumerate(values) if v}
    return original_wheel_cut(spokes, rims, q)


# Series/parallel reductions inside the historical scalar classifier use
# this callback. Keep the independent momentum reducer intact on disk.
halfq.wheel_value = half_wheel_value


@lru_cache(maxsize=None)
def read_core_table(name, q, verbose=False):
    if FORCE_THREE_POINT and name in cores.FAMILIES and Fraction(q).denominator == 2:
        return ThreePointPeriods(name, q)
    filename = name + "_q" + cores.qname(q) + ".json"
    choices = (ROOT / "explore/circuit-general/topological-completion/tables" / filename,
               ROOT / "explore/circuit-general/cores/tables" / filename)
    path = next((path for path in choices if path.is_file()), None)
    if path is None:
        if name in cores.FAMILIES and Fraction(q).denominator == 2:
            return ThreePointPeriods(name, q)
        raise MissingPeriod(filename)
    data = json.loads(path.read_text())
    return {tuple(a): {cores.dec(k, Fraction(q).denominator != 1): Fraction(v)
                      for k, v in value.items()} for a, value in data["values"]}


cores.table = read_core_table
original_reduce, original_bubble = prop.reduce_graph.__wrapped__, prop.G_value
parameter_caches = {}
last_parameter = None


def set_q(q):
    global last_parameter
    parameter = Fraction(q), laurent.ORDER
    if parameter != last_parameter:
        if last_parameter is not None and parameter[1] != last_parameter[1]:
            laurent.gamma_ratio.cache_clear()
        if parameter not in parameter_caches:
            parameter_caches[parameter] = (lru_cache(maxsize=20000)(original_reduce),
                                           lru_cache(maxsize=20000)(original_bubble))
        prop.Q = parameter[0]
        prop.reduce_graph, prop.G_value = parameter_caches[parameter]
        last_parameter = parameter


prop.set_q = set_q


def evaluate(request):
    edges = tuple(tuple(map(int, edge)) for edge in request["edges"])
    q = Fraction(request["q"])
    integer = q.denominator == 1
    before = ThreePointPeriods.evaluations
    if q.denominator == 2:
        degrees = Counter(v for edge in edges for v in edge)
        order = vac.wheel_form(edges, range(len(edges)), sorted(degrees), degrees)
        if order is not None and len(order[0]) % 2 == 0:
            value, orbits, groups = half_wheel.integrate_polynomial(order, request["coefficients"], q)
            return {"coefficients": {"sqrtpi^%d" % (2*k): str(v) for k, v in value.items()},
                    "stats": {"wheel_spokes": len(order[0]), "radial_histograms": groups,
                              "weighted_scalar_orbits": orbits,
                              "weighted_scalar_terms": len(request["coefficients"]),
                              "read_only_tables": True, "pole": str(q)}}
        # The four-loop primitive cores have fast tables at low poles.
        # Higher-loop three-terminal graphs have a direct star integral.
        loops = len(edges)-len(degrees)+1
        if loops > 4:
            order = odd_three_point.terminal_order(edges)
            if order is not None:
                values, orbits = odd_three_point.integrate_network(order, request["coefficients"], q)
                return {"coefficients": {"sqrtpi^%d" % (loops+4*i): str(v)
                                         for i, v in enumerate(values) if v},
                        "stats": {"weighted_scalar_orbits": orbits, "three_point_periods": orbits,
                                  "read_only_tables": True, "pole": str(q)}}
    # The inherited helper is explicitly for simple graphs: on parallel
    # edges it repeats the last edge index and is not a permutation.
    # Keeping every labelled scalar term is exact for multigraphs.
    simple = len({tuple(sorted(edge)) for edge in edges}) == len(edges)
    autos = gutil.edge_automorphisms(edges) if simple else (tuple(range(len(edges))),)
    coefficients = {}
    for powers, coefficient in request["coefficients"]:
        representative = gutil.orbit_rep(tuple(map(int, powers)), autos)
        coefficients[representative] = coefficients.get(representative, Fraction(0)) + Fraction(coefficient)
    value = {}
    periods = 0
    for alpha, coefficient in coefficients.items():
        if not coefficient:
            continue
        if not gutil.convergent(edges, list(alpha), q):
            raise ArithmeticError("a complete scalar orbit is not convergent")
        try:
            key = (edges, alpha, q)
            if key not in PERIOD_CACHE:
                PERIOD_CACHE[key] = per5.period(edges, alpha, int(q)) if integer else cores.period(edges, alpha, q)
            answer = PERIOD_CACHE[key]
        except (MissingPeriod, per5.UnknownCore, prop.NotReducible) as error:
            return {"missing": str(error)}
        except ValueError as error:
            if str(error).startswith(("divergent or unavailable:", "divergent or unrecognized core")):
                return {"missing": str(error)}
            raise
        for label, scalar in answer.items():
            label = label if isinstance(label, str) else cores.enc(label)
            value[label] = value.get(label, Fraction(0)) + coefficient*scalar
        periods += 1
    stats = {"weighted_scalar_orbits": periods, "read_only_tables": True, "pole": str(q)}
    if ThreePointPeriods.evaluations != before:
        stats["three_point_periods"] = ThreePointPeriods.evaluations - before
    return {"coefficients": {k: str(v) for k, v in value.items() if v}, "stats": stats}


if __name__ == "__main__":
  for line in sys.stdin:
      try:
          answer = evaluate(json.loads(line))
      except Exception as error:
          answer = {"error": type(error).__name__ + ": " + str(error)}
      print(json.dumps(answer, separators=(",", ":")), flush=True)
