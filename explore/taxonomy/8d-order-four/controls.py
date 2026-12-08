"""Nonzero rational controls at the two accidentally degenerate census sources.

Every first current, a mixed second current, and a repeated third current are
integrated twice, with separate determinant and integration implementations.
"""

import argparse
import json
import random
import time

import integrate
import direct


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    results = []
    start = time.monotonic()
    for index, first, second in [(41,(9,3),(16,3)), (63,(7,0),(8,2))]:
        record = integrate.inputs()[index-1]
        graph = integrate.Graph(record["nv"], record["edges"])
        rng = random.Random(94248)
        record["sources"] = [[rng.randrange(-3,4) for a in range(4)]
                             if graph.degree(v) == 2 else [0]*4 for v in range(graph.root)]
        words = [(), *[((edge,a),) for edge in range(graph.ne) for a in range(4)],
                 (first,second), (first,first,first)]
        values, reduction, term_count = integrate.integrate_words(graph, record["sources"], words)
        independent = direct.calculate(record, extra_words=words[-2:])
        assert str(values[0]) == independent["K"] and values[0]
        currents = [[str(x) for x in values[1+4*edge:1+4*(edge+1)]] for edge in range(graph.ne)]
        assert currents == independent["currents"]
        assert [str(x) for x in values[-2:]] == independent["extra_values"]
        results.append({**record, **independent, "laplace_terms":term_count})
        print(f"Graph {index}: K={values[0]}; mixed second={values[-2]}; repeated third={values[-1]}", flush=True)
    path = integrate.HERE / "controls.json"
    if args.write:
        path.write_text(json.dumps(results, indent=2)+"\n")
    else:
        assert json.loads(path.read_text()) == results
    print(f"2 nonzero bare controls; 136 first currents; 4 higher words; {time.monotonic()-start:.1f}s.")


if __name__ == "__main__":
    main()
