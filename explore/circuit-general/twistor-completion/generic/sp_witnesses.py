"""Fresh exact series-parallel witnesses at the four vanishing historical inputs."""
from fractions import Fraction
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'five-loop-twistor-sp'))
from twistor import ROWS, calculate

CHANGES = {17: 8, 24: 5, 43: 4, 95: 8}


def run():
    outputs = []
    for original in ROWS:
        i = original['idx']
        if i not in CHANGES:
            continue
        vertex = CHANGES[i]
        if sum(vertex in e for e in original['edges']) != 2:
            raise ArithmeticError('Changed vertex outside the allowed support.')
        sources = [list(v) for v in original['sources']]
        sources[vertex][0] += 1
        result = calculate(dict(original, sources=sources))
        if not Fraction(result['K']):
            raise ArithmeticError('The new value still vanishes.')
        result['full_sources'] = sources + [[-sum(col) for col in zip(*sources)]]
        result['changed_vertex'] = vertex
        outputs.append(result)
    if len(outputs) != 4 or {r['index'] for r in outputs} != CHANGES.keys():
        raise ArithmeticError('Missing or duplicated witness.')
    return outputs


if __name__ == '__main__':
    for result in run():
        print(json.dumps(result, sort_keys=True))
