"""Reference periods and the unintegrated three-star input for each one."""
import json
from pathlib import Path

from combine import from_record, plane


def reference(q):
    """Yield the full checked table at q=3,4,5, or the unit integrand at q=2."""
    if q not in (2, 3, 4, 5):
        raise ValueError('No reference input at this level.')
    path = Path(__file__).resolve().parent.parent / 'fiveloop' / 'tables' / f'K33+e_q{max(3, q)}.json'
    table = json.loads(path.read_text())
    if table['core'] != 'K33+e' or int(table['q']) != max(3, q):
        raise ValueError('Wrong reference table.')
    data = table['values'] if q > 2 else [([1]*10, None)]
    for index, (a, c) in enumerate(data):
        terms = from_record(dict(core_edges=table['edges'], q=q, denominator=1, terms=[[a, '1']]))
        yield dict(q=q, index=index, alpha=a, expect=c, terms=terms)
