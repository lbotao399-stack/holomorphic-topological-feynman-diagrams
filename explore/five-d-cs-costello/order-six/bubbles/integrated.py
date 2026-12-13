"""Full geometric ladder integrals checking the split-pair current identity."""
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import combinations_with_replacement
from math import prod
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
LADDERS = HERE.parent/'ladders'
sys.path.append(str(LADDERS))
from words import transfer
import insertions as ladder

SOURCES = ((2,1),(1,-1),(-1,3),(-2,-3))
EXCHANGED = SOURCES[:2]+SOURCES[2:][::-1]


def calculate():
    # Graph 1 changes its second pair only. In both diagrams index
    # k is the first edge of the block on vertices 4 and 5.
    source,target = ladder.CORES[1]['chains'],ladder.CORES[0]['chains']
    j = next(j for j,(a,b) in enumerate(zip(source,target)) if a!=b)
    assert source[j:j+2] == [[4,12,5],[4,13,5]]
    assert target[j:j+2] == [[4,5],[4,12,13,5]]
    assert source[:j]+source[j+2:] == target[:j]+target[j+2:]
    k = sum(len(ch)-1 for ch in source[:j])
    original = ladder.currents(1,SOURCES)
    targets = {}
    for charges in (SOURCES,EXCHANGED):
        fields = ladder.currents(0,charges)
        targets[charges] = fields[k]+ladder.add(fields[k],fields[k+1]),fields[0][1]

    @cache
    def left(word):
        if not word:
            return ladder.CTX.constant(1)
        return left(word[:-1])*original[k+word[-1]//2][word[-1]%2]

    @cache
    def right(charges,powers,outside):
        fields,extra = targets[charges]
        pol = prod((f**p for f,p in zip(fields,powers)),start=ladder.CTX.constant(1))
        return ladder.expectation(0,charges,pol*extra if outside else pol)

    def compare(word,outside):
        pol = left(word)
        lhs = ladder.expectation(1,SOURCES,pol*original[0][1] if outside else pol)
        # Both evaluations use the polynomial for the original charges.
        image = transfer(SOURCES[2],SOURCES[3],word)
        a,b = [sum((c*right(charges,e,outside) for e,c in image.items()),start=F(0))
               for charges in (SOURCES,EXCHANGED)]
        assert lhs and lhs == (b-a)/3, (word,lhs,a,b)
        return [word,str(lhs),str(a),str(b)]

    rows = [compare(word,False) for size in range(4)
            for word in combinations_with_replacement(range(8),size)]
    mixed = [compare(word,True) for word in ((0,1),(3,4),(7,7))]
    inputs = (Path(__file__),HERE/'words.py',LADDERS/'insertions.py',
              LADDERS/'values.json',HERE.parent/'census/graphs_10.json')
    return dict(source_graph=1,target_graph=0,sources=SOURCES,first_original_edge=k,
                common_factor_removed='pi^3',
                columns=['local_letters','full_split_kernel','direct_kernel','exchanged_kernel'],
                nonzero_identities=len(rows)+len(mixed),all_through_degree_three=rows,
                extra_original_edge_0_coordinate_1=mixed,
                input_sha256={str(p.relative_to(HERE.parent)):sha256(p.read_bytes()).hexdigest()
                              for p in inputs})


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    result = calculate()
    path = HERE/'integrated.json'
    output = json.dumps(result,sort_keys=True,separators=(',',':'))+'\n'
    if args.write:
        path.write_text(output)
    else:
        assert path.read_text()==output
    print('PASS',result['nonzero_identities'],'nonzero exact graph 1 to graph 0 integral identities')
