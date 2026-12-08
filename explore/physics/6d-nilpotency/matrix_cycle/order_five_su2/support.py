"""Complete fifth-order support and component signs, without the long integral."""

import argparse
from fractions import Fraction
from itertools import permutations,product
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from calculate import trees,colour,matrix_colour,Op,apply_op,path_order,parity,momenta


def check():
    observable=tuple((('O',k),ty) for k,ty in enumerate(('b',)*5+('c',)))
    rows={}
    colors=components=0
    for tree in trees(5):
        entries=[]
        for sj,sv in product(range(6),tree.outputs):
            outer=colour(tree,sj,sv,1,2)
            inner=-colour(tree,sj,sv,-2,1)
            assert outer==matrix_colour(tree,sj,sv,1,2)
            assert inner==-matrix_colour(tree,sj,sv,-2,1)
            colors+=2
            if not outer and not inner:
                continue
            order,spokes,orientation=path_order(tree)
            cartan=tuple(sorted((s for s in range(6) if s!=sj),key=spokes.__getitem__))
            op=Op(tree,'i')
            def component(binding):
                terms=[(c,w) for c,w in apply_op(op,observable,binding) if all(ty=='c' for t,ty in w)]
                assert len(terms)==1 and [t for t,ty in terms[0][1]]==op.outtags()
                return terms[0][0]
            labels={sj:0,**{spoke:k+1 for k,spoke in enumerate(cartan)}}
            base=component(tuple(('O',labels[j]) for j in range(6)))
            for perm in permutations(range(1,6)):
                labels={sj:0,**dict(zip(cartan,perm))}
                assert component(tuple(('O',labels[j]) for j in range(6)))==base*parity(perm)
                components+=1
            entries.append({'input_spoke':sj,'output_vertex':sv,'outer_Q0_color':outer,
                            'inner_Q0_color':inner,'component_sign':int(base),
                            'rooted_weight':str(tree.kappa),'path_orientation':orientation,
                            'source_permutations':720,'input_permutations':120,
                            'weighted_Q0_Q5':None,'weighted_Q5_Q0':None})
        rows[tree.name]=entries
    assert colors==4116 and components==240
    compositions={}
    for a in range(6):
        for outer,inner in product(trees(a),trees(5-a)):
            value='0'
            reason='zero-source identity or differentiated spectator'
            if not outer.order or not inner.order:
                target=inner if not outer.order else outer
                reason='zero physical color'
                if rows[target.name]:
                    value=None
                    reason='fifth-order integral pending'
            compositions[outer.name+'|'+inner.name]={'value':value,'reason':reason}
    assert len(compositions)==148 and sum(row['value'] is None for row in compositions.values())==2
    return {'numerical_order_five_status':'uncomputed: the two path integrals are not certified by this file',
            'input_types':['b']*5+['c'],'input_colors':[1,3,3,3,3,3],
            'input_jets':[[],[],[0],[1],[2],[0,0]],'output_momenta':[list(m) for m in momenta(4)],
            'constant_ghost_color':3,'constant_ghost_momentum':[0,0,0],
            'color_checks':colors,'input_component_checks':components,'rows':rows,'compositions':compositions}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    value=check()
    path=HERE/'order5_support.json'
    if args.write:
        path.write_text(json.dumps(value,indent=2)+'\n')
    else:
        assert json.loads(path.read_text())==value
    print('49 graphs; 4116 exact physical colors; 240 component signs; 146 zero compositions; 2 uncomputed integrals.')


if __name__=='__main__':
    main()
