"""All fifth-order colors in exact defining su(3) and so(5) matrices.

External colors lie in the explicitly displayed su(2) subalgebras. This
checks that physical sector; it is not an unrestricted color identity.
"""

import argparse
from itertools import product
import json
from pathlib import Path
import sys

import sympy as sp

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from colours import trees
from su2_soft import bracket,colour


def generators():
    so5=[]
    for small in (
        [[0,0,0],[0,0,-1],[0,1,0]],
        [[0,0,1],[0,0,0],[-1,0,0]],
        [[0,-1,0],[1,0,0],[0,0,0]],
    ):
        full=sp.zeros(5)
        full[:3,:3]=sp.Matrix(small)
        so5.append(full)
    su3=[]
    for small in (
        [[0,-sp.I/2],[-sp.I/2,0]],
        [[0,-sp.Rational(1,2)],[sp.Rational(1,2),0]],
        [[-sp.I/2,0],[0,sp.I/2]],
    ):
        full=sp.zeros(3)
        full[:2,:2]=sp.Matrix(small)
        su3.append(full)
    return [('so(5)',so5,-sp.Rational(1,2)),('su(3)',su3,-sp.Integer(2))]


def matrix_colour(tree,sj,sv,x,y,gens,metric):
    def gen(i):
        return (1 if i>0 else -1)*gens[abs(i)-1]
    zero=sp.zeros(gens[0].rows)
    def descend(branch):
        if branch[0]=='bracket':
            left=descend(branch[1])
            if left==zero:
                return zero
            right=descend(branch[2])
            return left*right-right*left
        if branch==('d',sj):
            return gen(x)
        return gen(y if branch==('s',sv) else 3)
    value=metric*sp.trace(gen(x)*descend(tree.rooted(('d',sj))))
    assert value.is_Integer
    return int(value)


def check():
    representations=generators()
    for name,gens,metric in representations:
        for i,j in product(range(1,4),repeat=2):
            commutator=gens[i-1]*gens[j-1]-gens[j-1]*gens[i-1]
            k=bracket(i,j)
            expected=sp.zeros(gens[0].rows) if not k else (1 if k>0 else -1)*gens[abs(k)-1]
            assert commutator==expected
            assert metric*sp.trace(gens[i-1]*gens[j-1])==int(i==j)
    rows={}
    comparisons=0
    for tree in trees(5):
        entries=[]
        for sj,sv in product(range(6),tree.outputs):
            values=[]
            for x,y,sign in ((1,2,1),(-2,1,-1)):
                expected=sign*colour(tree,sj,sv,x,y)
                for name,gens,metric in representations:
                    assert sign*matrix_colour(tree,sj,sv,x,y,gens,metric)==expected
                    comparisons+=1
                values.append(expected)
            entries.append([sj,sv,*values])
        rows[tree.name]=entries
    assert comparisons==8232
    nonzero=[(name,row) for name,entries in rows.items() for row in entries if row[2] or row[3]]
    assert len(nonzero)==2 and all(name=='G5.28' for name,row in nonzero)
    return {'external_sector':'the displayed su(2) subalgebra in each full matrix Lie algebra',
            'metric_so5':'-tr_5(XY)/2','metric_su3':'-2 tr_3(XY)',
            'representations':{name:[[[str(entry) for entry in row] for row in matrix.tolist()]
                                     for matrix in gens] for name,gens,metric in representations},
            'matrix_comparisons':comparisons,'rows':rows}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    result=check()
    path=HERE/'lie_colors.json'
    if args.write:
        path.write_text(json.dumps(result,indent=2)+'\n')
    else:
        assert json.loads(path.read_text())==result
    print('8232 exact defining-matrix color comparisons; only two G5.28 placements survive in each algebra.')


if __name__=='__main__':
    main()
