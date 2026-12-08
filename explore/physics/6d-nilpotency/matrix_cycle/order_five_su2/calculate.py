"""A complete real-su(2) soft-ghost matrix element at order five.

The source-zero lemma removes every positive-loop origin of the constant
ghost. All remaining physical colors are evaluated in both the epsilon
basis and the integral adjoint matrices before any kernel is integrated.
"""

import argparse
from fractions import Fraction
from itertools import permutations, product
import json
from pathlib import Path
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from colours import Op, apply_op, trees
from order_five import momenta
from su2_soft import bracket, colour
from path_sum import antisymmetric_integral, parity
from path_integral import path_order


MATRICES = (
    np.array([[0,0,0],[0,0,-1],[0,1,0]],dtype=np.int64),
    np.array([[0,0,1],[0,0,0],[-1,0,0]],dtype=np.int64),
    np.array([[0,-1,0],[1,0,0],[0,0,0]],dtype=np.int64),
)


def generator(index):
    return (1 if index>0 else -1)*MATRICES[abs(index)-1]


def matrix_colour(tree, special_in, special_out, x, y):
    def descend(branch):
        if branch[0] == 'bracket':
            a,b = descend(branch[1]),descend(branch[2])
            return a@b-b@a
        if branch == ('d',special_in):
            return generator(x)
        return generator(y if branch == ('s',special_out) else 3)
    val = int(np.trace(generator(x)@descend(tree.rooted(('d',special_in)))))
    assert val%2 == 0
    return -val//2


def calculate(n):
    assert n in (4,5)
    start = time.monotonic()
    columns = ((),(0,),(1,),(2,)) if n == 4 else ((),(0,),(1,),(2,),(0,0))
    observable = tuple((('O',k),ty) for k,ty in enumerate(('b',)*n+('c',)))
    modes = momenta(n-1)
    rows = {}
    matrix_checks = 0
    component_checks = 0
    nonzero = []
    on_output,on_input = bracket(3,1),bracket(1,3)
    for tree in trees(n):
        values = []
        for sj,sv in product(range(n+1),tree.outputs):
            outer = colour(tree,sj,sv,1,on_output)
            inner = -colour(tree,sj,sv,on_input,1)
            assert outer == matrix_colour(tree,sj,sv,1,on_output)
            assert inner == -matrix_colour(tree,sj,sv,on_input,1)
            matrix_checks += 2
            if not outer and not inner:
                continue
            order,spokes,orientation = path_order(tree)
            cartan = tuple(sorted((s for s in range(n+1) if s != sj),key=spokes.__getitem__))
            mapping = {sj:0,**{spoke:k+1 for k,spoke in enumerate(cartan)}}
            op = Op(tree,'i')

            def component(binding):
                terms = [(coefficient,word) for coefficient,word in apply_op(op,observable,binding)
                         if all(ty == 'c' for tag,ty in word)]
                assert len(terms) == 1 and [tag for tag,ty in terms[0][1]] == op.outtags()
                return terms[0][0]

            base = component(tuple(('O',mapping[j]) for j in range(n+1)))
            for perm in permutations(range(1,n+1)):
                labels = {sj:0,**dict(zip(cartan,perm))}
                assert component(tuple(('O',labels[j]) for j in range(n+1))) == base*parity(perm)
                component_checks += 1
            print(f"Order {n}, {tree.name}: input {sj}, output {sv}, colors ({outer},{inner}), component {base}",flush=True)
            scalar,stats = antisymmetric_integral(tree,modes,sj,sv,columns)
            left = tree.kappa*base*outer*scalar
            right = tree.kappa*base*inner*scalar
            assert left+right == 0
            values.append({"input_spoke":sj,"output_vertex":sv,"outer_Q0_color":outer,
                           "inner_Q0_color":inner,"component_sign":int(base),
                           "rooted_weight":str(tree.kappa),"integrated_antisymmetric_kernel":str(scalar),
                           "weighted_Q0_Qn":str(left),"weighted_Qn_Q0":str(right),
                           **{key:value for key,value in stats.items() if key != 'seconds'}})
            nonzero.append((tree,left,right))
            print(f"  Q0 Q{n}={left}; Q{n} Q0={right}; {stats['seconds']:.1f}s",flush=True)
        rows[tree.name] = values
    assert len(nonzero) == 2
    left = sum((value for tree,value,other in nonzero),Fraction(0))
    right = sum((value for tree,other,value in nonzero),Fraction(0))
    assert left and right and left+right == 0
    if n == 4:
        assert left == Fraction(275302052713,156764160000)
    compositions = {}
    for a in range(n+1):
        for outer,inner in product(trees(a),trees(n-a)):
            value = Fraction(0)
            method = 'zero-source identity at a positive-loop output, or differentiated spectator'
            if not outer.order or not inner.order:
                method = 'vanishing physical color'
                target = inner if not outer.order else outer
                if rows[target.name]:
                    value = sum((Fraction(row['weighted_Q0_Qn' if not outer.order else 'weighted_Qn_Q0'])
                                 for row in rows[target.name]),Fraction(0))
                    method = 'complete exact antisymmetric path integral'
            compositions[outer.name+'|'+inner.name] = {"value":str(value),"method":method}
    assert len(compositions) == (44 if n == 4 else 148)
    result = {"order":n,"momenta":modes,"input_types":('b',)*n+('c',),
              "input_colors":(1,)+(3,)*n,"input_jets":((),)+columns,
              "constant_ghost_color":3,"constant_ghost_momentum":(0,0,0),
              "remaining_ghost_colors":(1,)+(3,)*(n+1),
              "basis":"[T1,T2]=T3 cyclically; delta metric; adjoint matrices checked",
              "color_placement_checks":matrix_checks,"input_component_checks":component_checks,
              "rows":rows,"compositions":compositions,
              "weighted_Q0_Qn":str(left),"weighted_Qn_Q0":str(right),"residual":"0"}
    print(f"Order {n}: {len(compositions)} compositions; Q0Q{n}={left}; residual0; {time.monotonic()-start:.1f}s",flush=True)
    return json.loads(json.dumps(result))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--order',type=int,choices=(4,5),default=5)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    result = calculate(args.order)
    path = HERE/f'order{args.order}.json'
    if args.write:
        path.write_text(json.dumps(result,indent=2)+'\n')
    else:
        assert json.loads(path.read_text()) == result


if __name__ == '__main__':
    main()
