"""Symbolic original box cofactor and exact triangle-moment checks.

The local identities retain all three source vectors symbolically. They can
therefore be substituted recursively at every stage of the fifth-order path.
"""

import argparse
from itertools import permutations,product
import json
from math import prod
from pathlib import Path
import sys

from flint import fmpq,fmpq_mpoly_ctx

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from colours import trees
import path_integral as PI
from matrix_unit_channel import path,parity


def determinant(matrix):
    return sum((parity(p)*prod(matrix[i][j] for i,j in enumerate(p))
                for p in permutations(range(len(matrix)))),0)


def check():
    ctx=fmpq_mpoly_ctx.get(('w','u','v','x0','x1','x2','b0','b1','b2','c0','c1','c2'))
    w,u,v,*source=ctx.gens()
    x,b,c=source[:3],source[3:6],source[6:]
    advanced=[u*a+v*d for a,d in zip(x,b)]
    y0=[-a-d+(1-w)*h-w*z for a,d,h,z in zip(x,b,advanced,c)]
    currents=[y0]
    for lam in (x,b,c):
        currents.append([a+d for a,d in zip(currents[-1],lam)])
    scaled_times=[u*(1-w),(v-u)*(1-w),(1-v)*(1-w),w]
    assert sum(scaled_times)==1
    assert all(sum(t*row[a] for t,row in zip(scaled_times,currents))==0 for a in range(3))
    for i,lam in enumerate((x,b,c)):
        assert all(currents[i+1][a]-currents[i][a]==lam[a] for a in range(3))
    incoming=[-h-z for h,z in zip(advanced,c)]
    assert all(y0[a]==w*incoming[a]+advanced[a]-x[a]-b[a] for a in range(3))
    assert all(currents[-1][a]==-(1-w)*incoming[a] for a in range(3))
    # The positively oriented original cycle is (-1,-1,-1,-1).
    incidence=[[-1,0,0],[1,-1,0],[0,1,-1],[0,0,1]]
    original_cycle=[-1]*4
    assert determinant([list(row) for row in zip(*incidence)]+[original_cycle])==4
    cofactor=determinant([[ctx.constant(1)]*4]+
                        [[original_cycle[e]*currents[e][a] for e in range(4)] for a in range(3)])
    density=-(1-w)**2*cofactor
    expected=-(1-w)**2*determinant([x,b,incoming])
    assert density==expected
    signs=[]
    for n in range(1,6):
        for tree in trees(n):
            try:
                order,spokes,sign=PI.path_order(tree)
            except ValueError:
                continue
            root=2*n+1
            adjacency={v:[] for v in range(root)}
            for a,b0 in tree.edges:
                if root not in (a,b0):
                    adjacency[a].append(b0)
                    adjacency[b0].append(a)
            vertices=[min(v for v in adjacency if len(adjacency[v])==1)]
            while len(vertices)<root:
                vertices.append(next(v for v in adjacency[vertices[-1]] if v not in vertices))
            vertices.append(root)
            reversals=sum((vertices[a],vertices[b0]) not in tree.edges for a,b0 in path(n))
            assert sign==parity(vertices)*(-1)**reversals
            signs.append({'graph':tree.name,'vertex_order':vertices,'reversed_edges':reversals,'sign':sign})
    moment_checks=0
    for i,j,k in product(range(20),repeat=3):
        value=PI.integrate_box(PI.W**i*PI.U**j*PI.V**k)
        assert value==PI.CTX.constant(fmpq(1,(i+1)*(j+1)*(j+k+2)))
        moment_checks+=1
    return {'all_source_original_cofactor':'equal','all_source_original_currents':'equal',
            'orientation_signs':signs,'exact_box_moments':moment_checks}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    result=check()
    path=HERE/'local_check.json'
    if args.write:
        path.write_text(json.dumps(result,indent=2)+'\n')
    else:
        assert json.loads(path.read_text())==result
    print('Original box cofactor and currents agree symbolically; five discrete orientation signs; 8000 exact moments.')


if __name__=='__main__':
    main()
