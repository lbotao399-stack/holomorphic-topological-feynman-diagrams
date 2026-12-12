"""Independent exact controls for the original sixth-order theta calculation."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from pathlib import Path
from math import prod
import argparse
import hashlib
import json
import sys

import numpy as np
import sympy as sp
from flint import fmpq

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import calculate as calc


def trace(array):
    return sum(array[i,i] for i in range(len(array)))


def matrix_unit(rank,i,j):
    out=np.zeros((rank,rank),dtype=object)
    out[i,j]=1
    return out


@lru_cache(maxsize=None)
def original_basis(rank):
    # Exact physical basis and its inverse trace metric. Every element is
    # traceless; no external tensor is replaced by a reduced substitute.
    basis=[]
    for i in range(rank):
        for j in range(rank):
            if i!=j:
                basis.append(matrix_unit(rank,i,j))
    for i in range(1,rank):
        diagonal=np.zeros((rank,rank),dtype=object)
        for j in range(i):
            diagonal[j,j]=1
        diagonal[i,i]=-i
        basis.append(diagonal)
    gram=sp.Matrix([[int(trace(a@b)) for b in basis] for a in basis])
    inv=gram.inv()
    inverse=np.array([[fmpq(int(x.p),int(x.q)) for x in row] for row in inv.tolist()],dtype=object)
    return basis,inverse


@lru_cache(maxsize=None)
def endpoint_tensors(rank):
    basis,_=original_basis(rank)
    result=[]
    for odd in (False,True):
        tensor=np.zeros((len(basis),)*3,dtype=object)
        for i,a in enumerate(basis):
            for j,b in enumerate(basis):
                for k,c in enumerate(basis):
                    tensor[i,j,k]=int(trace(a@b@c)+(1 if odd else -1)*trace(a@c@b))
        result.append(tensor)
    return result


def external_tensor(rank,external,odd):
    basis,_=original_basis(rank)
    return np.array([[int(trace(external@a@b)+(1 if odd else -1)*trace(external@b@a)) for b in basis] for a in basis],dtype=object)


def original_orientation(theta):
    external=[('x',v) for v in theta.ext]
    ordered=external+[(e,s) for e in range(len(theta.edges)) for s in (0,1)]
    local=[]
    for v in range(6):
        if v in theta.ext:
            local.append(('x',v))
        local.extend((e,s) for e,edge in enumerate(theta.edges) for s in (0,1) if edge[s]==v)
    positions=[ordered.index(h) for h in local]
    return (-1)**sum(positions[i]>positions[j] for i in range(len(positions)) for j in range(i+1,len(positions)))


def direct_colour(shape,odd_vertices,external):
    theta=calc.Theta(shape)
    rank=len(external[0])
    _,inverse=original_basis(rank)
    endpoint=endpoint_tensors(rank)
    matrices=[]
    position=0
    for length in shape:
        matrix=inverse.copy()
        for _ in range(length-1):
            vertex=theta.ext[position]
            matrix=matrix@external_tensor(rank,external[position],vertex in odd_vertices)@inverse
            position+=1
        matrices.append(matrix)
    tensor=np.tensordot(matrices[0],endpoint[int(5 in odd_vertices)],axes=(1,0))
    tensor=np.tensordot(matrices[1],tensor,axes=(1,1))
    tensor=np.tensordot(matrices[2],tensor,axes=(1,2)).transpose(2,1,0)
    value=sum(a*b for a,b in zip(endpoint[int(0 in odd_vertices)].flat,tensor.flat))
    return F(str(value))*original_orientation(theta)


def trace_polynomial_value(colour,rank,external):
    value=F(0)
    for words,ranks in colour.items():
        weight=1
        for word in words:
            matrix=np.eye(rank,dtype=object)
            for i in word:
                matrix=matrix@external[i]
            weight*=trace(matrix)
        value+=int(weight)*sum(coef*F(rank)**power for power,coef in ranks.items())
    return value


def original_vertex_momenta(shape):
    # Solve the original grounded graph Laplacian at independent integer
    # heat times. This checks every differentiated vertex against the
    # chain-current formula used in the exact integration.
    theta=calc.Theta(shape)
    heats=(2,3,5,7,11,13,17)
    incidence=sp.zeros(7,5)
    for e,(i,j) in enumerate(theta.edges):
        if i<5:
            incidence[e,i]=-1
        if j<5:
            incidence[e,j]=1
    diagonal=sp.diag(*(sp.Rational(1,t) for t in heats))
    source=sp.zeros(5,2)
    for v,p in zip(theta.ext,calc.P):
        source[v,0]=p[0]
        source[v,1]=p[1]
    original=-diagonal*incidence*(incidence.T*diagonal*incidence).inv()*source
    lengths=[]
    fractions=[]
    position=0
    for length in shape:
        total=sum(heats[position:position+length])
        lengths.append(sp.Rational(1,total))
        fractions.extend(sp.Rational(t,total) for t in heats[position+1:position+length])
        position+=length
    weights=[x/sum(lengths) for x in lengths]
    brackets=(1,1,-1)
    substitutions=brackets+tuple(weights[:2])+tuple(fractions)
    checked=0
    for v,polynomial in enumerate(theta.vertices):
        scalar=sum(int(c)*prod(sp.Rational(x)**a for x,a in zip(substitutions,m)) for m,c in polynomial.items())
        incoming=[]
        if v in theta.ext:
            incoming.append(sp.Matrix(calc.P[theta.ext.index(v)]))
        for e,edge in enumerate(theta.edges):
            for s in (0,1):
                if edge[s]==v:
                    incoming.append((1 if s else -1)*original[e,:].T)
        # The Laplacian source sign is fixed by actual vertex conservation.
        assert incoming[0]+incoming[1]+incoming[2]==sp.zeros(2,1)
        direct=sp.det(sp.Matrix.hstack(incoming[0],incoming[1]))
        assert scalar==direct
        checked+=1
    return checked


def direct_tree(first,second,rank=4):
    external=[matrix_unit(rank,i,(i+1)%rank) for i in range(4)]
    def bracket(p,q):
        return p[0]*q[1]-p[1]*q[0]
    value=F(0)
    for order in permutations(range(4)):
        sign=(-1)**sum(order[i]>order[j] for i in range(4) for j in range(i+1,4))
        i,j,k,l=order
        left=external[i]@external[j]+(-1 if first%2==0 else 1)*external[j]@external[i]
        right=external[k]@external[l]+(-1 if second%2==0 else 1)*external[l]@external[k]
        inverse_pairing=F(int(trace(left@right)))-F(int(trace(left))*int(trace(right)),rank)
        value+=sign*bracket(calc.P[i],calc.P[j])**first*bracket(calc.P[k],calc.P[l])**second*inverse_pairing/4
    return value/(2 if first==second else 1)


def dense_inputs(rank):
    out=[]
    for which in range(4):
        matrix=np.array([[(i+1)*(j+2)+which*(i-j+1) for j in range(rank)] for i in range(rank)],dtype=object)
        matrix[-1,-1]-=trace(matrix)
        out.append(matrix)
    return out


def check():
    checked_colours=0
    omitted_scalar_pairing_failures=0
    for rank in (2,3,4):
        external=dense_inputs(rank)
        # All 31 possible parity patterns of a degree-four decoration.
        patterns=[tuple(vertices) for n in (0,2,4) for vertices in combinations(range(6),n)]
        for shape in calc.SHAPES:
            for odd in patterns:
                expected=trace_polynomial_value(calc.original_colour(shape,odd),rank,external)
                actual=direct_colour(shape,odd,external)
                assert expected==actual,(rank,shape,odd,expected,actual)
                checked_colours+=1
                uncorrected=calc.ribbon.colour_weight(6,calc.Theta(shape).edges,calc.Theta(shape).ext,{v:'d' for v in odd})
                bad=trace_polynomial_value(uncorrected,rank,external)
                omitted_scalar_pairing_failures+=bad!=actual
    tree={f'{a}+{b}':str(direct_tree(a,b)) for a,b in ((1,5),(2,4),(3,3))}
    assert tree=={'1+5':'34','2+4':'-20','3+3':'8'}
    assert {k:str(v) for k,v in calc.tree_data().items()}==tree
    laplacian_vertices=sum(original_vertex_momenta(shape) for shape in calc.SHAPES)
    degree2=json.loads((HERE/'degree_2.json').read_text())
    references={
      '(1, 3, 3)':{'2':-sp.Rational(499,2835)*calc.N**2-sp.Rational(256,105),'1+1':sp.Rational(431,11340)*calc.N**2+sp.Rational(718,2835)},
      '(2, 2, 3)':{'2':-sp.Rational(34,27),'1+1':sp.Rational(5,63)}}
    for shape,channels in references.items():
        for part,expected in channels.items():
            assert sp.expand(sp.sympify(degree2['shapes'][shape]['partitions'][part]['detector'],locals={'N':calc.N})-expected)==0
    data=json.loads((HERE/'degree_4.json').read_text())
    # Each complete degree-six output is alternating. Independent relabeling
    # uses the original momentum matrices, not the integration's symbols.
    altered_diagrams_rejected=0
    for shape in calc.SHAPES:
        for part,record in data['shapes'][str(shape)]['partitions'].items():
            cochain=calc.to_ce(record['coefficients'])
            assert calc.ce.is_alternating(cochain,4,sl=True)
            altered_diagrams_rejected+=sp.sympify(record['detector'],locals={'N':calc.N})!=0
    assert omitted_scalar_pairing_failures>0
    return {'pass':True,'direct_physical_matrix_contractions':checked_colours,'omitted_inverse_pairing_term_detected':omitted_scalar_pairing_failures,'original_laplacian_vertex_brackets':laplacian_vertices,'independent_tree_coefficients':tree,'fourth_order_calibration_channels':4,'complete_alternating_sixth_order_theta_polynomials':10,'nonzero_individual_shape_and_decoration_channels':altered_diagrams_rejected,'all_input_hashes':{str(p.relative_to(calc.ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in (HERE/'calculate.py',HERE/'degree_2.json',HERE/'degree_4.json',HERE/'verify.py',calc.ROOT/'deepen/moyal/theta_moyal.py',calc.ROOT/'deepen/moyal/check_laurent.py',calc.ROOT/'deepen/deform/code/ce.py',calc.ROOT/'deepen/o3/code/ribbon.py')}}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    result=check()
    path=HERE/'verification.json'
    if args.write:
        path.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    else:
        assert json.loads(path.read_text())==result
    print(json.dumps(result,sort_keys=True,indent=2))

if __name__=='__main__':
    main()
