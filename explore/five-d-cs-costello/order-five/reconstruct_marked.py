"""Reconstruct complete original one-D four-loop contacts at the fixed detector."""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations,product
from math import factorial,gcd,prod
from pathlib import Path
import argparse
import gzip
import hashlib
import json
import subprocess
import time
import sys

from marked_inputs import *
from reconstruct_cores import symmetries

NORMALIZER=4*factorial(10)
BINARY=HERE/'marked_bin'


def exact_interpolate(values):
    assert len(values)==4**8
    # Each row is six times the coefficient at nodes1,2,3,4.
    matrix=((24,-36,24,-6),(-26,57,-42,11),(9,-24,21,-6),(-1,3,-3,1))
    for axis in range(8):
        stride=4**axis
        for start in range(0,len(values),4*stride):
            for offset in range(stride):
                i=start+offset
                inputs=[values[i+j*stride] for j in range(4)]
                for j,row in enumerate(matrix):
                    coefficient=sum(c*v for c,v in zip(row,inputs))
                    assert coefficient%6==0
                    values[i+j*stride]=coefficient//6
    out={}
    for powers,coefficient in zip(product(range(4),repeat=8),values):
        if coefficient:
            last=13-sum(powers)
            assert 0<=last<=3,(powers,coefficient)
            out[powers+(last,)]=coefficient
    return out


def unintegrated_density(red,R,sources):
    C=red.C
    M=C*sp.diag(*R)*C.T
    U=M.det()
    B=C.T*M.inv()*C
    response=sp.eye(9)-B*sp.diag(*R)
    offsets,_=source_data(red,sources)
    horizontal=[[sum((rational(response[e,j])*sum((offsets[j][k][i]*(variables.constant(1) if i==0 else x[i-1]) for i in range(5)),variables.constant(0)) for j in range(9)),variables.constant(0)) for k in range(2)] for e in range(9)]
    charges=[[0,0] for _ in red.core]
    vertical=[]
    for e,j,v in red.interior:
        charges[e]=[a+b for a,b in zip(charges[e],sources[v-6])]
        vertical.append((e,tuple(charges[e])))
    result=variables.constant(0)
    for J in combinations(range(8),4):
        d=red.minors[J]
        if not d:continue
        a,b,c,f=J
        haf=B[a,b]*B[c,f]+B[a,c]*B[b,f]+B[a,f]*B[b,c]
        if not haf:continue
        H=[j for j in range(8) if j not in J]
        labels=H+[e for e,_ in vertical]
        coefficients=[0]*16
        for S in combinations(range(8),4):
            T=tuple(i for i in range(8) if i not in S)
            minor=red.minor([labels[i] for i in S])*red.minor([labels[i] for i in T])
            if minor:
                bits=sum(1<<i for i in T if i<4)
                coefficients[bits]+=parity(S+T)*minor*prod(momentum[int(4+j in T)] for j,(e,momentum) in enumerate(vertical))
        polynomial=sum((a*prod(horizontal[e][(m>>j)&1] for j,e in enumerate(H)) for m,a in enumerate(coefficients) if a),variables.constant(0))
        result+=rational(d*haf*parity(list(J)+H)/4)*polynomial
    sign=(-1)**sum((8-e)*len(g) for e,g in enumerate(red.groups))
    factor=F(sign*prod(R[e] for e,_ in vertical),1)/(F(R[-1])*F(U)**2)
    return result,factor,U


def direct_fibre(red,sources,channels,R):
    density,factor,U=unintegrated_density(red,R,sources)
    marks,U2=mark_polynomials(red,sources,R)
    assert U==U2
    result=[]
    for weights in channels:
        marked=sum((c*polynomial for c,polynomial in zip(weights,marks)),variables.constant(0))
        value=red.integrate_polynomial(density*marked)*factor
        result.append(value*F(U)**6*NORMALIZER/prod(R[e] for e,_,_ in red.interior))
    return result


def compile_binary():
    source=HERE/'marked_reconstruct.cpp'
    subprocess.run(['g++','-O3','-std=c++17',str(source),'-o',str(BINARY)],check=True)


def reconstruct_graph(index):
    red=Reduction(graphs[index])
    modes,raw=color_modes(red)
    accumulated=defaultdict(lambda:defaultdict(F))
    mode_receipts=[]
    for key,(sources,scale,ranks) in sorted(modes.items()):
        ranks=sorted(ranks.items())
        packed=pack(red,sources,[weights for _,weights in ranks])
        process=subprocess.run([str(BINARY)],input=packed,text=True,capture_output=True,check=True)
        values=list(map(int,process.stdout.split()))
        assert len(values)==4**8*len(ranks)
        polynomials=[exact_interpolate(values[i::len(ranks)]) for i in range(len(ranks))]
        R=[2,3,5,7,11,13,17,19,23]
        reference=direct_fibre(red,sources,[weights for _,weights in ranks],R)
        for (rank,weights),polynomial,expected in zip(ranks,polynomials,reference):
            actual=sum(c*prod(r**n for r,n in zip(R,powers)) for powers,c in polynomial.items())
            assert actual==expected,(index,key,rank,actual,expected)
            for powers,coefficient in polynomial.items():
                accumulated[rank][powers]+=F(coefficient,scale**5)
        mode_receipts.append({'minor_direction':key,'sources':sources,'scale':scale,'ranks':[rank for rank,_ in ranks],'vertices':[weights for _,weights in ranks],'terms':[len(poly) for poly in polynomials],'off_grid_numerators':[str(q) for q in reference],'packed_input_sha256':hashlib.sha256(packed.encode()).hexdigest()})
    full={}
    for rank,polynomial in accumulated.items():
        full[rank]={powers:c for powers,c in polynomial.items() if c}
        assert all(c.denominator==1 for c in full[rank].values())
    coefficients=[]
    for rank,polynomial in sorted(full.items()):
        common=gcd(NORMALIZER*graphs[index]['aut'],*(int(c) for c in polynomial.values()))
        coefficients.append({'N_power':rank,'denominator':NORMALIZER*graphs[index]['aut']//common,'terms':[[powers,int(c)//common] for powers,c in sorted(polynomial.items())]})
    return {'graph':index,'original_chains':red.chains,'edges':red.core,'original_source_probe':probe,'pole':'13/2','automorphism_order':graphs[index]['aut'],'chain_degrees':[len(g) for g in red.groups],'all_original_marked_vertices':list(range(10)),'mode_receipts':mode_receipts,'coefficients':coefficients,'inputs_sha256':{str(path.relative_to(ROOT)):hashlib.sha256(path.read_bytes()).hexdigest() for path in (HERE/'marked_inputs.py',HERE/'marked_reconstruct.cpp',HERE/'reconstruct_marked.py',ROOT/'deepen/o3/higher_orders/four-loop-graphs.json',ROOT/'deepen/o3/higher_orders/four_loop_reduction/chain_moments.py',ROOT/'deepen/o3/higher_orders/four_loop_reduction/reconstruct.py',ROOT/'deepen/o3/code/ribbon.py')}}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--first',type=int,default=0)
    parser.add_argument('--last',type=int,default=49)
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--resume',action='store_true')
    parser.add_argument('--no-build',action='store_true')
    args=parser.parse_args()
    if not args.no_build:
        compile_binary()
    directory=HERE/'numerators';directory.mkdir(exist_ok=True)
    for index in range(args.first,args.last+1):
        target=directory/f'graph{index:02}.json.gz'
        if args.resume and target.exists():continue
        start=time.monotonic()
        record=reconstruct_graph(index)
        content=(json.dumps(record,sort_keys=True,separators=(',',':'))+'\n').encode()
        if args.write:
            target.write_bytes(gzip.compress(content,mtime=0))
        else:
            assert gzip.decompress(target.read_bytes())==content
        print('graph',index,'modes',len(record['mode_receipts']),'terms',[(r['N_power'],len(r['terms'])) for r in record['coefficients']],'seconds',round(time.monotonic()-start,3),'sha256',hashlib.sha256(content).hexdigest(),flush=True)

if __name__=='__main__':main()
