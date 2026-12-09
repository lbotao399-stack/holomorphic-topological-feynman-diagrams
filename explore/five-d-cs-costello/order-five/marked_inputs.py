"""Original four-loop source, color and marked-vertex data for order five."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations, combinations_with_replacement
from math import factorial,gcd,prod
from pathlib import Path
import json
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
sys.path.insert(0,str(ROOT/'deepen/o3/higher_orders/four_loop_reduction'))
from reconstruct import Reduction,graphs,ribbon,parity,probe,pack as bare_pack
from chain_moments import variables,x,rational,sp


def source_data(red,sources):
    charges=[[0,0] for _ in red.core]
    offsets=[[[0]*5 for _ in range(2)] for _ in red.core]
    cumulative={}
    for i,(e,j,v) in enumerate(red.interior):
        charges[e]=[a+b for a,b in zip(charges[e],sources[v-6])]
        for k in range(2):
            offsets[e][k][i+1]=charges[e][k]
    for e,path in enumerate(red.chains):
        previous=[0,0]
        for j,(a,b) in enumerate(zip(path,path[1:])):
            cumulative[a,b]=tuple(previous)
            if b>=6:
                previous=[c+d for c,d in zip(previous,sources[b-6])]
    for k in range(2):
        injections=[sum(charges[e][k] for e,(_,v) in enumerate(red.core) if v==j) for j in range(5)]
        for e,n in zip(red.tree,red.tree_inverse*sp.Matrix(injections)):
            offsets[e][k][0]=int(n)
    edges=[edge for path in red.chains for edge in zip(path,path[1:])]
    edge_core=[e for e,path in enumerate(red.chains) for _ in zip(path,path[1:])]
    local=ribbon.local_orders(10,edges,list(range(6,10)))
    incoming=[]
    for v,slots in enumerate(local):
        pair=[]
        for half in slots[:2]:
            correction=[[0]*5 for _ in range(2)]
            if half[0]=='x':
                edge=-1;sign=0
                for k in range(2):
                    correction[k][0]=sources[v-6][k]
            else:
                edge=edge_core[half[1]]
                sign=1 if half[2] else -1
                previous=cumulative[edges[half[1]]]
                for k in range(2):
                    correction[k][0]=sign*previous[k]
                    for j in range(1,5):
                        correction[k][j]=-sign*offsets[edge][k][j]
            pair.append((edge,sign,correction))
        incoming.append(pair)
    return offsets,incoming


def color_modes(red):
    edges=[e for c in red.chains for e in zip(c,c[1:])]
    cols=[ribbon.colour_weight(10,edges,list(range(6,10)),{v:'d'}) for v in range(10)]
    modes={};raw=[]
    for perm in permutations(range(4)):
        by_rank=defaultdict(lambda:[0]*10)
        for v,tensor in enumerate(cols):
            for cyc,col in tensor.items():
                if ribbon.canon_tau([tuple(perm[i] for i in c) for c in cyc])==((0,1,2,3),):
                    for power,c in col.items():
                        by_rank[power][v]+=int(c)*parity(perm)
        by_rank={k:tuple(v) for k,v in by_rank.items() if any(v)}
        if not by_rank:continue
        sources=[probe[i] for i in perm]
        raw.append((sources,by_rank))
        minors=[sources[i][0]*sources[j][1]-sources[j][0]*sources[i][1] for i,j in ((0,1),(0,2),(1,2))]
        scale=gcd(*minors)
        if next(c for c in minors if c)<0:scale=-scale
        key=tuple(c//scale for c in minors)
        if key not in modes:
            modes[key]=(sources,scale,defaultdict(lambda:[0]*10))
        for rank,coeff in by_rank.items():
            for v,c in enumerate(coeff):
                modes[key][2][rank][v]+=c*scale**5
    return {key:(sources,scale,{rank:weights for rank,weights in ranks.items() if any(weights)}) for key,(sources,scale,ranks) in modes.items() if any(any(weights) for weights in ranks.values())},raw


def mark_polynomials(red,sources,R):
    offsets,incoming=source_data(red,sources)
    C=red.C
    M=C*sp.diag(*R)*C.T
    U=M.det()
    response=sp.eye(9)-C.T*M.inv()*C*sp.diag(*R)
    rows=[[(sum((rational(response[e,j])*sum((offsets[j][k][i]*(variables.constant(1) if i==0 else x[i-1]) for i in range(5)),variables.constant(0)) for j in range(9)),variables.constant(0))) for k in range(2)] for e in range(9)]
    marks=[]
    for pair in incoming:
        momenta=[]
        for edge,sign,correction in pair:
            momenta.append([(sign*rows[edge][k] if edge>=0 else variables.constant(0))+sum((correction[k][i]*(variables.constant(1) if i==0 else x[i-1]) for i in range(5)),variables.constant(0)) for k in range(2)])
        marks.append(momenta[0][0]*momenta[1][1]-momenta[0][1]*momenta[1][0])
    return marks,U


def pack(red,sources,channels):
    original=bare_pack(red,sources).split()
    pairs=list(combinations_with_replacement(range(5),2))
    moments=[]
    for left in pairs:
        for right in pairs:
            for mark in pairs:
                value=factorial(10)*red.moment(tuple((left+right+mark).count(i) for i in range(1,5)))
                assert value.denominator==1
                moments.append(str(value.numerator))
    fields=original[:127]+moments+original[127+225:]
    offsets,incoming=source_data(red,sources)
    for pair in incoming:
        for edge,sign,correction in pair:
            fields.extend(map(str,[edge,sign]+sum(correction,[])))
    fields.append(str(len(channels)))
    for row in channels:
        fields.extend(map(str,row))
    return ' '.join(fields)


if __name__=='__main__':
    for index in (0,3,11,39):
        red=Reduction(graphs[index]);modes,_=color_modes(red)
        print('graph',index,flush=True)
        for sources,scale,ranks in modes.values():
            marks,U=mark_polynomials(red,sources,[2,3,5,7,11,13,17,19,23])
            for rank,weights in ranks.items():
                value=sum((c*p for c,p in zip(weights,marks)),variables.constant(0))*int(U)
                degrees={sum(map(int,m)) for m in value.to_dict()}
                print(rank,sorted(degrees),len(value),flush=True)
