"""Lift every core tree flow and verify the arbitrary-word support proof."""
from collections import defaultdict
from math import prod
import json

import single_base as same
import single_mixed_base as mixed
from single_base import GRAPHS, require
from single_chart import chart, examples
from original import net_and_cycles
from currents import arm,chain,SOURCES,ZERO,rational
from gutil import spanning_trees, subset_ranks


def tree_flows(edges,inputs):
    for tree in spanning_trees(edges):
        flow = [ZERO]*9
        for j in tree:
            side = {edges[j][0]}
            for _ in range(4):
                for i in tree:
                    if i!=j and side.intersection(edges[i]):
                        side.update(edges[i])
            require(edges[j][1] not in side,'Tree edge cut')
            flow[j] = sum((inputs[v] for v in side),ZERO)
        yield tuple(int(i not in tree) for i in range(9)),flow


def currents(index):
    core = same.geometry if index in (*same.BASES,*same.SPLIT.values()) else mixed.geometry
    edges,_,cycles,_ = core(index)
    chains = GRAPHS[index]['chains']
    blocks = [arm(chains,((2,8,1,7),(8,0,9,1)),0)]
    for e in edges[1:]:
        path, = (p for p in chains if (p[0],p[-1])==e)
        blocks.append(chain(path))
    inputs = {v:ZERO for v in range(2,8)}
    for (a,b),block in zip(edges,blocks,strict=True):
        inputs[a] += block.offset
        inputs[b] += block.total-block.offset
    require(not sum(inputs.values()),'Balance')
    original = [(a,b) for p in chains for a,b in zip(p,p[1:])]
    out = {}
    voltage = defaultdict(lambda:ZERO)
    for powers,flow in tree_flows(edges,inputs):
        lifted = {}
        for block,w in zip(blocks,flow,strict=True):
            block.lift(w-block.offset,lifted)
        require(len(lifted)==19,'Edge coverage')
        row = tuple(lifted[a,b] if (a,b) in lifted else -lifted[b,a] for a,b in original)
        for v in range(14):
            current = sum((int(a==v)-int(b==v))*y for (a,b),y in zip(original,row))
            require(current==(SOURCES[v-10] if v>=10 else ZERO),'Incidence')
        out[powers] = row
        for i,w in enumerate(flow):
            if w:
                key = powers[:i]+(powers[i]+1,)+powers[i+1:]
                for j,c in enumerate(cycles[i]):
                    if c:
                        voltage[j,key] += c*w
    require(len(out)==(81 if index<=22 else 75),'Tree count')
    require(not any(voltage.values()),'Cycle voltage')
    require(all(sum(a[i] for i in range(9) if m>>i&1)>=h
                for m,h in subset_ranks(edges) for a in out),'Support')
    return core,out


def verify():
    trees = checks = 0
    for index in range(11,55):
        core,lifted = currents(index)
        trees += len(lifted)
        for times,arms,tails,sources in examples():
            segments,t,_,_ = chart(index,times,arms,tails,core)
            net,_ = net_and_cycles(tuple(segments),14)
            solved = net.currents(t,[(0,0)]*10+list(sources[:3]))
            weights = {a:prod(v**n for n,v in zip(a,times)) for a in lifted}
            den = sum(weights.values())
            # The shared local polynomial ring has one unused layer.
            point = sum(arms,())+(0,0,0)+tails
            for j in range(2):
                values = tuple(map(rational,point+tuple(p[j] for p in sources[:3])))
                for e in range(19):
                    num = sum(weights[a]*row[e](*values) for a,row in lifted.items())
                    require(num==den*rational(solved[e][j]),'Original current')
                    checks += 1
    return dict(trees=trees,incidence=14*trees,cycle_voltages=4*44,
                subset_inequalities=510*trees,original_currents=checks)


if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
