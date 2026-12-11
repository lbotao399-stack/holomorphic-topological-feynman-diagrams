"""Independent census check: labeled degree arrays, graph isomorphisms, min cuts.

The production generator/refinement and induced-subset code are not imported.
"""
from collections import Counter, defaultdict, deque
from hashlib import sha256
from itertools import combinations_with_replacement
from math import factorial, prod
from pathlib import Path
import argparse
import json
import subprocess
import tempfile
import networkx as nx

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]


def signature(edges,lengths,mapping):
    return tuple(sorted((min(mapping[a],mapping[b]),max(mapping[a],mapping[b]),length) for (a,b),length in zip(edges,lengths)))


def enough_cut(edges,n):
    # Every induced set containing an edge has |boundary|+#external >=4.
    # Its complement may be empty; all four external half-edges go to sink.
    base=[[0]*(n+1) for _ in range(n+1)]
    for a,b in edges:
        if base[a][b]:return False,0
        base[a][b]=base[b][a]=1
    for vertex in range(n-4,n):base[vertex][n]=base[n][vertex]=1
    comparisons=0
    for a,b in edges:
        capacities=[row.copy() for row in base]
        # Force both endpoints to the source side of the cut.
        capacities[a][b]=capacities[b][a]=20
        value=0
        while value<4:
            parent=[-1]*(n+1);parent[a]=a;queue=deque([a])
            while queue and parent[n]<0:
                i=queue.popleft()
                for j,c in enumerate(capacities[i]):
                    if c and parent[j]<0:
                        parent[j]=i;queue.append(j)
            if parent[n]<0:break
            vertex=n;amount=4-value
            while vertex!=a:
                amount=min(amount,capacities[parent[vertex]][vertex]);vertex=parent[vertex]
            vertex=n
            while vertex!=a:
                previous=parent[vertex];capacities[previous][vertex]-=amount;capacities[vertex][previous]+=amount;vertex=previous
            value+=amount
        comparisons+=1
        if value<4:return False,comparisons
    return True,comparisons


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--write',action='store_true');args=parser.parse_args()
    receipt_path=HERE/'receipt_10.json';graph_path=HERE/'graphs_10.json'
    receipt=json.loads(receipt_path.read_text());records=json.loads(graph_path.read_text())
    assert sha256(graph_path.read_bytes()).hexdigest()==receipt['graphs_sha256']
    cores=receipt['census']['core_rows']
    core_graphs=[];aut_groups=[]
    for row in cores:
        graph=nx.Graph();graph.add_nodes_from(range(10))
        for a,b in row['edges']:
            if graph.has_edge(a,b):graph[a][b]['multiplicity']+=1
            else:graph.add_edge(a,b,multiplicity=1)
        assert nx.is_biconnected(graph)
        assert all(sum(graph[v][j]['multiplicity'] for j in graph[v])==3 for v in graph)
        edge_match=nx.algorithms.isomorphism.categorical_edge_match('multiplicity',1)
        for earlier in core_graphs:assert not nx.is_isomorphic(graph,earlier,edge_match=edge_match)
        group=list(nx.algorithms.isomorphism.GraphMatcher(graph,graph,edge_match=edge_match).isomorphisms_iter())
        assert len(group)==row['vertex_automorphisms']
        aut_groups.append(group);core_graphs.append(graph)
    print('PASS independent core isomorphism and automorphism groups',len(cores),flush=True)
    with tempfile.TemporaryDirectory(prefix='six-loop-labeled-') as directory:
        binary=Path(directory)/'labeled'
        subprocess.run(['g++','-O3','-std=c++17',str(HERE/'labeled_count.cpp'),'-o',str(binary)],check=True)
        labeled=json.loads(subprocess.run([str(binary),'10'],text=True,capture_output=True,check=True).stdout)
    assert labeled==json.loads((HERE/'labeled_10.json').read_text())
    orbit_total=sum(factorial(10)//len(group) for group in aut_groups)
    assert labeled['biconnected_arrays']==orbit_total==77490000
    print('PASS independent complete labeled count',orbit_total,flush=True)
    supplied=defaultdict(dict)
    for record in records:
        ci=record['core'];chains=record['chains']
        flat=[v for chain in chains for v in chain[1:-1]]
        assert sorted(flat)==list(range(10,14))
        assert len(chains)==15
        edges=[(chain[0],chain[-1]) for chain in chains];lengths=[len(chain)-1 for chain in chains]
        assert sorted(edges)==sorted(map(tuple,cores[ci]['edges']))
        key=min(signature(edges,lengths,mapping) for mapping in aut_groups[ci])
        assert key not in supplied[ci]
        supplied[ci][key]=record['aut']
    total_cuts=0;total_orbits=0;validated=0;checked_core_rows=[]
    for ci,(row,group) in enumerate(zip(cores,aut_groups)):
        core_edges=list(map(tuple,row['edges']));seen=set();passed={}
        for split in combinations_with_replacement(range(15),4):
            lengths=[1+split.count(j) for j in range(15)]
            key=min(signature(core_edges,lengths,mapping) for mapping in group)
            if key in seen:continue
            seen.add(key);expanded=[];fresh=10
            for (a,b),length in zip(core_edges,lengths):
                chain=[a]+list(range(fresh,fresh+length-1))+[b];fresh+=length-1
                expanded.extend(zip(chain,chain[1:]))
            assert fresh==14 and len(expanded)==19
            okay,cuts=enough_cut(expanded,14);total_cuts+=cuts
            if not okay:continue
            identity=signature(core_edges,lengths,{i:i for i in range(10)})
            expected_aut=sum(signature(core_edges,lengths,mapping)==identity for mapping in group)*prod(factorial(count) for count in Counter(identity).values())
            passed[key]=expected_aut
        assert passed==supplied[ci],ci
        assert len(seen)==row['subdivision_orbits'] and len(passed)==row['retained']
        total_orbits+=len(seen);validated+=len(passed)
        checked_core_rows.append({'core':ci,'all_subdivision_orbits':len(seen),'tight_subdivision_orbits':len(passed)})
    print('PASS complete subdivision census by independent min cuts',validated,'mincuts',total_cuts,flush=True)
    data={'pass':True,'original_six_loop_graphs':validated,'independent_unlabelled_cores':len(cores),'labeled_arrays':labeled,'independent_core_vertex_orbit_total':orbit_total,'all_core_automorphism_groups_checked_by_networkx':True,'all_core_pairs_checked_nonisomorphic':True,'all_four_subdivision_distributions_per_core':3060,'distinct_subdivision_orbits':total_orbits,'max_flow_min_cut_comparisons':total_cuts,'all_original_graphs_and_automorphism_orders_agree':True,'proof':'All labeled degree arrays are counted independently. Pairwise nonisomorphic cores with independently checked stabilizers exhaust that count. Every subdivision orbit is tested by the cut condition equivalent to original tightness.','core_rows':checked_core_rows,'input_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),HERE/'labeled_count.cpp',receipt_path,graph_path,HERE/'labeled_10.json')}}
    path=HERE/'independent_verification.json';content=json.dumps(data,indent=2,sort_keys=True)+'\n'
    if args.write:path.write_text(content)
    else:assert path.read_text()==content
    print('PASS independent complete six-loop census',flush=True)

if __name__=='__main__':main()
